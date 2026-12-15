//! Computing the output rows of one VCF record: a row per catalog motif, then a row per discovered repeat unit.

use std::collections::HashSet;

use crate::longest_pure_segment::{
    compute_longest_pure_segment_repeat_counts_in_unmarked_stretches_into, find_unmarked_stretches_into,
    PreparedMotifSearcher, StreamingPhaseScratch,
};
use crate::multiple_pattern_search::MultiplePatternSearcher;
use crate::repeat_unit_discovery::{
    discover_repeat_units_in_single_stretch, minimum_stretch_length_for_catalog_motif_lengths, RepeatDiscoveryScratch,
};
use crate::vcf_reading::{
    parse_trgt_vcf_record_borrowed, CompactSampleGenotypes, SampleGenotype, TrgtVcfRecord, VcfRecordParseScratch,
    MISSING_ALLELE_INDEX,
};

/// When a record has at most this many discovered units, running individual SIMD/streaming searchers is faster than
/// building and walking an Aho-Corasick DFA.
const MAXIMUM_DISCOVERED_UNITS_FOR_SINGLE_PATTERN_SEARCH: usize = 3;

/// Pre-formatted ASCII representation of a `u32` repeat count (`0..=4294967295` fits in 10 bytes).
#[derive(Clone, Copy, Default)]
struct FormattedCount {
    bytes: [u8; 10],
    len: u8,
}

/// Either borrows an already-uppercase allele slice directly from the VCF line, or points to its uppercased copy in
/// `RecordProcessingScratch::uppercased_alleles_buffer`.
#[derive(Clone, Copy)]
enum AlleleSliceRef<'a> {
    Borrowed(&'a [u8]),
    UppercasedRange(usize, usize),
}

/// Reusable per-thread scratch space for parsing and processing VCF records with minimal heap allocation.
#[derive(Default)]
pub struct RecordProcessingScratch {
    parse_scratch: VcfRecordParseScratch,
    uppercased_alleles_buffer: Vec<u8>,
    uppercased_catalog_motifs_buffer: Vec<u8>,
    uppercased_catalog_motif_ranges: Vec<(usize, usize)>,
    catalog_motif_lengths: Vec<usize>,
    is_marked_by_catalog_motif_copy: Vec<bool>,
    temp_unmarked_stretches: Vec<(usize, usize)>,
    /// Flat list of unmarked stretches for every carried allele, indexed by `unmarked_stretch_ranges_by_allele`.
    all_unmarked_stretches: Vec<(usize, usize)>,
    unmarked_stretch_ranges_by_allele: Vec<(usize, usize)>,
    /// Flat matrix: `catalog_repeat_counts[motif_index * number_of_alleles + allele_index]`.
    catalog_repeat_counts: Vec<u32>,
    /// Flat matrix: `discovered_repeat_counts[unit_index * number_of_alleles + allele_index]`.
    discovered_repeat_counts: Vec<u32>,
    temp_unit_counts: Vec<u32>,
    formatted_counts: Vec<FormattedCount>,
    phase_scratch: StreamingPhaseScratch,
    discovery_scratch: RepeatDiscoveryScratch,
}

/// Returns the output header line: `trid`, `motif`, then the sample names, ending with a newline.
///
/// Args:
///     sample_names: the VCF's sample names in order
///
/// Returns:
///     the header line
pub fn format_header_line(sample_names: &[String]) -> String {
    let mut header_line = String::with_capacity(11 + sample_names.iter().map(|s| s.len() + 1).sum::<usize>());
    header_line.push_str("trid\tmotif");
    for sample_name in sample_names {
        header_line.push('\t');
        header_line.push_str(sample_name);
    }
    header_line.push('\n');
    header_line
}

/// Appends one sample's value: the values of its alleles in GT order joined by ",", with "." for a missing allele,
/// like trgt-lps 0.11.0. So a diploid no-call (`./.`) gives ".,." and a haploid one (`.`) gives ".".
///
/// Args:
///     output: the text to append to
///     sample_genotype: the sample's genotype
///     repeat_count_by_allele_index: the value of each allele of the record (REF first)
pub fn append_sample_value(
    output: &mut String,
    sample_genotype: &SampleGenotype,
    repeat_count_by_allele_index: &[u32],
) {
    let mut integer_buffer = itoa::Buffer::new();
    for (position_in_genotype, allele_index) in sample_genotype.iter().enumerate() {
        if position_in_genotype > 0 {
            output.push(',');
        }
        match allele_index {
            Some(allele_index) => output.push_str(integer_buffer.format(repeat_count_by_allele_index[*allele_index])),
            None => output.push('.'),
        }
    }
}

/// Appends one output row using compact genotypes and `itoa` / pre-formatted per-allele counts.
fn append_output_row_compact(
    output: &mut Vec<u8>,
    tandem_repeat_id: &[u8],
    motif: &[u8],
    genotypes: &CompactSampleGenotypes,
    repeat_count_by_allele_index: &[u32],
    formatted_counts: &mut Vec<FormattedCount>,
) {
    let number_of_samples = genotypes.number_of_samples();
    let number_of_alleles = repeat_count_by_allele_index.len();

    // When there are more than a handful of samples, pre-format each allele's count once and copy its bytes per sample
    if number_of_samples > 4 && number_of_alleles > 0 {
        formatted_counts.clear();
        formatted_counts.reserve(number_of_alleles);
        let mut integer_buffer = itoa::Buffer::new();
        let mut max_digits = 1usize;
        for &count in repeat_count_by_allele_index {
            let formatted = integer_buffer.format(count).as_bytes();
            let mut entry = FormattedCount::default();
            entry.bytes[..formatted.len()].copy_from_slice(formatted);
            entry.len = formatted.len() as u8;
            if formatted.len() > max_digits {
                max_digits = formatted.len();
            }
            formatted_counts.push(entry);
        }
        let estimated_row_bytes = tandem_repeat_id.len()
            + 1
            + motif.len()
            + number_of_samples
            + genotypes.allele_indices.len() * (max_digits + 1)
            + 1;
        output.reserve(estimated_row_bytes);
        output.extend_from_slice(tandem_repeat_id);
        output.push(b'\t');
        output.extend_from_slice(motif);

        if genotypes.all_diploid {
            for pair in genotypes.allele_indices.chunks_exact(2) {
                output.push(b'\t');
                let a0 = pair[0];
                if a0 == MISSING_ALLELE_INDEX {
                    output.push(b'.');
                } else {
                    let fc = &formatted_counts[a0 as usize];
                    output.extend_from_slice(&fc.bytes[..fc.len as usize]);
                }
                output.push(b',');
                let a1 = pair[1];
                if a1 == MISSING_ALLELE_INDEX {
                    output.push(b'.');
                } else {
                    let fc = &formatted_counts[a1 as usize];
                    output.extend_from_slice(&fc.bytes[..fc.len as usize]);
                }
            }
        } else {
            let mut offset = 0usize;
            for &ploidy in &genotypes.ploidies {
                output.push(b'\t');
                let ploidy = ploidy as usize;
                for position in 0..ploidy {
                    if position > 0 {
                        output.push(b',');
                    }
                    let allele_index = genotypes.allele_indices[offset + position];
                    if allele_index == MISSING_ALLELE_INDEX {
                        output.push(b'.');
                    } else {
                        let fc = &formatted_counts[allele_index as usize];
                        output.extend_from_slice(&fc.bytes[..fc.len as usize]);
                    }
                }
                offset += ploidy;
            }
        }
        output.push(b'\n');
        return;
    }

    // Small sample count (e.g. single-sample VCF): format inline with itoa
    let mut integer_buffer = itoa::Buffer::new();
    output
        .reserve(tandem_repeat_id.len() + 1 + motif.len() + genotypes.allele_indices.len() * 6 + number_of_samples + 1);
    output.extend_from_slice(tandem_repeat_id);
    output.push(b'\t');
    output.extend_from_slice(motif);
    let mut offset = 0usize;
    for &ploidy in &genotypes.ploidies {
        output.push(b'\t');
        let ploidy = ploidy as usize;
        for position in 0..ploidy {
            if position > 0 {
                output.push(b',');
            }
            let allele_index = genotypes.allele_indices[offset + position];
            if allele_index == MISSING_ALLELE_INDEX {
                output.push(b'.');
            } else {
                output.extend_from_slice(
                    integer_buffer.format(repeat_count_by_allele_index[allele_index as usize]).as_bytes(),
                );
            }
        }
        offset += ploidy;
    }
    output.push(b'\n');
}

/// Core computation over already-parsed compact genotypes and allele references, appending output rows directly to
/// `output`.
#[allow(clippy::too_many_arguments)]
fn compute_output_rows_core<'a>(
    tandem_repeat_id: &'a str,
    catalog_motifs: &[&'a str],
    allele_refs: &[AlleleSliceRef<'a>],
    is_allele_carried: &[bool],
    genotypes: &CompactSampleGenotypes,
    only_known_motifs: bool,
    scratch: &mut RecordProcessingScratch,
    output: &mut Vec<u8>,
) {
    let number_of_alleles = allele_refs.len();
    let number_of_catalog_motifs = catalog_motifs.len();

    // Build uppercase catalog motif bytes in a single contiguous buffer
    scratch.uppercased_catalog_motifs_buffer.clear();
    scratch.uppercased_catalog_motif_ranges.clear();
    scratch.catalog_motif_lengths.clear();
    for &motif in catalog_motifs {
        let start = scratch.uppercased_catalog_motifs_buffer.len();
        for &byte in motif.as_bytes() {
            scratch.uppercased_catalog_motifs_buffer.push(byte.to_ascii_uppercase());
        }
        let end = scratch.uppercased_catalog_motifs_buffer.len();
        scratch.uppercased_catalog_motif_ranges.push((start, end));
        scratch.catalog_motif_lengths.push(end - start);
    }
    scratch.catalog_motif_lengths.sort_unstable();
    scratch.catalog_motif_lengths.dedup();
    let minimum_stretch_length_for_discovery =
        minimum_stretch_length_for_catalog_motif_lengths(&scratch.catalog_motif_lengths);
    let catalog_searchers: Vec<PreparedMotifSearcher<'_>> = scratch
        .uppercased_catalog_motif_ranges
        .iter()
        .map(|&(start, end)| PreparedMotifSearcher::new(&scratch.uppercased_catalog_motifs_buffer[start..end]))
        .collect();

    scratch.catalog_repeat_counts.clear();
    scratch.catalog_repeat_counts.resize(number_of_catalog_motifs * number_of_alleles, 0);
    scratch.all_unmarked_stretches.clear();
    scratch.unmarked_stretch_ranges_by_allele.clear();
    if !only_known_motifs {
        scratch.unmarked_stretch_ranges_by_allele.resize(number_of_alleles, (0, 0));
    }

    let uppercased_alleles_buffer = &scratch.uppercased_alleles_buffer;
    let resolve_allele = |allele_index: usize| -> &[u8] {
        match allele_refs[allele_index] {
            AlleleSliceRef::Borrowed(slice) => slice,
            AlleleSliceRef::UppercasedRange(start, end) => &uppercased_alleles_buffer[start..end],
        }
    };

    let mut discovered_units: HashSet<&[u8]> = HashSet::new();
    let mut searched_unmarked_stretches: HashSet<&[u8]> = HashSet::new();

    for (allele_index, &carried) in is_allele_carried.iter().enumerate() {
        if !carried {
            continue;
        }
        let allele_sequence = resolve_allele(allele_index);
        if allele_sequence.is_empty() {
            continue;
        }

        // Fast path: if the entire allele is an exact pure repeat of catalog motif 0 (the common case in TRGT VCFs),
        // we know motif 0's strict LPS immediately and every base is covered, skipping marking and repeat discovery.
        let mut all_bases_marked = false;
        let mut first_motif_done = false;
        if number_of_catalog_motifs > 0 {
            if let Some(full_count) = catalog_searchers[0].exact_full_repeat_copy_count(allele_sequence) {
                scratch.catalog_repeat_counts[allele_index] = full_count;
                all_bases_marked = true;
                first_motif_done = true;
            }
        }

        if !only_known_motifs && !all_bases_marked {
            scratch.is_marked_by_catalog_motif_copy.clear();
            scratch.is_marked_by_catalog_motif_copy.resize(allele_sequence.len(), false);
        }

        let start_motif_index = usize::from(first_motif_done);
        for (offset, searcher) in catalog_searchers[start_motif_index..].iter().enumerate() {
            let motif_index = start_motif_index + offset;
            if let Some(full_count) = searcher.exact_full_repeat_copy_count(allele_sequence) {
                scratch.catalog_repeat_counts[motif_index * number_of_alleles + allele_index] = full_count;
                all_bases_marked = true;
                continue;
            }
            let mark_slice = if !only_known_motifs && !all_bases_marked {
                Some(scratch.is_marked_by_catalog_motif_copy.as_mut_slice())
            } else {
                None
            };
            let repeat_count =
                searcher.compute_lps_and_optionally_mark(allele_sequence, mark_slice, &mut scratch.phase_scratch);
            scratch.catalog_repeat_counts[motif_index * number_of_alleles + allele_index] = repeat_count;
            if repeat_count as usize * searcher.motif_len() == allele_sequence.len() {
                all_bases_marked = true;
            }
        }

        if only_known_motifs || all_bases_marked {
            continue;
        }

        find_unmarked_stretches_into(&scratch.is_marked_by_catalog_motif_copy, &mut scratch.temp_unmarked_stretches);
        let stretches_start = scratch.all_unmarked_stretches.len();
        scratch.all_unmarked_stretches.extend_from_slice(&scratch.temp_unmarked_stretches);
        let stretches_end = scratch.all_unmarked_stretches.len();
        scratch.unmarked_stretch_ranges_by_allele[allele_index] = (stretches_start, stretches_end);

        for &(stretch_start, stretch_end) in &scratch.temp_unmarked_stretches {
            if stretch_end - stretch_start < minimum_stretch_length_for_discovery {
                continue;
            }
            let stretch_slice = &allele_sequence[stretch_start..stretch_end];
            // Identical unmarked stretches across alleles in the same record yield the exact same set of units
            if searched_unmarked_stretches.insert(stretch_slice) {
                discover_repeat_units_in_single_stretch(
                    stretch_slice,
                    &scratch.catalog_motif_lengths,
                    &mut scratch.discovery_scratch,
                    |run| {
                        discovered_units
                            .insert(&stretch_slice[run.start_position..run.start_position + run.unit_length]);
                    },
                );
            }
        }
    }

    // Write catalog motif rows
    let tandem_repeat_id_bytes = tandem_repeat_id.as_bytes();
    for (motif_index, &motif) in catalog_motifs.iter().enumerate() {
        let row_start = motif_index * number_of_alleles;
        append_output_row_compact(
            output,
            tandem_repeat_id_bytes,
            motif.as_bytes(),
            genotypes,
            &scratch.catalog_repeat_counts[row_start..row_start + number_of_alleles],
            &mut scratch.formatted_counts,
        );
    }
    if only_known_motifs || discovered_units.is_empty() {
        return;
    }

    // Since every copy of a catalog motif is marked before the search, the search can't currently find a unit equal
    // to one; this filter keeps that rule explicit.
    let mut discovered_units_to_report: Vec<&[u8]> = discovered_units
        .into_iter()
        .filter(|&unit| {
            !scratch
                .uppercased_catalog_motif_ranges
                .iter()
                .any(|&(start, end)| &scratch.uppercased_catalog_motifs_buffer[start..end] == unit)
        })
        .collect();
    if discovered_units_to_report.is_empty() {
        return;
    }
    discovered_units_to_report
        .sort_unstable_by(|unit1, unit2| unit1.len().cmp(&unit2.len()).then_with(|| unit1.cmp(unit2)));

    let number_of_discovered_units = discovered_units_to_report.len();
    scratch.discovered_repeat_counts.clear();
    scratch.discovered_repeat_counts.resize(number_of_discovered_units * number_of_alleles, 0);

    if number_of_discovered_units <= MAXIMUM_DISCOVERED_UNITS_FOR_SINGLE_PATTERN_SEARCH {
        // Skip building an Aho-Corasick DFA when only 1-3 units were discovered
        let unit_searchers: Vec<PreparedMotifSearcher<'_>> =
            discovered_units_to_report.iter().map(|&unit| PreparedMotifSearcher::new(unit)).collect();
        for (allele_index, &carried) in is_allele_carried.iter().enumerate() {
            if !carried {
                continue;
            }
            let (stretches_start, stretches_end) = scratch.unmarked_stretch_ranges_by_allele[allele_index];
            if stretches_start == stretches_end {
                continue;
            }
            let allele_sequence = resolve_allele(allele_index);
            let unmarked_stretches = &scratch.all_unmarked_stretches[stretches_start..stretches_end];
            for (unit_index, searcher) in unit_searchers.iter().enumerate() {
                scratch.discovered_repeat_counts[unit_index * number_of_alleles + allele_index] = searcher
                    .compute_lps_in_unmarked_stretches(allele_sequence, unmarked_stretches, &mut scratch.phase_scratch);
            }
        }
    } else {
        let unit_searcher = MultiplePatternSearcher::from_slices(&discovered_units_to_report);
        scratch.temp_unit_counts.resize(number_of_discovered_units, 0);
        for (allele_index, &carried) in is_allele_carried.iter().enumerate() {
            if !carried {
                continue;
            }
            let (stretches_start, stretches_end) = scratch.unmarked_stretch_ranges_by_allele[allele_index];
            if stretches_start == stretches_end {
                continue;
            }
            let allele_sequence = resolve_allele(allele_index);
            let unmarked_stretches = &scratch.all_unmarked_stretches[stretches_start..stretches_end];
            compute_longest_pure_segment_repeat_counts_in_unmarked_stretches_into(
                allele_sequence,
                &unit_searcher,
                unmarked_stretches,
                &mut scratch.phase_scratch,
                &mut scratch.temp_unit_counts,
            );
            for (unit_index, &repeat_count) in scratch.temp_unit_counts.iter().enumerate() {
                scratch.discovered_repeat_counts[unit_index * number_of_alleles + allele_index] = repeat_count;
            }
        }
    }

    for (unit_index, &unit) in discovered_units_to_report.iter().enumerate() {
        let row_start = unit_index * number_of_alleles;
        append_output_row_compact(
            output,
            tandem_repeat_id_bytes,
            unit,
            genotypes,
            &scratch.discovered_repeat_counts[row_start..row_start + number_of_alleles],
            &mut scratch.formatted_counts,
        );
    }
}

/// Parses one VCF record line and appends its output rows directly into `output`, reusing `scratch` across records.
pub fn parse_and_compute_output_rows_into(
    line: &str,
    number_of_samples: usize,
    only_known_motifs: bool,
    scratch: &mut RecordProcessingScratch,
    output: &mut Vec<u8>,
) -> Result<(), String> {
    let mut raw_alleles = Vec::new();
    let mut catalog_motifs = Vec::new();
    let (tandem_repeat_id, any_allele_carried) = parse_trgt_vcf_record_borrowed(
        line,
        number_of_samples,
        &mut raw_alleles,
        &mut catalog_motifs,
        &mut scratch.parse_scratch,
    )?;
    if !any_allele_carried {
        return Ok(());
    }

    // Resolve carried allele slices: borrow directly when already uppercase, else uppercase into scratch buffer
    scratch.uppercased_alleles_buffer.clear();
    let mut allele_refs = Vec::with_capacity(raw_alleles.len());
    for (allele_index, &raw_allele) in raw_alleles.iter().enumerate() {
        if !scratch.parse_scratch.is_allele_carried[allele_index] || !raw_allele.iter().any(u8::is_ascii_lowercase) {
            allele_refs.push(AlleleSliceRef::Borrowed(raw_allele));
        } else {
            let start = scratch.uppercased_alleles_buffer.len();
            scratch.uppercased_alleles_buffer.reserve(raw_allele.len());
            for &byte in raw_allele {
                scratch.uppercased_alleles_buffer.push(byte.to_ascii_uppercase());
            }
            let end = scratch.uppercased_alleles_buffer.len();
            allele_refs.push(AlleleSliceRef::UppercasedRange(start, end));
        }
    }

    // Split scratch borrows cleanly by taking `parse_scratch` out momentarily (no heap allocation: just ptr moves)
    let parse_scratch = std::mem::take(&mut scratch.parse_scratch);
    compute_output_rows_core(
        tandem_repeat_id,
        &catalog_motifs,
        &allele_refs,
        &parse_scratch.is_allele_carried,
        &parse_scratch.sample_genotypes,
        only_known_motifs,
        scratch,
        output,
    );
    scratch.parse_scratch = parse_scratch;
    Ok(())
}

/// Computes the output rows of one record.
///
/// A record in which no sample has a called allele gets no rows, like in trgt-lps 0.11.0. Otherwise, for each allele
/// that some sample carries:
/// 1. the strict LPS of each catalog motif (INFO/MOTIFS);
/// 2. unless `only_known_motifs` is set, the marking of every base covered by a copy of any catalog motif, and
///    the two-stage greedy search for repeat units in the unmarked bases (stage 1: lengths within each catalog motif's
///    length tolerance window; stage 2: exact multiples of catalog motif lengths >= 2 on remaining unmarked bases).
///
/// The rows are one per catalog motif in INFO/MOTIFS order, then, unless `only_known_motifs` is set, one per
/// discovered unit (the union over all carried alleles, leaving out units equal to a catalog motif), sorted by unit
/// length and then by the unit itself. A discovered unit's value in an allele is its strict LPS counting only copies
/// that lie entirely in bases no catalog motif copy covers.
///
/// Args:
///     record: the parsed record
///     only_known_motifs: write only the catalog motif rows and skip the marking and the search
///
/// Returns:
///     the rows, each ending with a newline, or an empty string if no sample has a called allele
pub fn compute_output_rows_for_record(record: &TrgtVcfRecord, only_known_motifs: bool) -> String {
    let mut is_allele_carried = vec![false; record.allele_sequences.len()];
    let mut genotypes = CompactSampleGenotypes {
        allele_indices: Vec::with_capacity(record.sample_genotypes.len() * 2),
        ploidies: Vec::with_capacity(record.sample_genotypes.len()),
        all_diploid: true,
    };
    let mut any_allele_carried = false;
    for sample_genotype in &record.sample_genotypes {
        let ploidy = sample_genotype.len() as u32;
        if ploidy != 2 {
            genotypes.all_diploid = false;
        }
        genotypes.ploidies.push(ploidy);
        for &allele in sample_genotype {
            match allele {
                Some(allele_index) => {
                    is_allele_carried[allele_index] = true;
                    any_allele_carried = true;
                    genotypes.allele_indices.push(allele_index as u32);
                }
                None => genotypes.allele_indices.push(MISSING_ALLELE_INDEX),
            }
        }
    }
    if !any_allele_carried {
        return String::new();
    }

    let catalog_motifs: Vec<&str> = record.catalog_motifs.iter().map(String::as_str).collect();
    let allele_refs: Vec<AlleleSliceRef<'_>> =
        record.allele_sequences.iter().map(|seq| AlleleSliceRef::Borrowed(seq.as_slice())).collect();
    let mut scratch = RecordProcessingScratch::default();
    let mut output = Vec::new();
    compute_output_rows_core(
        &record.tandem_repeat_id,
        &catalog_motifs,
        &allele_refs,
        &is_allele_carried,
        &genotypes,
        only_known_motifs,
        &mut scratch,
        &mut output,
    );
    // `tandem_repeat_id`, `catalog_motifs`, and ASCII digits/delimiters are valid UTF-8; discovered units come from
    // `record.allele_sequences`, so fall back to lossy conversion only if a direct caller passed non-UTF-8 allele bytes.
    match String::from_utf8(output) {
        Ok(text) => text,
        Err(error) => String::from_utf8_lossy(error.as_bytes()).into_owned(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vcf_reading::parse_trgt_vcf_record;

    fn format_sample_value(sample_genotype: &SampleGenotype, repeat_count_by_allele_index: &[u32]) -> String {
        let mut output = String::new();
        append_sample_value(&mut output, sample_genotype, repeat_count_by_allele_index);
        output
    }

    #[test]
    fn sample_values_follow_the_genotype_order() {
        let repeat_count_by_allele_index = [13, 16, 3];
        assert_eq!(format_sample_value(&vec![Some(0), Some(1)], &repeat_count_by_allele_index), "13,16");
        assert_eq!(format_sample_value(&vec![Some(1), Some(0)], &repeat_count_by_allele_index), "16,13");
        assert_eq!(format_sample_value(&vec![Some(2), None], &repeat_count_by_allele_index), "3,.");
        assert_eq!(format_sample_value(&vec![None, Some(2)], &repeat_count_by_allele_index), ".,3");
        assert_eq!(format_sample_value(&vec![Some(1)], &repeat_count_by_allele_index), "16");
    }

    #[test]
    fn a_no_call_gives_one_dot_per_allele() {
        assert_eq!(format_sample_value(&vec![None, None], &[13, 16]), ".,.");
        assert_eq!(format_sample_value(&vec![None], &[13, 16]), ".");
        assert_eq!(format_sample_value(&vec![None, None, None], &[13, 16]), ".,.,.");
    }

    #[test]
    fn header_line_lists_the_samples_in_order() {
        assert_eq!(format_header_line(&["S2".to_string(), "S1".to_string()]), "trid\tmotif\tS2\tS1\n");
        assert_eq!(format_header_line(&[]), "trid\tmotif\n");
    }

    #[test]
    fn catalog_rows_come_in_motifs_order_and_discovered_rows_are_sorted_by_length_then_string() {
        // REF: CAG x4 then CAACCG x3 (6bp multiple of 3bp, 18 bases) then T then TTC x3 (3bp, 9 bases) then A then
        // CCG x4 (3bp, 12 bases). ALT: CAG x6. Stage 1 discovers CCG and TTC (3bp); stage 2 discovers CAACCG (6bp).
        // Rows are sorted by length then alphabetically: CCG, TTC, CAACCG.
        let reference_allele =
            format!("T{}{}T{}A{}", "CAG".repeat(4), "CAACCG".repeat(3), "TTC".repeat(3), "CCG".repeat(4));
        let alternate_allele = format!("T{}", "CAG".repeat(6));
        let line = format!(
            "chr1\t100\t.\t{}\t{}\t.\t.\tTRID=locus1;MOTIFS=CAG,TTTTTTTTTT\tGT\t0/1\t1\t.",
            reference_allele, alternate_allele
        );
        let record = parse_trgt_vcf_record(&line, 3).unwrap();
        assert_eq!(
            compute_output_rows_for_record(&record, false),
            "locus1\tCAG\t4,6\t6\t.\n\
             locus1\tTTTTTTTTTT\t0,0\t0\t.\n\
             locus1\tCCG\t4,0\t0\t.\n\
             locus1\tTTC\t3,0\t0\t.\n\
             locus1\tCAACCG\t3,0\t0\t.\n"
        );
        assert_eq!(
            compute_output_rows_for_record(&record, true),
            "locus1\tCAG\t4,6\t6\t.\nlocus1\tTTTTTTTTTT\t0,0\t0\t.\n"
        );
    }

    #[test]
    fn a_unit_equal_to_a_catalog_motif_in_any_case_gets_no_discovered_row() {
        // The allele is GGCC x3 + GG + CCCTT x3. With only CCCTT (5bp -> allows 4..=6bp) in the catalog, the first
        // 14 bases (GGCCGGCCGGCCGG) are unmarked, so GGCC is discovered with value 3 (the 4th GGCC uses the CC at
        // the start of the first CCCTT copy, which is marked).
        let allele = format!("A{}GG{}", "GGCC".repeat(3), "CCCTT".repeat(3));
        let line = format!("chr1\t100\t.\t{}\t.\t.\t.\tTRID=x;MOTIFS=CCCTT\tGT\t0", allele);
        let record = parse_trgt_vcf_record(&line, 1).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "x\tCCCTT\t3\nx\tGGCC\t3\n");
        // With the catalog motif ggcc (compared in uppercase), every GGCC is marked, and ggcc gets only its catalog
        // row, with the strict count 4 that includes the CC of the first CCCTT copy.
        let line_where_ggcc_is_a_catalog_motif =
            format!("chr1\t100\t.\t{}\t.\t.\t.\tTRID=x;MOTIFS=CCCTT,ggcc\tGT\t0", allele);
        let record = parse_trgt_vcf_record(&line_where_ggcc_is_a_catalog_motif, 1).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "x\tCCCTT\t3\nx\tggcc\t4\n");
    }

    #[test]
    fn discovered_unit_values_count_only_bases_outside_catalog_motif_copies() {
        // At a CCCTT (5bp -> allows 4..=6bp) locus, GGCC x3 + GG interrupts the CCCTT copies. The next copy starts
        // with CC, so GGCC runs 4 copies in the sequence, but the discovered unit GGCC's value is 3 because the CC
        // inside the CCCTT copy is marked.
        let reference_allele = format!("A{}{}GG{}", "CCCTT".repeat(5), "GGCC".repeat(3), "CCCTT".repeat(5));
        let alternate_allele = format!("A{}", "CCCTT".repeat(10));
        let line =
            format!("chr1\t100\t.\t{}\t{}\t.\t.\tTRID=x;MOTIFS=CCCTT\tGT\t0/1", reference_allele, alternate_allele);
        let record = parse_trgt_vcf_record(&line, 1).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "x\tCCCTT\t5,10\nx\tGGCC\t3,0\n");
    }

    #[test]
    fn discovered_unit_values_can_be_below_the_discovery_thresholds_in_other_alleles() {
        // CCG x4 (3bp, allowed for MOTIFS=CAG) is discovered in the REF allele; the ALT allele has CCG x2 and the
        // second sample's allele has none.
        let line = format!(
            "chr1\t100\t.\tA{}{}\tA{}CCGCCGAA,A{}\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t0/1\t2",
            "CAG".repeat(3),
            "CCG".repeat(4),
            "CAG".repeat(3),
            "CAG".repeat(3)
        );
        let record = parse_trgt_vcf_record(&line, 2).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "x\tCAG\t3,3\t3\nx\tCCG\t4,2\t0\n");
    }

    #[test]
    fn a_record_in_which_no_sample_has_a_called_allele_gets_no_rows_in_either_mode() {
        // Every sample is a no-call, so neither catalog motif gets a row
        let line = format!(
            "chr1\t100\t.\tT{}\tT{}\t.\t.\tTRID=x;MOTIFS=CAG,AG\tGT\t./.\t.\t.|.",
            "CAG".repeat(3),
            "CAG".repeat(2)
        );
        let record = parse_trgt_vcf_record(&line, 3).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "");
        assert_eq!(compute_output_rows_for_record(&record, true), "");

        // A record of a VCF without samples gets no rows either
        let line_without_samples = format!("chr1\t100\t.\tT{}\t.\t.\t.\tTRID=x;MOTIFS=CAG", "CAG".repeat(3));
        let record = parse_trgt_vcf_record(&line_without_samples, 0).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "");
        assert_eq!(compute_output_rows_for_record(&record, true), "");
    }

    #[test]
    fn one_called_allele_in_one_sample_is_enough_for_a_record_to_get_rows() {
        let line = format!("chr1\t100\t.\tT{}\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t./.\t.\t./0", "CAG".repeat(3));
        let record = parse_trgt_vcf_record(&line, 3).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "x\tCAG\t.,.\t.\t.,3\n");
        assert_eq!(compute_output_rows_for_record(&record, true), "x\tCAG\t.,.\t.\t.,3\n");
    }

    #[test]
    fn alleles_that_no_sample_carries_are_not_searched() {
        // Only the ALT allele is carried, so the CCG x4 (an allowed 3bp motif) in the REF allele is not discovered
        let line = format!(
            "chr1\t100\t.\tT{}{}\tT{}\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t1/1",
            "CAG".repeat(3),
            "CCG".repeat(4),
            "CAG".repeat(4)
        );
        let record = parse_trgt_vcf_record(&line, 1).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "x\tCAG\t4,4\n");
    }

    #[test]
    fn motif_length_restriction_filters_disallowed_lengths_and_allows_stage2_multiples() {
        // At a CAG (3bp) locus: A x10 (1bp) and GT x6 (2bp) and ACGT x3 (4bp) are ignored, while CCG x3 (3bp, stage 1)
        // and CAACCG x3 (6bp multiple, stage 2) are discovered.
        let ref_allele = format!(
            "T{}{}{}{}{}{}",
            "CAG".repeat(3),
            "A".repeat(10),
            "GT".repeat(6),
            "ACGT".repeat(3),
            "CCG".repeat(3),
            "CAACCG".repeat(3),
        );
        let line = format!("chr1\t100\t.\t{}\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t0", ref_allele);
        let record = parse_trgt_vcf_record(&line, 1).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "x\tCAG\t3\nx\tCCG\t3\nx\tCAACCG\t3\n");
    }

    #[test]
    fn borrowed_fast_path_matches_owned_record_path_for_many_samples_and_lowercase_alleles() {
        // Exercises pre-formatted allele counts (>4 samples), mixed diploid/haploid, lowercase alleles, and >=4 units
        let ref_allele = format!(
            "t{}{}{}{}{}",
            "cag".repeat(3),
            "ccg".repeat(4),
            "ttg".repeat(4),
            "aac".repeat(4),
            "caaccg".repeat(3)
        );
        let alt_allele = format!("T{}", "CAG".repeat(5));
        let line = format!(
            "chr1\t100\t.\t{}\t{}\t.\t.\tTRID=locus_big;MOTIFS=CAG\tGT\t0/1\t1/1\t0/0\t./.\t0|1\t1/.",
            ref_allele, alt_allele
        );
        let record = parse_trgt_vcf_record(&line, 6).unwrap();
        let expected = compute_output_rows_for_record(&record, false);
        assert!(expected.lines().count() == 5, "expected 1 catalog + 4 discovered rows, got:\n{}", expected);
        let mut scratch = RecordProcessingScratch::default();
        let mut actual = Vec::new();
        parse_and_compute_output_rows_into(&line, 6, false, &mut scratch, &mut actual).unwrap();
        assert_eq!(String::from_utf8(actual).unwrap(), expected);
    }
}
