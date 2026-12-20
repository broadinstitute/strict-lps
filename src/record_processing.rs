//! Computing the output rows of one VCF record: a row per catalog motif, then a row per discovered repeat unit.

use crate::longest_pure_segment::{
    compute_longest_pure_segment_repeat_counts_into, PreparedMotifSearcher, StreamingPhaseScratch,
};
use crate::multiple_pattern_search::MultiplePatternSearcher;
use crate::repeat_unit_discovery::{discover_repeat_units_in_allele, is_rotation_of, RepeatDiscoveryScratch};
use crate::vcf_reading::{
    parse_trgt_vcf_record_borrowed, CompactSampleGenotypes, VcfRecordParseScratch, MISSING_ALLELE_INDEX,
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

/// Appends one output row using compact genotypes and `itoa` / pre-formatted per-allele counts. Each sample's value is
/// the values of its alleles in GT order joined by ",", with "." for a missing allele, like trgt-lps 0.11.0. So a
/// diploid no-call (`./.`) gives ".,." and a haploid one (`.`) gives ".".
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

/// Core computation over the compact genotypes and carried alleles already parsed into `scratch.parse_scratch` and the
/// allele references, appending output rows directly to `output`.
fn compute_output_rows_core<'a>(
    tandem_repeat_id: &'a str,
    catalog_motifs: &[&'a str],
    allele_refs: &[AlleleSliceRef<'a>],
    only_known_motifs: bool,
    scratch: &mut RecordProcessingScratch,
    output: &mut Vec<u8>,
) {
    let is_allele_carried = &scratch.parse_scratch.is_allele_carried;
    let genotypes = &scratch.parse_scratch.sample_genotypes;
    let number_of_alleles = allele_refs.len();
    let number_of_catalog_motifs = catalog_motifs.len();

    // Build uppercase catalog motif bytes in a single contiguous buffer
    scratch.uppercased_catalog_motifs_buffer.clear();
    scratch.uppercased_catalog_motif_ranges.clear();
    for &motif in catalog_motifs {
        let start = scratch.uppercased_catalog_motifs_buffer.len();
        for &byte in motif.as_bytes() {
            scratch.uppercased_catalog_motifs_buffer.push(byte.to_ascii_uppercase());
        }
        let end = scratch.uppercased_catalog_motifs_buffer.len();
        scratch.uppercased_catalog_motif_ranges.push((start, end));
    }
    let uppercased_catalog_motifs: Vec<&[u8]> = scratch
        .uppercased_catalog_motif_ranges
        .iter()
        .map(|&(start, end)| &scratch.uppercased_catalog_motifs_buffer[start..end])
        .collect();
    let catalog_searchers: Vec<PreparedMotifSearcher<'_>> =
        uppercased_catalog_motifs.iter().map(|&motif| PreparedMotifSearcher::new(motif)).collect();

    scratch.catalog_repeat_counts.clear();
    scratch.catalog_repeat_counts.resize(number_of_catalog_motifs * number_of_alleles, 0);

    let uppercased_alleles_buffer = &scratch.uppercased_alleles_buffer;
    let resolve_allele = |allele_index: usize| -> &[u8] {
        match allele_refs[allele_index] {
            AlleleSliceRef::Borrowed(slice) => slice,
            AlleleSliceRef::UppercasedRange(start, end) => &uppercased_alleles_buffer[start..end],
        }
    };

    // Units discovered in any carried allele, in the order found, keeping only the first rotation of each
    let mut discovered_units: Vec<&[u8]> = Vec::new();

    for (allele_index, &carried) in is_allele_carried.iter().enumerate() {
        if !carried {
            continue;
        }
        let allele_sequence = resolve_allele(allele_index);
        if allele_sequence.is_empty() {
            continue;
        }

        // Fast path: if the entire allele is an exact pure repeat of a catalog motif (the common case in TRGT VCFs),
        // its strict LPS is known immediately
        let mut allele_is_a_pure_repeat_of_a_catalog_motif = false;
        for (motif_index, searcher) in catalog_searchers.iter().enumerate() {
            scratch.catalog_repeat_counts[motif_index * number_of_alleles + allele_index] =
                match searcher.exact_full_repeat_copy_count(allele_sequence) {
                    Some(full_count) => {
                        allele_is_a_pure_repeat_of_a_catalog_motif = true;
                        full_count
                    }
                    None => searcher.compute_lps(allele_sequence, &mut scratch.phase_scratch),
                };
        }

        // An allele that is a pure repeat of the only catalog motif holds no unit to discover, since every run of an
        // allowed length inside it is a repeat of a shorter unit or a rotation of that motif. With several catalog
        // motifs, the lengths another motif allows can find runs inside it (like CCG x3 in (CCGCCGCCGTT)3 at a locus
        // with MOTIFS=CAG,CCGCCGCCGTT).
        if only_known_motifs || (allele_is_a_pure_repeat_of_a_catalog_motif && number_of_catalog_motifs == 1) {
            continue;
        }

        discover_repeat_units_in_allele(
            allele_sequence,
            &uppercased_catalog_motifs,
            &mut scratch.discovery_scratch,
            |unit| {
                if !discovered_units.iter().any(|&found_unit| is_rotation_of(unit, found_unit)) {
                    discovered_units.push(unit);
                }
            },
        );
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
    discovered_units.sort_unstable_by(|unit1, unit2| unit1.len().cmp(&unit2.len()).then_with(|| unit1.cmp(unit2)));

    let number_of_discovered_units = discovered_units.len();
    scratch.discovered_repeat_counts.clear();
    scratch.discovered_repeat_counts.resize(number_of_discovered_units * number_of_alleles, 0);

    if number_of_discovered_units <= MAXIMUM_DISCOVERED_UNITS_FOR_SINGLE_PATTERN_SEARCH {
        // Skip building an Aho-Corasick DFA when only 1-3 units were discovered
        let unit_searchers: Vec<PreparedMotifSearcher<'_>> =
            discovered_units.iter().map(|&unit| PreparedMotifSearcher::new(unit)).collect();
        for (allele_index, &carried) in is_allele_carried.iter().enumerate() {
            if !carried {
                continue;
            }
            let allele_sequence = resolve_allele(allele_index);
            for (unit_index, searcher) in unit_searchers.iter().enumerate() {
                scratch.discovered_repeat_counts[unit_index * number_of_alleles + allele_index] =
                    searcher.compute_lps(allele_sequence, &mut scratch.phase_scratch);
            }
        }
    } else {
        let unit_searcher = MultiplePatternSearcher::from_slices(&discovered_units);
        scratch.temp_unit_counts.resize(number_of_discovered_units, 0);
        for (allele_index, &carried) in is_allele_carried.iter().enumerate() {
            if !carried {
                continue;
            }
            compute_longest_pure_segment_repeat_counts_into(
                resolve_allele(allele_index),
                &unit_searcher,
                &mut scratch.phase_scratch,
                &mut scratch.temp_unit_counts,
            );
            for (unit_index, &repeat_count) in scratch.temp_unit_counts.iter().enumerate() {
                scratch.discovered_repeat_counts[unit_index * number_of_alleles + allele_index] = repeat_count;
            }
        }
    }

    for (unit_index, &unit) in discovered_units.iter().enumerate() {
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
///
/// A record in which no sample has a called allele gets no rows, like in trgt-lps 0.11.0. Otherwise, for each allele
/// that some sample carries:
/// 1. the strict LPS of each catalog motif (INFO/MOTIFS);
/// 2. unless `only_known_motifs` is set, the search for repeat units, which reports every run of a unit whose length
///    is allowed for the catalog motif lengths and which isn't a rotation of a catalog motif (see the
///    repeat_unit_discovery module).
///
/// The rows are one per catalog motif in INFO/MOTIFS order, then, unless `only_known_motifs` is set, one per
/// discovered unit (the union over all carried alleles, keeping only the first rotation found of each unit, with
/// alleles searched in allele order), sorted by unit length and then by the unit itself. A discovered unit's value in
/// an allele is its strict LPS, like a catalog motif's.
///
/// Args:
///     line: the record line, without its line ending
///     number_of_samples: the number of samples in the `#CHROM` header line
///     only_known_motifs: write only the catalog motif rows and skip the search
///     scratch: reusable buffers
///     output: the rows are appended here, each ending with a newline
///
/// Returns:
///     an error message if the line isn't a valid record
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

    compute_output_rows_core(tandem_repeat_id, &catalog_motifs, &allele_refs, only_known_motifs, scratch, output);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Returns the output rows of one record line, computed by [`parse_and_compute_output_rows_into`].
    fn compute_rows(line: &str, number_of_samples: usize, only_known_motifs: bool) -> String {
        let mut output = Vec::new();
        parse_and_compute_output_rows_into(
            line,
            number_of_samples,
            only_known_motifs,
            &mut RecordProcessingScratch::default(),
            &mut output,
        )
        .unwrap();
        String::from_utf8(output).unwrap()
    }

    /// Returns the sample values of one output row with the given genotypes (allele indices in GT order, None for a
    /// missing allele), formatted by [`append_output_row_compact`].
    fn format_sample_values(sample_genotypes: &[&[Option<u32>]], repeat_count_by_allele_index: &[u32]) -> String {
        let mut genotypes = CompactSampleGenotypes::default();
        genotypes.clear();
        for sample_genotype in sample_genotypes {
            genotypes.ploidies.push(sample_genotype.len() as u32);
            genotypes.all_diploid &= sample_genotype.len() == 2;
            genotypes
                .allele_indices
                .extend(sample_genotype.iter().map(|allele_index| allele_index.unwrap_or(MISSING_ALLELE_INDEX)));
        }
        let mut output = Vec::new();
        append_output_row_compact(&mut output, b"x", b"m", &genotypes, repeat_count_by_allele_index, &mut Vec::new());
        String::from_utf8(output).unwrap().strip_prefix("x\tm\t").unwrap().strip_suffix('\n').unwrap().to_string()
    }

    #[test]
    fn sample_values_follow_the_genotype_order() {
        let repeat_count_by_allele_index = [13, 16, 3];
        // One sample at a time, and the same samples together (more than 4 samples use pre-formatted counts)
        let sample_genotypes: [&[Option<u32>]; 5] =
            [&[Some(0), Some(1)], &[Some(1), Some(0)], &[Some(2), None], &[None, Some(2)], &[Some(1)]];
        let expected_sample_values = ["13,16", "16,13", "3,.", ".,3", "16"];
        for (sample_genotype, expected_sample_value) in sample_genotypes.iter().zip(expected_sample_values) {
            assert_eq!(format_sample_values(&[sample_genotype], &repeat_count_by_allele_index), expected_sample_value);
        }
        assert_eq!(
            format_sample_values(&sample_genotypes, &repeat_count_by_allele_index),
            expected_sample_values.join("\t")
        );
        assert_eq!(
            format_sample_values(&sample_genotypes[..4].repeat(2), &repeat_count_by_allele_index),
            expected_sample_values[..4].repeat(2).join("\t")
        );
    }

    #[test]
    fn a_no_call_gives_one_dot_per_allele() {
        assert_eq!(format_sample_values(&[&[None, None]], &[13, 16]), ".,.");
        assert_eq!(format_sample_values(&[&[None]], &[13, 16]), ".");
        assert_eq!(format_sample_values(&[&[None, None, None]], &[13, 16]), ".,.,.");
        assert_eq!(
            format_sample_values(&[&[None, None], &[None], &[None, None, None], &[Some(1)], &[None, None]], &[13, 16]),
            ".,.\t.\t.,.,.\t16\t.,."
        );
    }

    #[test]
    fn header_line_lists_the_samples_in_order() {
        assert_eq!(format_header_line(&["S2".to_string(), "S1".to_string()]), "trid\tmotif\tS2\tS1\n");
        assert_eq!(format_header_line(&[]), "trid\tmotif\n");
    }

    #[test]
    fn catalog_rows_come_in_motifs_order_and_discovered_rows_are_sorted_by_length_then_string() {
        // REF: CAG x4 then CAACCG x3 (6bp multiple of 3bp, 18 bases) then T then TTC x3 (3bp, 9 bases) then A then
        // CCG x4 (3bp, 12 bases). ALT: CAG x6. CCG, TTC and the 6bp run are discovered; the 6bp run starts at the G of
        // the last CAG, so it is reported as GCAACC. Rows are sorted by length then alphabetically: CCG, TTC, GCAACC.
        let reference_allele =
            format!("T{}{}T{}A{}", "CAG".repeat(4), "CAACCG".repeat(3), "TTC".repeat(3), "CCG".repeat(4));
        let alternate_allele = format!("T{}", "CAG".repeat(6));
        let line = format!(
            "chr1\t100\t.\t{}\t{}\t.\t.\tTRID=locus1;MOTIFS=CAG,TTTTTTTTTT\tGT\t0/1\t1\t.",
            reference_allele, alternate_allele
        );
        assert_eq!(
            compute_rows(&line, 3, false),
            "locus1\tCAG\t4,6\t6\t.\n\
             locus1\tTTTTTTTTTT\t0,0\t0\t.\n\
             locus1\tCCG\t4,0\t0\t.\n\
             locus1\tTTC\t3,0\t0\t.\n\
             locus1\tGCAACC\t3,0\t0\t.\n"
        );
        assert_eq!(compute_rows(&line, 3, true), "locus1\tCAG\t4,6\t6\t.\nlocus1\tTTTTTTTTTT\t0,0\t0\t.\n");
    }

    #[test]
    fn a_unit_equal_to_a_catalog_motif_in_any_case_gets_no_discovered_row() {
        // The allele is GGCC x3 + GG + CCCTT x3. With only CCCTT (5bp -> allows 4..=6bp) in the catalog, GGCC is
        // discovered with value 4 (the 4th GGCC uses the CC at the start of the first CCCTT copy).
        let allele = format!("A{}GG{}", "GGCC".repeat(3), "CCCTT".repeat(3));
        let line = format!("chr1\t100\t.\t{}\t.\t.\t.\tTRID=x;MOTIFS=CCCTT\tGT\t0", allele);
        assert_eq!(compute_rows(&line, 1, false), "x\tCCCTT\t3\nx\tGGCC\t4\n");
        // With the catalog motif ggcc (compared in uppercase), ggcc gets only its catalog row, with the same count 4.
        let line_where_ggcc_is_a_catalog_motif =
            format!("chr1\t100\t.\t{}\t.\t.\t.\tTRID=x;MOTIFS=CCCTT,ggcc\tGT\t0", allele);
        assert_eq!(compute_rows(&line_where_ggcc_is_a_catalog_motif, 1, false), "x\tCCCTT\t3\nx\tggcc\t4\n");
    }

    #[test]
    fn discovered_unit_values_count_copies_that_overlap_catalog_motif_copies() {
        // At a CCCTT (5bp -> allows 4..=6bp) locus, GGCC x3 + GG interrupts the CCCTT copies. The next copy starts
        // with CC, so GGCC runs 4 copies in the sequence, and its value is 4 even though the 4th copy's CC is part of
        // a CCCTT copy.
        let reference_allele = format!("A{}{}GG{}", "CCCTT".repeat(5), "GGCC".repeat(3), "CCCTT".repeat(5));
        let alternate_allele = format!("A{}", "CCCTT".repeat(10));
        let line =
            format!("chr1\t100\t.\t{}\t{}\t.\t.\tTRID=x;MOTIFS=CCCTT\tGT\t0/1", reference_allele, alternate_allele);
        assert_eq!(compute_rows(&line, 1, false), "x\tCCCTT\t5,10\nx\tGGCC\t4,0\n");
    }

    #[test]
    fn discovered_unit_values_can_be_below_the_discovery_thresholds_in_other_alleles() {
        // CCG x4 (3bp, allowed for MOTIFS=CAG) is discovered in the REF allele as GCC x4, since its run starts at the
        // G of the last CAG; the ALT allele has GCC x2 and the second sample's allele has none.
        let line = format!(
            "chr1\t100\t.\tA{}{}\tA{}CCGCCGAA,A{}\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t0/1\t2",
            "CAG".repeat(3),
            "CCG".repeat(4),
            "CAG".repeat(3),
            "CAG".repeat(3)
        );
        assert_eq!(compute_rows(&line, 2, false), "x\tCAG\t3,3\t3\nx\tGCC\t4,2\t0\n");
    }

    #[test]
    fn a_record_in_which_no_sample_has_a_called_allele_gets_no_rows_in_either_mode() {
        // Every sample is a no-call, so neither catalog motif gets a row
        let line = format!(
            "chr1\t100\t.\tT{}\tT{}\t.\t.\tTRID=x;MOTIFS=CAG,AG\tGT\t./.\t.\t.|.",
            "CAG".repeat(3),
            "CAG".repeat(2)
        );
        assert_eq!(compute_rows(&line, 3, false), "");
        assert_eq!(compute_rows(&line, 3, true), "");

        // A record of a VCF without samples gets no rows either
        let line_without_samples = format!("chr1\t100\t.\tT{}\t.\t.\t.\tTRID=x;MOTIFS=CAG", "CAG".repeat(3));
        assert_eq!(compute_rows(&line_without_samples, 0, false), "");
        assert_eq!(compute_rows(&line_without_samples, 0, true), "");
    }

    #[test]
    fn one_called_allele_in_one_sample_is_enough_for_a_record_to_get_rows() {
        let line = format!("chr1\t100\t.\tT{}\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t./.\t.\t./0", "CAG".repeat(3));
        assert_eq!(compute_rows(&line, 3, false), "x\tCAG\t.,.\t.\t.,3\n");
        assert_eq!(compute_rows(&line, 3, true), "x\tCAG\t.,.\t.\t.,3\n");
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
        assert_eq!(compute_rows(&line, 1, false), "x\tCAG\t4,4\n");
    }

    #[test]
    fn motif_length_restriction_filters_disallowed_lengths_and_allows_multiples() {
        // At a CAG (3bp) locus: A x10 (1bp) and GT x6 (2bp) and ACGT x3 (4bp) are ignored, while CCG x3 (3bp) and the
        // 6bp run are discovered. The 6bp run starts at the last CCG, so it is reported as CCGCAA x3.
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
        assert_eq!(compute_rows(&line, 1, false), "x\tCAG\t3\nx\tCCG\t3\nx\tCCGCAA\t3\n");
    }

    #[test]
    fn a_unit_interleaving_catalog_motif_copies_with_other_sequence_is_discovered() {
        // REF: (AAG)6 (AAGAGG)10 (AAG)3. The 6bp run has 10 copies, starting at the G before the first AAGAGG (so in
        // the rotation GAAGAG). ALT: (AAGAGG)4 inside AAG copies. The second sample's allele is pure AAG.
        let reference_allele = format!("T{}{}{}", "AAG".repeat(6), "AAGAGG".repeat(10), "AAG".repeat(3));
        let alternate_allele = format!("T{}{}{}", "AAG".repeat(2), "AAGAGG".repeat(4), "AAG".repeat(2));
        let line = format!(
            "chr1\t100\t.\t{}\t{},T{}\t.\t.\tTRID=x;MOTIFS=AAG\tGT\t0/1\t2",
            reference_allele,
            alternate_allele,
            "AAG".repeat(5)
        );
        assert_eq!(compute_rows(&line, 2, false), "x\tAAG\t7,3\t5\nx\tGAAGAG\t10,4\t0\n");
        assert_eq!(compute_rows(&line, 2, true), "x\tAAG\t7,3\t5\n");
    }

    #[test]
    fn overlapping_runs_of_different_allowed_lengths_are_all_reported() {
        // At a GGT locus, both the three CAA x3 runs and the CAACAACAACCG x3 run that contains them are reported
        let line = format!("chr1\t100\t.\tT{}\t.\t.\t.\tTRID=x;MOTIFS=GGT\tGT\t0", "CAACAACAACCG".repeat(3));
        assert_eq!(compute_rows(&line, 1, false), "x\tGGT\t0\nx\tCAA\t3\nx\tCAACAACAACCG\t3\n");
    }

    #[test]
    fn discovered_units_get_one_row_per_repeat_in_the_first_rotation_found() {
        // REF: (AAG)2 (AAGAGG)5, where the run starts at the G before the first AAGAGG, giving GAAGAG x5. ALT:
        // (AGGAAG)5, where the run gives AGGAAG x5, a rotation of GAAGAG. Only the REF allele's rotation, found first,
        // gets a row, and ALT has 4 whole GAAGAG copies.
        let line = format!(
            "chr1\t100\t.\tT{}{}\tT{}\t.\t.\tTRID=x;MOTIFS=AAG\tGT\t0/1",
            "AAG".repeat(2),
            "AAGAGG".repeat(5),
            "AGGAAG".repeat(5)
        );
        assert_eq!(compute_rows(&line, 1, false), "x\tAAG\t3,1\nx\tGAAGAG\t5,4\n");
    }

    #[test]
    fn a_run_of_a_motif_one_base_longer_than_the_catalog_motif_is_discovered() {
        // At a CCCTT (5bp -> allows 4..=6bp) locus, (CCCCTT)6 contains a CCCTT copy in each of its copies. Its run
        // starts at the CCCTT before the first CCCCTT, so it is reported as CCCTTC x7.
        let allele = format!("T{}{}{}", "CCCTT".repeat(5), "CCCCTT".repeat(6), "CCCTT".repeat(3));
        let line = format!("chr1\t100\t.\t{}\t.\t.\t.\tTRID=x;MOTIFS=CCCTT\tGT\t0", allele);
        assert_eq!(compute_rows(&line, 1, false), "x\tCCCTT\t5\nx\tCCCTTC\t7\n");
    }

    #[test]
    fn an_allele_that_is_a_pure_repeat_of_one_of_several_catalog_motifs_is_still_searched() {
        // The allele is exactly (CCGCCGCCGTT)3, a pure repeat of the second catalog motif, but CAG allows 3bp units,
        // so CCG x3 is discovered
        let line = format!("chr1\t100\t.\tA{}\t.\t.\t.\tTRID=x;MOTIFS=CAG,CCGCCGCCGTT\tGT\t0", "CCGCCGCCGTT".repeat(3));
        assert_eq!(compute_rows(&line, 1, false), "x\tCAG\t0\nx\tCCGCCGCCGTT\t3\nx\tCCG\t3\n");
    }

    #[test]
    fn a_discovered_unit_that_is_a_rotation_of_a_catalog_motif_gets_only_its_catalog_row() {
        // The search finds GAAGAG x5 (starting at the G before the first AAGAGG), a rotation of the catalog motif
        // AAGAGG
        let allele = format!("T{}{}", "AAG".repeat(2), "AAGAGG".repeat(5));
        let line = format!("chr1\t100\t.\t{}\t.\t.\t.\tTRID=x;MOTIFS=AAG,AAGAGG\tGT\t0", allele);
        assert_eq!(compute_rows(&line, 1, false), "x\tAAG\t3\nx\tAAGAGG\t5\n");
    }

    #[test]
    fn many_samples_with_lowercase_alleles_and_four_discovered_units_in_all_diploid_and_mixed_ploidy_records() {
        // Exercises pre-formatted allele counts (>4 samples), lowercase alleles and >3 discovered units (searched all
        // at once). REF: CAG x3, then CCG x4, TTG x4 and AAC x4 (discovered as GCC x4 and GTT x4, since those runs
        // start at the G before them), then CAACCG x3. ALT: CAG x5, with none of the discovered units.
        let ref_allele = format!(
            "t{}{}{}{}{}",
            "cag".repeat(3),
            "ccg".repeat(4),
            "ttg".repeat(4),
            "aac".repeat(4),
            "caaccg".repeat(3)
        );
        let alt_allele = format!("T{}", "CAG".repeat(5));
        let line_where_every_sample_is_diploid = format!(
            "chr1\t100\t.\t{}\t{}\t.\t.\tTRID=locus_big;MOTIFS=CAG\tGT\t0/1\t1/1\t0/0\t./.\t0|1\t1/.",
            ref_allele, alt_allele
        );
        assert_eq!(
            compute_rows(&line_where_every_sample_is_diploid, 6, false),
            "locus_big\tCAG\t3,5\t5,5\t3,3\t.,.\t3,5\t5,.\n\
             locus_big\tAAC\t4,0\t0,0\t4,4\t.,.\t4,0\t0,.\n\
             locus_big\tGCC\t4,0\t0,0\t4,4\t.,.\t4,0\t0,.\n\
             locus_big\tGTT\t4,0\t0,0\t4,4\t.,.\t4,0\t0,.\n\
             locus_big\tCAACCG\t3,0\t0,0\t3,3\t.,.\t3,0\t0,.\n"
        );
        // The second and fourth samples are a haploid call and a haploid no-call
        let line_with_haploid_samples = format!(
            "chr1\t100\t.\t{}\t{}\t.\t.\tTRID=locus_big;MOTIFS=CAG\tGT\t0/1\t1\t0/0\t.\t0|1\t1/.",
            ref_allele, alt_allele
        );
        assert_eq!(
            compute_rows(&line_with_haploid_samples, 6, false),
            "locus_big\tCAG\t3,5\t5\t3,3\t.\t3,5\t5,.\n\
             locus_big\tAAC\t4,0\t0\t4,4\t.\t4,0\t0,.\n\
             locus_big\tGCC\t4,0\t0\t4,4\t.\t4,0\t0,.\n\
             locus_big\tGTT\t4,0\t0\t4,4\t.\t4,0\t0,.\n\
             locus_big\tCAACCG\t3,0\t0\t3,3\t.\t3,0\t0,.\n"
        );
    }
}
