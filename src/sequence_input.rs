//! Sequence mode: when the command-line argument is a nucleotide sequence instead of a VCF, report the repeat whose
//! strict run covers the most bases, or, given catalog motifs, the strict LPS of each catalog motif and of each repeat
//! unit discovered in the sequence, as VCF mode would report them for a record whose only allele is the sequence.

use crate::longest_pure_segment::{PreparedMotifSearcher, StreamingPhaseScratch};
use crate::repeat_unit_discovery::{
    discover_repeat_units_in_allele, find_repeat_run_covering_the_most_bases, is_rotation_of, RepeatDiscoveryScratch,
};

/// Returns the argument as an uppercase nucleotide sequence if it is made only of A, C, G and T (in either case).
///
/// Args:
///     text: the command-line argument
///
/// Returns:
///     the uppercase sequence, or None if the text is empty or has any other character
pub fn parse_nucleotide_sequence(text: &str) -> Option<Vec<u8>> {
    let sequence = text.as_bytes().to_ascii_uppercase();
    if !sequence.is_empty() && sequence.iter().all(|base| matches!(base, b'A' | b'C' | b'G' | b'T')) {
        Some(sequence)
    } else {
        None
    }
}

/// Describes the repeat whose strict run covers the most bases in a sequence, searching the whole sequence with the
/// same copy, span and primitivity rules as the search for repeat units in VCF alleles (at least 3 copies covering at
/// least 9 bases, a primitive unit). Without catalog motifs, there are no motif lengths to restrict the search, so
/// every unit length up to a third of the sequence is searched, and only one run is reported: ties go to the shorter
/// unit, then to the leftmost run.
///
/// Args:
///     sequence: the uppercase sequence
///
/// Returns:
///     the unit, " x " and its number of copies (e.g. "CAG x 12"), or "no repeat found"
pub fn describe_longest_repeat_in_sequence(sequence: &[u8]) -> String {
    match find_repeat_run_covering_the_most_bases(sequence) {
        Some(run) => format!(
            "{} x {}",
            String::from_utf8_lossy(&sequence[run.start_position..run.start_position + run.unit_length]),
            run.number_of_copies
        ),
        None => "no repeat found".to_string(),
    }
}

/// Describes the strict LPS of each catalog motif in a sequence, and then of each repeat unit discovered in it, with the
/// same rules and order as the rows of a VCF record whose only allele is the sequence and whose INFO/MOTIFS are the
/// catalog motifs: the catalog motifs in the order given, then, unless `only_known_motifs` is set, the discovered units
/// (keeping only the first rotation found of each), sorted by length and then alphabetically.
///
/// Args:
///     sequence: the uppercase sequence
///     catalog_motifs: the uppercase catalog motifs
///     only_known_motifs: describe only the catalog motifs, and skip the search for repeat units
///
/// Returns:
///     one line per motif, without a final newline: the motif, " x " and its strict LPS (e.g. "AAG x 7\nGAAGAG x 10")
pub fn describe_motif_repeats_in_sequence(
    sequence: &[u8],
    catalog_motifs: &[Vec<u8>],
    only_known_motifs: bool,
) -> String {
    let catalog_motifs: Vec<&[u8]> = catalog_motifs.iter().map(Vec::as_slice).collect();
    let mut discovered_units: Vec<&[u8]> = Vec::new();
    if !only_known_motifs {
        discover_repeat_units_in_allele(sequence, &catalog_motifs, &mut RepeatDiscoveryScratch::default(), |unit| {
            if !discovered_units.iter().any(|&found_unit| is_rotation_of(unit, found_unit)) {
                discovered_units.push(unit);
            }
        });
        discovered_units.sort_unstable_by(|unit1, unit2| unit1.len().cmp(&unit2.len()).then_with(|| unit1.cmp(unit2)));
    }
    let mut phase_scratch = StreamingPhaseScratch::default();
    catalog_motifs
        .iter()
        .chain(&discovered_units)
        .map(|&motif| {
            format!(
                "{} x {}",
                String::from_utf8_lossy(motif),
                PreparedMotifSearcher::new(motif).compute_lps(sequence, &mut phase_scratch)
            )
        })
        .collect::<Vec<_>>()
        .join("\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn describe(text: &str) -> String {
        describe_longest_repeat_in_sequence(&parse_nucleotide_sequence(text).unwrap())
    }

    #[test]
    fn only_sequences_of_a_c_g_and_t_in_either_case_are_accepted_and_uppercased() {
        assert_eq!(parse_nucleotide_sequence("ACGT"), Some(b"ACGT".to_vec()));
        assert_eq!(parse_nucleotide_sequence("acgTa"), Some(b"ACGTA".to_vec()));
        assert_eq!(parse_nucleotide_sequence(""), None);
        assert_eq!(parse_nucleotide_sequence("ACGN"), None);
        assert_eq!(parse_nucleotide_sequence("data.vcf"), None);
        assert_eq!(parse_nucleotide_sequence("ACG T"), None);
    }

    #[test]
    fn a_simple_cag_repeat() {
        assert_eq!(describe("TTCAGCAGCAGCAGTT"), "CAG x 4");
    }

    #[test]
    fn the_unit_is_the_rotation_where_the_longest_run_starts() {
        // The G before the first CAG starts a run of GCA x4, which is leftmost among the runs covering 12 bases
        assert_eq!(describe("TGCAGCAGCAGCAGTT"), "GCA x 4");
    }

    #[test]
    fn the_repeat_covering_more_bases_wins() {
        // CAG x3 covers 9 bases and AT x6 covers 12
        assert_eq!(describe("CAGCAGCAGCCATATATATATATGG"), "AT x 6");
        // CAG x5 covers 15 bases and A x10 covers 10, so the longer unit wins here
        assert_eq!(describe("CAGCAGCAGCAGCAGTAAAAAAAAAAT"), "CAG x 5");
    }

    #[test]
    fn ties_go_to_the_shorter_unit_then_to_the_leftmost_run() {
        // A x12 and AAG x4 both cover 12 bases
        assert_eq!(describe("AAAAAAAAAAAAGAAGAAGAAG"), "A x 12");
        // CAG x3 and GTA x3 both cover 9 bases and have the same unit length
        assert_eq!(describe("CAGCAGCAGTTGTAGTAGTA"), "CAG x 3");
    }

    #[test]
    fn lowercase_input() {
        assert_eq!(describe("ttcagcagcagcagtt"), "CAG x 4");
    }

    #[test]
    fn no_repeat_found() {
        assert_eq!(describe("ACGTACGT"), "no repeat found");
        assert_eq!(describe("AAAAAAAA"), "no repeat found");
        assert_eq!(describe("A"), "no repeat found");
    }

    #[test]
    fn units_are_primitive_and_reported_as_their_exact_string() {
        assert_eq!(describe("ATATATATATAT"), "AT x 6");
        assert_eq!(describe("GTATATATATATG"), "TA x 5");
    }

    /// Returns [`describe_motif_repeats_in_sequence`] for a sequence and comma-separated catalog motifs.
    fn describe_with_motifs(sequence: &str, catalog_motifs: &str, only_known_motifs: bool) -> String {
        describe_motif_repeats_in_sequence(
            &parse_nucleotide_sequence(sequence).unwrap(),
            &catalog_motifs.split(',').map(|motif| parse_nucleotide_sequence(motif).unwrap()).collect::<Vec<_>>(),
            only_known_motifs,
        )
    }

    /// Returns the VCF-mode rows of a record whose only allele is the sequence, as "MOTIF x N" lines.
    fn describe_with_vcf_mode(sequence: &str, catalog_motifs: &str, only_known_motifs: bool) -> String {
        let mut output = Vec::new();
        crate::record_processing::parse_and_compute_output_rows_into(
            &format!("chr1\t100\t.\tT{}\t.\t.\t.\tTRID=x;MOTIFS={}\tGT\t0", sequence, catalog_motifs),
            1,
            only_known_motifs,
            &mut crate::record_processing::RecordProcessingScratch::default(),
            &mut output,
        )
        .unwrap();
        String::from_utf8(output)
            .unwrap()
            .lines()
            .map(|row| row.split('\t').skip(1).collect::<Vec<_>>().join(" x "))
            .collect::<Vec<_>>()
            .join("\n")
    }

    #[test]
    fn with_motifs_each_catalog_motif_then_each_discovered_unit() {
        let sequence = ["AAG".repeat(6), "AAGAGG".repeat(10), "AAG".repeat(3)].concat();
        assert_eq!(describe_with_motifs(&sequence, "AAG", false), "AAG x 7\nGAAGAG x 10");
        assert_eq!(describe_with_motifs(&sequence, "AAG,CCG", true), "AAG x 7\nCCG x 0");
    }

    #[test]
    fn with_motifs_the_lines_match_the_rows_of_vcf_mode() {
        let sequences_and_catalog_motifs = [
            (["AAG".repeat(6), "AAGAGG".repeat(10), "AAG".repeat(3)].concat(), "AAG"),
            ("CAG".repeat(5), "CAG"),
            (
                [
                    "CAG".repeat(3),
                    "A".repeat(10),
                    "GT".repeat(6),
                    "ACGT".repeat(3),
                    "CCG".repeat(3),
                    "CAACCG".repeat(3),
                ]
                .concat(),
                "CAG",
            ),
            ("CAACAACAACCG".repeat(3), "GGT"),
            (["AAG".repeat(2), "AAGAGG".repeat(5), "AGGAAG".repeat(5)].concat(), "AAG"),
            ("CCGCCGCCGTT".repeat(3), "CAG,CCGCCGCCGTT"),
            (["AAG".repeat(2), "AAGAGG".repeat(5)].concat(), "AAG,AAGAGG"),
            (["CAG".repeat(3), "CCG".repeat(4), "TTG".repeat(4), "AAC".repeat(4), "CAACCG".repeat(3)].concat(), "CAG"),
        ];
        for (sequence, catalog_motifs) in &sequences_and_catalog_motifs {
            for only_known_motifs in [false, true] {
                assert_eq!(
                    describe_with_motifs(sequence, catalog_motifs, only_known_motifs),
                    describe_with_vcf_mode(sequence, catalog_motifs, only_known_motifs),
                    "{} with MOTIFS={}",
                    sequence,
                    catalog_motifs
                );
            }
        }
    }
}
