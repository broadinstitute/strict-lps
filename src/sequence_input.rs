//! Sequence mode: when the command-line argument is a nucleotide sequence instead of a VCF, report the repeat whose
//! strict run covers the most bases.

use crate::repeat_unit_discovery::find_repeat_run_covering_the_most_bases;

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
/// same copy, span, primitivity and tie-breaking rules as the search for repeat units in VCF alleles (at least 3 copies
/// covering at least 9 bases, a primitive unit; ties go to the shorter unit, then to the leftmost run). Unlike VCF mode,
/// there are no catalog motif lengths to restrict the search, so every unit length up to a third of the sequence is
/// searched.
///
/// Args:
///     sequence: the uppercase sequence
///
/// Returns:
///     the unit, " x " and its number of copies (e.g. "CAG x 12"), or "no repeat found"
pub fn describe_longest_repeat_in_sequence(sequence: &[u8]) -> String {
    match find_repeat_run_covering_the_most_bases(sequence, &[(0, sequence.len())]) {
        Some(run) => format!(
            "{} x {}",
            String::from_utf8_lossy(&sequence[run.start_position..run.start_position + run.unit_length]),
            run.number_of_copies
        ),
        None => "no repeat found".to_string(),
    }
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
}
