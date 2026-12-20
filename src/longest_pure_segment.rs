//! Finding every copy of a motif in a sequence, and counting the longest run of consecutive exact copies. All
//! sequences and motifs passed to these functions must already be uppercase.

use memchr::memmem;

use crate::multiple_pattern_search::MultiplePatternSearcher;

/// Returns, for each prefix of `pattern`, the length of the longest proper prefix of that prefix that is also its
/// suffix. This is the table that the Knuth-Morris-Pratt search uses to continue after a mismatch.
///
/// Args:
///     pattern: the string to build the table for
///
/// Returns:
///     a vector with one length per prefix: entry `i` describes `pattern[..=i]`
pub fn compute_lengths_of_longest_prefix_that_is_also_a_suffix(pattern: &[u8]) -> Vec<usize> {
    let mut lengths = Vec::new();
    fill_lengths_of_longest_prefix_that_is_also_a_suffix(pattern, &mut lengths);
    lengths
}

/// Like [`compute_lengths_of_longest_prefix_that_is_also_a_suffix`], filling a reusable vector instead of allocating
/// one.
///
/// Args:
///     pattern: the string to build the table for
///     lengths: replaced with one length per prefix: entry `i` describes `pattern[..=i]`
pub fn fill_lengths_of_longest_prefix_that_is_also_a_suffix(pattern: &[u8], lengths: &mut Vec<usize>) {
    lengths.clear();
    lengths.resize(pattern.len(), 0);
    let mut current_length = 0;
    for position in 1..pattern.len() {
        while current_length > 0 && pattern[position] != pattern[current_length] {
            current_length = lengths[current_length - 1];
        }
        if pattern[position] == pattern[current_length] {
            current_length += 1;
        }
        lengths[position] = current_length;
    }
}

/// Returns the start position of every occurrence of `pattern` in `sequence`, overlapping occurrences included, in
/// increasing order. Uses the Knuth-Morris-Pratt search, so the time grows with the sum of the two lengths, never
/// their product. Only tests use it, as a reference to check the searchers against.
///
/// Args:
///     sequence: the sequence to search
///     pattern: the string to look for
///
/// Returns:
///     the 0-based start positions, empty if `pattern` is empty or doesn't occur
#[cfg(test)]
pub fn find_all_occurrence_start_positions(sequence: &[u8], pattern: &[u8]) -> Vec<usize> {
    let mut start_positions = Vec::new();
    if pattern.is_empty() || pattern.len() > sequence.len() {
        return start_positions;
    }
    let lengths_of_longest_prefix_that_is_also_a_suffix =
        compute_lengths_of_longest_prefix_that_is_also_a_suffix(pattern);
    let mut number_of_matched_pattern_bases = 0;
    for (position, &base) in sequence.iter().enumerate() {
        while number_of_matched_pattern_bases > 0 && pattern[number_of_matched_pattern_bases] != base {
            number_of_matched_pattern_bases =
                lengths_of_longest_prefix_that_is_also_a_suffix[number_of_matched_pattern_bases - 1];
        }
        if pattern[number_of_matched_pattern_bases] == base {
            number_of_matched_pattern_bases += 1;
        }
        if number_of_matched_pattern_bases == pattern.len() {
            start_positions.push(position + 1 - pattern.len());
            number_of_matched_pattern_bases =
                lengths_of_longest_prefix_that_is_also_a_suffix[number_of_matched_pattern_bases - 1];
        }
    }
    start_positions
}

/// Returns the largest number of consecutive copies among the given copy positions, where a copy at position `p`
/// continues the run of the copy at `p - motif_length`. It visits only the positions where the motif occurs: the run
/// that ends with the copy at a position is one longer than the run that ends with the copy one motif length earlier.
/// A second index walks forward through the same sorted positions to find that earlier copy. Only tests use it, as a
/// reference to check the searchers against.
///
/// Args:
///     copy_start_positions: start positions of the copies to consider, in increasing order
///     motif_length: the motif's length (at least 1)
///
/// Returns:
///     the number of copies in the longest run, 0 if there are no copies
#[cfg(test)]
pub fn compute_longest_run_of_consecutive_copies(copy_start_positions: &[usize], motif_length: usize) -> u32 {
    let mut run_length_ending_with_copy = Vec::with_capacity(copy_start_positions.len());
    let mut longest_run_length = 0;
    // Index of the first copy that could still be the copy just before a later copy
    let mut index_of_possible_previous_copy = 0;
    for &position in copy_start_positions {
        let mut run_length = 1;
        if position >= motif_length {
            let previous_copy_position = position - motif_length;
            // previous_copy_position is less than position, so this stops at or before the current copy
            while copy_start_positions[index_of_possible_previous_copy] < previous_copy_position {
                index_of_possible_previous_copy += 1;
            }
            if copy_start_positions[index_of_possible_previous_copy] == previous_copy_position {
                run_length = run_length_ending_with_copy[index_of_possible_previous_copy] + 1;
            }
        }
        run_length_ending_with_copy.push(run_length);
        longest_run_length = longest_run_length.max(run_length);
    }
    longest_run_length
}

/// Reusable scratch buffers for streaming strict-LPS counting without allocating match position lists.
#[derive(Default)]
pub struct StreamingPhaseScratch {
    last_end_by_phase: Vec<usize>,
    run_length_by_phase: Vec<u32>,
    phase_offsets_by_unit: Vec<usize>,
}

impl StreamingPhaseScratch {
    /// Forgets every run and makes room for `number_of_phases` phases. A phase holds the copies whose start positions
    /// are equal modulo the motif length, since a copy can only continue the run of the copy one motif length before it.
    fn reset_phases(&mut self, number_of_phases: usize) {
        self.last_end_by_phase.clear();
        self.last_end_by_phase.resize(number_of_phases, usize::MAX);
        self.run_length_by_phase.clear();
        self.run_length_by_phase.resize(number_of_phases, 0);
    }

    /// Records a copy of a motif in its phase and returns the number of consecutive copies in the run it ends: one more
    /// than the run of the phase's previous copy if that copy ends where this one starts, else 1. Copies must be
    /// recorded in increasing order of start position within each phase.
    ///
    /// Args:
    ///     phase: the index of the copy's phase among the phases made by [`Self::reset_phases`]
    ///     start_position: the copy's start position
    ///     motif_length: the motif's length
    #[inline]
    fn record_copy(&mut self, phase: usize, start_position: usize, motif_length: usize) -> u32 {
        let run_length =
            if self.last_end_by_phase[phase] == start_position { self.run_length_by_phase[phase] + 1 } else { 1 };
        self.last_end_by_phase[phase] = start_position + motif_length;
        self.run_length_by_phase[phase] = run_length;
        run_length
    }
}

/// A precompiled searcher for one uppercase motif, built once per record and reused across every allele.
///
/// Fuses searching and strict-LPS run counting into a single streaming pass with zero per-occurrence heap
/// allocations:
/// - 1-byte motifs use SIMD `memchr` + tight run counting.
/// - Non-self-overlapping motifs (`lps[m - 1] == 0`, ~90% of TR motifs) use SIMD `memmem` + direct copy-by-copy runs.
/// - Self-overlapping motifs use SIMD `memmem` to skip gaps and KMP + `O(m)` phase arrays across overlapping regions,
///   preserving strict `O(N)` worst-case time.
pub struct PreparedMotifSearcher<'a> {
    motif: &'a [u8],
    /// Minimum shift between overlapping copies (`motif.len() - lps[motif.len() - 1]`).
    minimum_shift: usize,
    /// KMP failure table, populated only when `motif.len() > 1` and the motif can overlap itself.
    kmp_lps: Vec<usize>,
    /// SIMD substring finder, populated when `motif.len() > 1`.
    finder: Option<memmem::Finder<'a>>,
}

impl<'a> PreparedMotifSearcher<'a> {
    pub fn new(motif: &'a [u8]) -> Self {
        let m = motif.len();
        if m <= 1 {
            return Self { motif, minimum_shift: m, kmp_lps: Vec::new(), finder: None };
        }
        let kmp_lps = compute_lengths_of_longest_prefix_that_is_also_a_suffix(motif);
        let minimum_shift = m - kmp_lps[m - 1];
        let finder = Some(memmem::Finder::new(motif));
        if minimum_shift == m {
            // Non-self-overlapping motif never needs the KMP table during search
            Self { motif, minimum_shift, kmp_lps: Vec::new(), finder }
        } else {
            Self { motif, minimum_shift, kmp_lps, finder }
        }
    }

    /// Returns `Some(copy_count)` if `sequence` is non-empty and consists entirely of exact consecutive copies of
    /// `self.motif`. When true, `copy_count` is guaranteed to equal the strict LPS.
    #[inline]
    pub fn exact_full_repeat_copy_count(&self, sequence: &[u8]) -> Option<u32> {
        let m = self.motif.len();
        let len = sequence.len();
        if m == 0 || len == 0 || !len.is_multiple_of(m) {
            return None;
        }
        if &sequence[..m] == self.motif && sequence[..len - m] == sequence[m..] {
            Some((len / m) as u32)
        } else {
            None
        }
    }

    /// Computes the strict LPS of `self.motif` in `sequence`.
    pub fn compute_lps(&self, sequence: &[u8], scratch: &mut StreamingPhaseScratch) -> u32 {
        let m = self.motif.len();
        if m == 0 || m > sequence.len() {
            return 0;
        }
        if m == 1 {
            let target = self.motif[0];
            let mut pos = 0usize;
            let mut longest_run = 0u32;
            while pos < sequence.len() {
                let Some(offset) = memchr::memchr(target, &sequence[pos..]) else {
                    break;
                };
                let start = pos + offset;
                let mut end = start + 1;
                while end < sequence.len() && sequence[end] == target {
                    end += 1;
                }
                let run_length = (end - start) as u32;
                if run_length > longest_run {
                    longest_run = run_length;
                }
                // sequence[end] != target (or end == sequence.len()), so the next match can't start before end + 1
                pos = end + 1;
            }
            return longest_run;
        }

        let finder = self.finder.as_ref().unwrap();
        if self.minimum_shift == m {
            // Copies cannot overlap, so every run is a contiguous chain of adjacent matches
            let mut pos = 0usize;
            let mut longest_run = 0u32;
            while pos + m <= sequence.len() {
                let Some(offset) = finder.find(&sequence[pos..]) else {
                    break;
                };
                let run_start = pos + offset;
                let mut run_end = run_start + m;
                let mut run_copies = 1u32;
                while run_end + m <= sequence.len() && &sequence[run_end..run_end + m] == self.motif {
                    run_end += m;
                    run_copies += 1;
                }
                if run_copies > longest_run {
                    longest_run = run_copies;
                }
                // No copy can overlap [run_end - m..run_end), and run_end itself didn't match
                pos = run_end + 1;
            }
            return longest_run;
        }

        // Self-overlapping motif: SIMD `memmem` skips non-matching spans; once a match is found, KMP continues while
        // `matched > 0` and streams occurrences into an O(m) phase table.
        scratch.reset_phases(m);
        let mut longest_run = 0u32;
        let mut record_match = |start_position: usize| {
            longest_run = longest_run.max(scratch.record_copy(start_position % m, start_position, m));
        };

        let border_after_full_match = self.kmp_lps[m - 1];
        let mut search_pos = 0usize;
        while search_pos + m <= sequence.len() {
            let Some(offset) = finder.find(&sequence[search_pos..]) else {
                break;
            };
            let match_start = search_pos + offset;
            record_match(match_start);
            let mut matched = border_after_full_match;
            let mut idx = match_start + m;
            while idx < sequence.len() && matched > 0 {
                let base = sequence[idx];
                while matched > 0 && self.motif[matched] != base {
                    matched = self.kmp_lps[matched - 1];
                }
                if self.motif[matched] == base {
                    matched += 1;
                    if matched == m {
                        record_match(idx + 1 - m);
                        matched = border_after_full_match;
                    }
                }
                idx += 1;
            }
            // Either idx == sequence.len(), or matched == 0 after sequence[idx - 1], meaning no prefix of motif ends at
            // idx - 1 and no unreported occurrence can start before idx.
            search_pos = idx;
        }
        longest_run
    }
}

/// Returns, for each of several units, its strict longest pure segment in `sequence`: the largest number of
/// consecutive exact copies, starting at any position. All units are found in one pass, streaming directly into an
/// O(sum unit len) phase table without allocating per-occurrence position vectors.
///
/// Args:
///     sequence: the uppercase sequence to search
///     unit_searcher: a searcher built from the uppercase units
///
/// Returns:
///     the number of copies for each unit, in the searcher's order, 0 for a unit with no copy
pub fn compute_longest_pure_segment_repeat_counts(
    sequence: &[u8],
    unit_searcher: &MultiplePatternSearcher,
) -> Vec<u32> {
    let mut scratch = StreamingPhaseScratch::default();
    let mut longest_run_by_unit = vec![0u32; unit_searcher.number_of_patterns()];
    compute_longest_pure_segment_repeat_counts_into(sequence, unit_searcher, &mut scratch, &mut longest_run_by_unit);
    longest_run_by_unit
}

/// Streaming version of [`compute_longest_pure_segment_repeat_counts`] that reuses scratch and writes results directly
/// into `longest_run_by_unit` (which must have length `unit_searcher.number_of_patterns()`).
pub fn compute_longest_pure_segment_repeat_counts_into(
    sequence: &[u8],
    unit_searcher: &MultiplePatternSearcher,
    scratch: &mut StreamingPhaseScratch,
    longest_run_by_unit: &mut [u32],
) {
    longest_run_by_unit.fill(0);
    let number_of_units = unit_searcher.number_of_patterns();
    if number_of_units == 0 {
        return;
    }

    scratch.phase_offsets_by_unit.clear();
    let mut total_phases = 0usize;
    for unit_index in 0..number_of_units {
        scratch.phase_offsets_by_unit.push(total_phases);
        total_phases += unit_searcher.pattern_length(unit_index);
    }
    scratch.reset_phases(total_phases);

    unit_searcher.find_all_occurrences(sequence, |unit_index, start_position| {
        let unit_length = unit_searcher.pattern_length(unit_index);
        let phase = if unit_length == 1 { 0 } else { start_position % unit_length };
        let run_length =
            scratch.record_copy(scratch.phase_offsets_by_unit[unit_index] + phase, start_position, unit_length);
        longest_run_by_unit[unit_index] = longest_run_by_unit[unit_index].max(run_length);
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Reference implementation of the strict LPS of a motif in a sequence: the longest run among all of the motif's
    /// copies, found with a Knuth-Morris-Pratt search. Used to check [`PreparedMotifSearcher`] and
    /// [`MultiplePatternSearcher`].
    fn compute_longest_pure_segment_repeat_count(sequence: &[u8], motif: &[u8]) -> u32 {
        compute_longest_run_of_consecutive_copies(&find_all_occurrence_start_positions(sequence, motif), motif.len())
    }

    fn find_all_occurrence_start_positions_by_comparing_every_window(sequence: &[u8], pattern: &[u8]) -> Vec<usize> {
        if pattern.is_empty() || pattern.len() > sequence.len() {
            return Vec::new();
        }
        (0..=sequence.len() - pattern.len())
            .filter(|&position| &sequence[position..position + pattern.len()] == pattern)
            .collect()
    }

    #[test]
    fn occurrences_include_overlapping_copies_and_match_a_window_by_window_search() {
        assert_eq!(find_all_occurrence_start_positions(b"ATATATA", b"ATA"), vec![0, 2, 4]);
        assert_eq!(find_all_occurrence_start_positions(b"AAAA", b"AA"), vec![0, 1, 2]);
        assert_eq!(find_all_occurrence_start_positions(b"ACGT", b""), Vec::<usize>::new());
        assert_eq!(find_all_occurrence_start_positions(b"AC", b"ACG"), Vec::<usize>::new());
        let sequence = b"AABAABAAABAABAABAAABAAAAB";
        for pattern in [&b"AAB"[..], b"AABAA", b"ABA", b"AAAB", b"B", b"AABAABAAAB"] {
            assert_eq!(
                find_all_occurrence_start_positions(sequence, pattern),
                find_all_occurrence_start_positions_by_comparing_every_window(sequence, pattern),
                "pattern {}",
                String::from_utf8_lossy(pattern)
            );
        }
    }

    #[test]
    fn strict_count_is_zero_when_the_motif_does_not_occur_and_one_for_a_single_copy() {
        assert_eq!(compute_longest_pure_segment_repeat_count(b"GGGGG", b"CAG"), 0);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"GGCAGGG", b"CAG"), 1);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"", b"CAG"), 0);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"CAGCAG", b""), 0);
    }

    #[test]
    fn strict_count_finds_the_longest_run_starting_at_any_position() {
        assert_eq!(compute_longest_pure_segment_repeat_count(b"TCAGCAGTTCAGCAGCAGCAGT", b"CAG"), 4);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"AGCAGCAG", b"CAG"), 2);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"GAAAAAG", b"A"), 5);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"CAGCAGCATCAGCAGCAGCAGCAGCAG", b"CAG"), 6);
    }

    #[test]
    fn strict_count_handles_self_overlapping_motifs() {
        // ATATA occurs at 0, 2, 4, 9 and 14. The copies at 4, 9 and 14 are consecutive, so the count is 3. Leftmost
        // non-overlapping matching takes the copy at 0, misses the one at 4, and finds only 2 consecutive copies.
        assert_eq!(compute_longest_pure_segment_repeat_count(b"ATATATATAATATAATATA", b"ATATA"), 3);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"ATATATATA", b"ATATA"), 1);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"ATATAATATA", b"ATATA"), 2);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"AAAAAAA", b"AA"), 3);
    }

    #[test]
    fn strict_count_does_not_join_runs_across_an_interruption() {
        // trgt-lps 0.11.0 gives 50 for this allele, joining the two runs across the CCTT
        let sequence = [b"CCCTT".repeat(25), b"CCTT".to_vec(), b"CCCTT".repeat(25)].concat();
        assert_eq!(compute_longest_pure_segment_repeat_count(&sequence, b"CCCTT"), 25);
        let sequence_with_a_longer_second_run = [b"CCCTT".repeat(25), b"CCTT".to_vec(), b"CCCTT".repeat(26)].concat();
        assert_eq!(compute_longest_pure_segment_repeat_count(&sequence_with_a_longer_second_run, b"CCCTT"), 26);
    }

    #[test]
    fn counts_of_several_units_found_in_one_pass_equal_their_strict_counts() {
        let sequence = b"CCCCCCAGAGAG";
        let units = vec![b"C".to_vec(), b"CC".to_vec(), b"CCCC".to_vec(), b"G".to_vec(), b"AG".to_vec(), b"T".to_vec()];
        let unit_searcher = MultiplePatternSearcher::new(&units);
        assert_eq!(compute_longest_pure_segment_repeat_counts(sequence, &unit_searcher), vec![6, 3, 1, 1, 3, 0]);
        assert_eq!(
            compute_longest_pure_segment_repeat_counts(sequence, &unit_searcher),
            units.iter().map(|unit| compute_longest_pure_segment_repeat_count(sequence, unit)).collect::<Vec<u32>>()
        );
    }

    /// Counts consecutive copies from every start position, the slowest and plainest way.
    fn compute_longest_pure_segment_repeat_count_from_every_start_position(sequence: &[u8], motif: &[u8]) -> u32 {
        let mut longest_run_length = 0;
        for start_position in 0..sequence.len() {
            let mut run_length = 0;
            while sequence[start_position + run_length * motif.len()..].starts_with(motif) {
                run_length += 1;
            }
            longest_run_length = longest_run_length.max(run_length as u32);
        }
        longest_run_length
    }

    #[test]
    fn strict_count_matches_counting_from_every_start_position() {
        // Every sequence over A and C up to 12 bases long, with motifs including self-overlapping ones
        let mut scratch = StreamingPhaseScratch::default();
        for sequence_length in 0..=12 {
            for number in 0..(1usize << sequence_length) {
                let sequence: Vec<u8> = (0..sequence_length).map(|index| b"AC"[(number >> index) & 1]).collect();
                for motif in [&b"A"[..], b"AC", b"AA", b"ACA", b"AAC", b"ACAC", b"ACACA", b"AACAA"] {
                    let expected_lps =
                        compute_longest_pure_segment_repeat_count_from_every_start_position(&sequence, motif);
                    assert_eq!(
                        compute_longest_pure_segment_repeat_count(&sequence, motif),
                        expected_lps,
                        "sequence {} motif {}",
                        String::from_utf8_lossy(&sequence),
                        String::from_utf8_lossy(motif)
                    );

                    let searcher = PreparedMotifSearcher::new(motif);
                    assert_eq!(
                        searcher.compute_lps(&sequence, &mut scratch),
                        expected_lps,
                        "PreparedMotifSearcher LPS mismatch: sequence {} motif {}",
                        String::from_utf8_lossy(&sequence),
                        String::from_utf8_lossy(motif)
                    );
                    if let Some(full_count) = searcher.exact_full_repeat_copy_count(&sequence) {
                        assert_eq!(full_count, expected_lps);
                    }
                }
            }
        }
    }
}
