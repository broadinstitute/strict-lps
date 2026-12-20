//! The search for repeat units in an allele (VCF mode, and sequence mode with --motifs), and for the repeat covering
//! the most bases in a sequence (sequence mode without --motifs).
//!
//! A candidate is a maximal periodic segment: a stretch in which every base equals the base `k` positions later, that
//! can't be extended by a base on either side, holding at least MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY whole copies of
//! a primitive unit of length `k` (one that isn't a repetition of a shorter string, as AAAA and ATAT are of A and AT)
//! covering at least MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY bases. Its unit is the first `k` bases of the segment.
//!
//! In VCF mode and in sequence mode with --motifs, every candidate in the whole allele is reported, even when
//! candidates overlap each other or copies of a catalog motif, as long as its unit length is allowed, its unit has only
//! the bases A, C, G and T, and its unit isn't a rotation of a catalog motif. For each catalog motif length `L`, the
//! allowed unit lengths are:
//! - the tolerance window `L ± T(L)`: `±0` for `L <= 4`, `±1` for `5..=9`, `±2` for `10..=17`, and
//!   `±min(20, max(3, (L + 5) / 10))` for `L >= 18`;
//! - the exact integer multiples `2*L, 3*L, ...` when `L >= 2`.
//!
//! In sequence mode without --motifs, every unit length is allowed, and the candidate covering the most bases is
//! reported (ties go to the shorter unit, then to the leftmost start).

use std::cmp::Reverse;

use crate::longest_pure_segment::fill_lengths_of_longest_prefix_that_is_also_a_suffix;

/// The fewest consecutive copies a run needs before its unit is reported.
pub const MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY: usize = 3;

/// The fewest bases a run's whole copies must cover before its unit is reported.
pub const MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY: usize = 9;

/// The largest tolerance window `T(L)` around a catalog motif length `L`, in bases (exact multiples of `L` are allowed
/// separately).
pub const MAXIMUM_DISCOVERED_MOTIF_LENGTH_DIFFERENCE: usize = 20;

/// Returns the allowed motif-length difference (in bases) around a catalog motif of length `catalog_motif_length`:
/// - `<= 4` bp: `0`
/// - `5..=9` bp: `1`
/// - `10..=17` bp: `2`
/// - `>= 18` bp: `min(20, max(3, (L + 5) / 10))`
pub fn max_discovered_motif_length_difference(catalog_motif_length: usize) -> usize {
    match catalog_motif_length {
        0..=4 => 0,
        5..=9 => 1,
        10..=17 => 2,
        length => (length.saturating_add(5) / 10).clamp(3, MAXIMUM_DISCOVERED_MOTIF_LENGTH_DIFFERENCE),
    }
}

/// Populates `out` with the sorted, deduplicated unit lengths allowed for the given catalog motifs (the tolerance
/// window around each catalog motif length, and its exact multiples when it is at least 2) that are
/// `<= max_unit_length`.
fn collect_allowed_unit_lengths(catalog_motifs: &[&[u8]], max_unit_length: usize, out: &mut Vec<usize>) {
    out.clear();
    for catalog_length in catalog_motifs.iter().map(|motif| motif.len()) {
        if catalog_length == 0 {
            continue;
        }
        let tolerance = max_discovered_motif_length_difference(catalog_length);
        let low = catalog_length.saturating_sub(tolerance).max(1);
        let high = catalog_length.saturating_add(tolerance).min(max_unit_length);
        if low <= high {
            out.extend(low..=high);
        }
        if catalog_length >= 2 {
            out.extend((2..=max_unit_length / catalog_length).map(|factor| factor * catalog_length));
        }
    }
    out.sort_unstable();
    out.dedup();
}

/// A run of consecutive exact copies. Its unit is `sequence[start_position..start_position + unit_length]`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DiscoveredRepeatRun {
    pub start_position: usize,
    pub unit_length: usize,
    pub number_of_copies: usize,
}

impl DiscoveredRepeatRun {
    fn unit<'a>(&self, sequence: &'a [u8]) -> &'a [u8] {
        &sequence[self.start_position..self.start_position + self.unit_length]
    }
}

/// Reusable scratch buffers for repeat discovery, so worker threads avoid repeated heap allocations across alleles.
#[derive(Default)]
pub struct RepeatDiscoveryScratch {
    /// The run of each candidate: starting at the candidate's first base, with as many whole copies as fit in it
    candidate_runs: Vec<DiscoveredRepeatRun>,
    /// Previously found periodic runs `(start, end, period)`, sorted by their Fine & Wilf dead-zone start
    /// `start + period - 1`.
    active_dead_zone_runs: Vec<(usize, usize, usize)>,
    newly_found_runs: Vec<(usize, usize, usize)>,
    allowed_unit_lengths: Vec<usize>,
    /// The Knuth-Morris-Pratt table of the unit last checked by [`smallest_repeating_unit_length`]
    lengths_of_longest_prefix_that_is_also_a_suffix: Vec<usize>,
}

/// Returns the shortest period `p` dividing `unit.len()` such that `unit` is a repetition of `unit[..p]`.
/// A non-empty unit is primitive (not a repetition of a shorter string, as AAAA and ATAT are of A and AT) iff this
/// returns `unit.len()`; for a non-primitive unit it returns the primitive root's length.
///
/// The shortest period of any string is its length minus its longest border (a proper prefix that is also a suffix),
/// and the string is a repetition of that period exactly when the period divides its length.
///
/// Args:
///     unit: a non-empty sequence
///     lengths_of_longest_prefix_that_is_also_a_suffix: reusable buffer for the unit's Knuth-Morris-Pratt table
fn smallest_repeating_unit_length(
    unit: &[u8],
    lengths_of_longest_prefix_that_is_also_a_suffix: &mut Vec<usize>,
) -> usize {
    fill_lengths_of_longest_prefix_that_is_also_a_suffix(unit, lengths_of_longest_prefix_that_is_also_a_suffix);
    let shortest_period = unit.len() - lengths_of_longest_prefix_that_is_also_a_suffix[unit.len() - 1];
    if unit.len().is_multiple_of(shortest_period) {
        shortest_period
    } else {
        unit.len()
    }
}

/// Returns whether `unit` equals `other` read starting at some base and wrapping around, as GAAGAG does AAGAGG.
pub fn is_rotation_of(unit: &[u8], other: &[u8]) -> bool {
    unit.len() == other.len()
        && (0..other.len())
            .any(|shift| unit[..other.len() - shift] == other[shift..] && unit[other.len() - shift..] == other[..shift])
}

/// Scans one `unit_length` across `sequence`, appending the runs of qualifying primitive segments to `candidate_runs`
/// and recording periodic runs for Fine & Wilf dead-zone pruning of larger lengths.
#[inline]
fn scan_single_unit_length(
    sequence: &[u8],
    unit_length: usize,
    active_dead_zone_runs: &mut Vec<(usize, usize, usize)>,
    newly_found_runs: &mut Vec<(usize, usize, usize)>,
    candidate_runs: &mut Vec<DiscoveredRepeatRun>,
    lengths_of_longest_prefix_that_is_also_a_suffix: &mut Vec<usize>,
) {
    let sequence_length = sequence.len();
    if !newly_found_runs.is_empty() {
        active_dead_zone_runs.append(newly_found_runs);
        active_dead_zone_runs.sort_unstable_by_key(|&(start, _, period)| start + period - 1);
    }
    if !active_dead_zone_runs.is_empty() {
        // [start + period - 1, end - period - unit_length + 1) is non-empty iff end - start > 2*period + unit_length - 2
        active_dead_zone_runs.retain(|&(start, end, period)| end - start > 2 * period + unit_length - 2);
    }

    let minimum_number_of_copies =
        MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY.max(MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY.div_ceil(unit_length));
    // A segment with this many equal positions has at least minimum_number_of_copies whole copies.
    // Because MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY == 3 and MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY == 9,
    // minimum_number_of_equal_positions is always at least 6 (8 for k=1,2; 6 for k=3; 2k >= 8 for k>=4).
    let minimum_number_of_equal_positions = (minimum_number_of_copies - 1) * unit_length;
    let end_of_compared_positions = sequence_length - unit_length;
    let left = &sequence[..end_of_compared_positions];
    let right = &sequence[unit_length..];
    let mut first_position_not_yet_searched = 0usize;

    let mut active_run_index = 0usize;
    'scan: while first_position_not_yet_searched + minimum_number_of_equal_positions <= end_of_compared_positions {
        let probe_position = first_position_not_yet_searched + minimum_number_of_equal_positions - 1;
        while active_run_index < active_dead_zone_runs.len() {
            let (run_start, run_end, period) = active_dead_zone_runs[active_run_index];
            let dead_zone_start = run_start + period - 1;
            if dead_zone_start > probe_position {
                break;
            }
            let dead_zone_end = run_end - period - unit_length + 1;
            if probe_position < dead_zone_end {
                first_position_not_yet_searched = dead_zone_end;
                continue 'scan;
            }
            active_run_index += 1;
        }
        // Unrolling 3 probe checks rejects >98% of random windows without entering the extension loops
        if left[probe_position] != right[probe_position] {
            first_position_not_yet_searched = probe_position + 1;
            continue;
        }
        if left[probe_position - 1] != right[probe_position - 1] {
            first_position_not_yet_searched = probe_position;
            continue;
        }
        if left[probe_position - 2] != right[probe_position - 2] {
            first_position_not_yet_searched = probe_position - 1;
            continue;
        }
        let mut run_start = probe_position - 2;
        while run_start > first_position_not_yet_searched && left[run_start - 1] == right[run_start - 1] {
            run_start -= 1;
        }
        let mut run_end = probe_position + 1;
        while run_end < end_of_compared_positions && left[run_end] == right[run_end] {
            run_end += 1;
        }
        if run_end - run_start >= minimum_number_of_equal_positions {
            let segment_end = run_end + unit_length;
            let period = smallest_repeating_unit_length(
                &sequence[run_start..run_start + unit_length],
                lengths_of_longest_prefix_that_is_also_a_suffix,
            );
            if period == unit_length {
                candidate_runs.push(DiscoveredRepeatRun {
                    start_position: run_start,
                    unit_length,
                    number_of_copies: (segment_end - run_start) / unit_length,
                });
            }
            // A non-primitive unit records its underlying primitive period `p < unit_length` as a dead zone, so
            // larger allowed lengths skip long homopolymers or short-period runs even when `p` was not searched.
            newly_found_runs.push((run_start, segment_end, period));
        }
        first_position_not_yet_searched = run_end + 1;
    }
}

/// Adds to `candidate_runs` the run of every periodic segment in `sequence` whose unit is primitive, has one of the
/// `unit_lengths`, and whose whole copies meet the discovery thresholds. `unit_lengths` must be positive, in strictly
/// increasing order, and at most `sequence.len() / MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY`.
///
/// Previously discovered periodic runs `[a, b)` of shorter period `p < k` also prune the search via Fine & Wilf's
/// periodicity lemma: any primitive segment of period `k > p` with at least 3 copies overlaps `[a, b)` by fewer than
/// `p + k` bases, so it can contain no equal-at-distance-`k` position in `[a + p - 1, b - p - k + 1)`. Skipping these
/// dead zones eliminates the `O(L^2 / p)` blowup on long periodic stretches (such as homopolymers or novel expansions).
fn find_candidate_runs(
    sequence: &[u8],
    unit_lengths: impl IntoIterator<Item = usize>,
    active_dead_zone_runs: &mut Vec<(usize, usize, usize)>,
    newly_found_runs: &mut Vec<(usize, usize, usize)>,
    candidate_runs: &mut Vec<DiscoveredRepeatRun>,
    lengths_of_longest_prefix_that_is_also_a_suffix: &mut Vec<usize>,
) {
    if sequence.len() < MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY {
        return;
    }
    active_dead_zone_runs.clear();
    newly_found_runs.clear();
    for unit_length in unit_lengths {
        scan_single_unit_length(
            sequence,
            unit_length,
            active_dead_zone_runs,
            newly_found_runs,
            candidate_runs,
            lengths_of_longest_prefix_that_is_also_a_suffix,
        );
    }
}

/// Returns the candidate covering the most bases in `sequence`, considering every unit length: ties go to the shorter
/// unit and then to the leftmost start. Its number of copies is the strict LPS of its unit, since a longer run of the
/// same unit would be a candidate covering more bases.
///
/// Args:
///     sequence: the uppercase sequence
///
/// Returns:
///     the run, or None if no candidate meets the discovery thresholds
pub fn find_repeat_run_covering_the_most_bases(sequence: &[u8]) -> Option<DiscoveredRepeatRun> {
    let mut scratch = RepeatDiscoveryScratch::default();
    find_candidate_runs(
        sequence,
        1..=sequence.len() / MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY,
        &mut scratch.active_dead_zone_runs,
        &mut scratch.newly_found_runs,
        &mut scratch.candidate_runs,
        &mut scratch.lengths_of_longest_prefix_that_is_also_a_suffix,
    );
    scratch
        .candidate_runs
        .into_iter()
        .min_by_key(|run| (Reverse(run.number_of_copies * run.unit_length), run.unit_length, run.start_position))
}

/// Calls `on_discovered_unit` with the unit of every candidate in `allele` whose unit length is allowed for
/// `catalog_motifs`, whose unit has only the bases A, C, G and T, and whose unit isn't a rotation of a catalog motif (see
/// the module docs), in order of unit length and then of start position. The same unit, or rotations of it, can be
/// reported more than once.
///
/// Args:
///     allele: the uppercase allele sequence
///     catalog_motifs: the uppercase catalog motifs
///     scratch: reusable buffers
///     on_discovered_unit: called with each candidate's unit, a slice of `allele`
pub fn discover_repeat_units_in_allele<'a>(
    allele: &'a [u8],
    catalog_motifs: &[&[u8]],
    scratch: &mut RepeatDiscoveryScratch,
    mut on_discovered_unit: impl FnMut(&'a [u8]),
) {
    collect_allowed_unit_lengths(
        catalog_motifs,
        allele.len() / MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY,
        &mut scratch.allowed_unit_lengths,
    );
    if scratch.allowed_unit_lengths.is_empty() {
        return;
    }
    scratch.candidate_runs.clear();
    find_candidate_runs(
        allele,
        scratch.allowed_unit_lengths.iter().copied(),
        &mut scratch.active_dead_zone_runs,
        &mut scratch.newly_found_runs,
        &mut scratch.candidate_runs,
        &mut scratch.lengths_of_longest_prefix_that_is_also_a_suffix,
    );
    for run in &scratch.candidate_runs {
        let unit = run.unit(allele);
        // A unit with an unknown base, such as N in NNNNNNNNNN or CAN in CANCANCAN, isn't a real repeat
        if unit.iter().all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
            && !catalog_motifs.iter().any(|&catalog_motif| is_rotation_of(unit, catalog_motif))
        {
            on_discovered_unit(unit);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn discover_units(sequence: &[u8], catalog_motifs: &[&[u8]]) -> Vec<String> {
        let mut units = Vec::new();
        discover_repeat_units_in_allele(sequence, catalog_motifs, &mut RepeatDiscoveryScratch::default(), |unit| {
            units.push(String::from_utf8_lossy(unit).into_owned())
        });
        units
    }

    fn is_primitive_unit_by_trying_every_shorter_unit(unit: &[u8]) -> bool {
        !unit.is_empty()
            && (1..unit.len())
                .filter(|&shorter_length| unit.len().is_multiple_of(shorter_length))
                .all(|shorter_length| unit[..shorter_length].repeat(unit.len() / shorter_length) != unit)
    }

    /// Follows the definition of a candidate literally: for every unit length for which `is_allowed_unit_length` is
    /// true, finds each maximal stretch whose bases all equal the base one unit length later by comparing every
    /// position, and keeps it if its unit is primitive and its whole copies meet the thresholds. Returns the candidates
    /// as runs, in order of unit length and then of start position.
    fn find_candidates_by_comparing_every_position(
        sequence: &[u8],
        is_allowed_unit_length: impl Fn(usize) -> bool,
    ) -> Vec<DiscoveredRepeatRun> {
        let mut runs = Vec::new();
        for unit_length in (1..=sequence.len() / 3).filter(|&length| is_allowed_unit_length(length)) {
            let equals_base_one_unit_later = |position: usize| {
                position + unit_length < sequence.len() && sequence[position] == sequence[position + unit_length]
            };
            let mut position = 0;
            while position < sequence.len() {
                if !equals_base_one_unit_later(position) {
                    position += 1;
                    continue;
                }
                let start_position = position;
                while equals_base_one_unit_later(position) {
                    position += 1;
                }
                let number_of_copies = (position + unit_length - start_position) / unit_length;
                let unit = &sequence[start_position..start_position + unit_length];
                if number_of_copies >= 3
                    && number_of_copies * unit_length >= 9
                    && is_primitive_unit_by_trying_every_shorter_unit(unit)
                {
                    runs.push(DiscoveredRepeatRun { start_position, unit_length, number_of_copies });
                }
            }
        }
        runs
    }

    /// A small deterministic pseudo-random number generator (xorshift), so the tests need no extra dependency.
    struct DeterministicRandomNumbers {
        state: u64,
    }

    impl DeterministicRandomNumbers {
        fn next_below(&mut self, upper_bound: usize) -> usize {
            self.state ^= self.state << 13;
            self.state ^= self.state >> 7;
            self.state ^= self.state << 17;
            (self.state % upper_bound as u64) as usize
        }
    }

    /// Builds a random sequence of at least `minimum_length` bases (plus a random 0..90) from short random units, each
    /// repeated a few times so that it has plenty of repeats.
    fn random_sequence_of_repeats(
        random_numbers: &mut DeterministicRandomNumbers,
        alphabet: &[u8],
        minimum_length: usize,
        maximum_unit_length: usize,
        maximum_number_of_copies: usize,
    ) -> Vec<u8> {
        let mut sequence = Vec::new();
        let target_length = minimum_length + random_numbers.next_below(90);
        while sequence.len() < target_length {
            let unit_length = 1 + random_numbers.next_below(maximum_unit_length);
            let unit: Vec<u8> = (0..unit_length).map(|_| alphabet[random_numbers.next_below(alphabet.len())]).collect();
            let number_of_copies = 1 + random_numbers.next_below(maximum_number_of_copies);
            for _ in 0..number_of_copies {
                sequence.extend_from_slice(&unit);
            }
        }
        sequence
    }

    #[test]
    fn primitive_units() {
        let mut lengths_of_longest_prefix_that_is_also_a_suffix = Vec::new();
        for unit in [&b"A"[..], b"AT", b"CAG", b"AAT", b"ATATA", b"GATGGT", b"CCCTT"] {
            assert_eq!(
                smallest_repeating_unit_length(unit, &mut lengths_of_longest_prefix_that_is_also_a_suffix),
                unit.len(),
                "{}",
                String::from_utf8_lossy(unit)
            );
        }
        for unit in [&b"AA"[..], b"AAAA", b"ATAT", b"CAGCAG", b"GATGGTGATGGT"] {
            assert!(
                smallest_repeating_unit_length(unit, &mut lengths_of_longest_prefix_that_is_also_a_suffix) < unit.len(),
                "{}",
                String::from_utf8_lossy(unit)
            );
        }
    }

    #[test]
    fn smallest_repeating_unit_length_matches_brute_force() {
        let mut lengths_of_longest_prefix_that_is_also_a_suffix = Vec::new();
        for length in 1..=8 {
            for number in 0..(1usize << (2 * length)) {
                let unit: Vec<u8> = (0..length).map(|index| b"ACGT"[(number >> (2 * index)) & 3]).collect();
                let brute_force_period = (1..=length)
                    .find(|&period| length % period == 0 && unit[..period].repeat(length / period) == unit)
                    .unwrap();
                assert_eq!(
                    smallest_repeating_unit_length(&unit, &mut lengths_of_longest_prefix_that_is_also_a_suffix),
                    brute_force_period,
                    "unit {}",
                    String::from_utf8_lossy(&unit)
                );
            }
        }
    }

    #[test]
    fn rotations() {
        assert!(is_rotation_of(b"GAAGAG", b"AAGAGG"));
        assert!(is_rotation_of(b"AAGAGG", b"AAGAGG"));
        assert!(!is_rotation_of(b"AAGAGG", b"AAGGAG"));
        assert!(!is_rotation_of(b"AAG", b"AAGAAG"));
    }

    #[test]
    fn max_discovered_motif_length_difference_matches_rule_table() {
        for (motif_length, expected_difference) in [
            (0, 0),
            (1, 0),
            (2, 0),
            (3, 0),
            (4, 0),
            (5, 1),
            (6, 1),
            (9, 1),
            (10, 2),
            (14, 2),
            (17, 2),
            (18, 3),
            (24, 3),
            (25, 3),
            (34, 3),
            (35, 4),
            (60, 6),
            (100, 10),
            (194, 19),
            (195, 20),
            (200, 20),
            (500, 20),
            (usize::MAX, 20),
        ] {
            assert_eq!(
                max_discovered_motif_length_difference(motif_length),
                expected_difference,
                "motif_length = {}",
                motif_length
            );
        }
    }

    #[test]
    fn eight_copies_of_a_single_base_are_not_discovered_and_nine_are() {
        assert_eq!(discover_units(b"AGTCCCCCCCCTGA", &[b"G"]), Vec::<String>::new());
        assert_eq!(discover_units(b"AGTCCCCCCCCCTGA", &[b"G"]), vec!["C"]);
    }

    #[test]
    fn four_copies_of_a_two_base_unit_are_not_discovered_and_five_are() {
        assert_eq!(discover_units(b"GGCATATATATCGG", &[b"GC"]), Vec::<String>::new());
        assert_eq!(discover_units(b"GGCATATATATATCGG", &[b"GC"]), vec!["AT"]);
    }

    #[test]
    fn three_copies_of_a_three_base_unit_covering_nine_bases_are_discovered() {
        assert_eq!(discover_units(b"CCGTAGTAGTACC", &[b"CAG"]), vec!["GTA"]);
        assert_eq!(discover_units(b"CCGTAGTACC", &[b"CAG"]), Vec::<String>::new());
    }

    #[test]
    fn units_are_reported_as_their_exact_string_and_every_run_is_reported() {
        // Both runs have unit length 2 and 5 copies; TA starts at the T after the G. AT x5 also appears twice.
        assert_eq!(discover_units(b"ATATATATATGTATATATATA", &[b"GC"]), vec!["AT", "TA"]);
        assert_eq!(discover_units(b"ATATATATATGATATATATAT", &[b"GC"]), vec!["AT", "AT"]);
    }

    #[test]
    fn overlapping_runs_of_different_unit_lengths_are_all_reported() {
        // A x12 and AAG x4 (starting at the last two A's) overlap; at an AT locus (lengths 2, 4, 6, ...) neither is
        // allowed, while at a locus with 1bp and 3bp catalog motifs both are, in order of unit length
        let sequence = [b"A".repeat(12), b"GAAGAAGAAG".to_vec()].concat();
        assert_eq!(discover_units(&sequence, &[b"AT"]), Vec::<String>::new());
        assert_eq!(discover_units(&sequence, &[b"C", b"CCG"]), vec!["A", "AAG"]);
    }

    #[test]
    fn rotations_of_catalog_motifs_are_not_reported() {
        // At an AAG locus, the AAG run (reported as AAG) and its rotations are skipped; the AAGAGG run, which starts at
        // the G before the first AAGAGG, is reported as GAAGAG
        let sequence = [b"AAG".repeat(6), b"AAGAGG".repeat(10), b"AAG".repeat(3)].concat();
        assert_eq!(discover_units(&sequence, &[b"AAG"]), vec!["GAAGAG"]);
        assert_eq!(discover_units(&sequence, &[b"AAG", b"AAGAGG"]), Vec::<String>::new());
    }

    #[test]
    fn units_with_bases_other_than_a_c_g_and_t_are_not_discovered() {
        assert_eq!(discover_units(b"AAAAAANNNNNNNNNNNNAAAAAA", &[b"C"]), Vec::<String>::new());
        assert_eq!(discover_units(b"TCAGCAGCANCANCANCAN", &[b"CAG"]), Vec::<String>::new());
        // A run of A, C, G and T next to Ns is still discovered
        assert_eq!(discover_units(b"NNNNCCGCCGCCGNNNN", &[b"CAG"]), vec!["CCG"]);
    }

    #[test]
    fn tolerance_windows_and_multiples_are_enforced_during_discovery() {
        // L=1: allows only length 1 (no multiples)
        assert_eq!(discover_units(b"CCCCCCCCCC", &[b"A"]), vec!["C"]);
        assert_eq!(discover_units(b"GTGTGTGTGT", &[b"A"]), Vec::<String>::new());
        assert_eq!(discover_units(b"CCGCCGCCG", &[b"A"]), Vec::<String>::new());

        // L=2: allows 2 and 4, 6, ...; rejects 1, 3, 5
        assert_eq!(discover_units(b"GTGTGTGTGT", &[b"AC"]), vec!["GT"]);
        assert_eq!(discover_units(b"ACGTACGTACGT", &[b"AC"]), vec!["ACGT"]);
        assert_eq!(discover_units(b"CCCCCCCCCC", &[b"AC"]), Vec::<String>::new());
        assert_eq!(discover_units(b"CCGCCGCCG", &[b"AC"]), Vec::<String>::new());

        // L=3: allows 3 and 6, 9, ...; rejects 1, 2, 4, 5, 7
        assert_eq!(discover_units(b"CCGCCGCCG", &[b"CAG"]), vec!["CCG"]);
        assert_eq!(discover_units(b"CAACCGCAACCGCAACCG", &[b"CAG"]), vec!["CAACCG"]);
        assert_eq!(discover_units(b"CAACAACCGCAACAACCGCAACAACCG", &[b"CAG"]), vec!["CAACAACCG"]);
        assert_eq!(discover_units(b"CCCCCCCCCC", &[b"CAG"]), Vec::<String>::new());
        assert_eq!(discover_units(b"GTGTGTGTGT", &[b"CAG"]), Vec::<String>::new());
        assert_eq!(discover_units(b"ACGTACGTACGT", &[b"CAG"]), Vec::<String>::new());
        assert_eq!(discover_units(b"ACGTGACGTGACGTG", &[b"CAG"]), Vec::<String>::new());

        // L=5: allows 4, 5, 6 and 10, 15, ...; rejects 3 and 7
        assert_eq!(discover_units(b"ACGTACGTACGT", &[b"CCCTT"]), vec!["ACGT"]);
        assert_eq!(discover_units(b"CCCTGGCCCTGGCCCTGG", &[b"CCCTT"]), vec!["CCCTGG"]);
        assert_eq!(discover_units(b"ACGTACGTAGACGTACGTAGACGTACGTAG", &[b"CCCTT"]), vec!["ACGTACGTAG"]);
        assert_eq!(discover_units(b"CCGCCGCCG", &[b"CCCTT"]), Vec::<String>::new());
        assert_eq!(discover_units(b"ACGTGTCACGTGTCACGTGTC", &[b"CCCTT"]), Vec::<String>::new());

        // L=10: allows 8..=12 and 20, ...; rejects 7 and 13
        let motif10: &[u8] = b"TTTTTTTTTA";
        let unit7 = b"ACGTGTC";
        let unit8 = b"ACGTGTCA";
        let unit12 = b"ACGTGTCAGCTA";
        let unit13 = b"ACGTGTCAGCTAG";
        assert_eq!(discover_units(&unit7.repeat(3), &[motif10]), Vec::<String>::new());
        assert_eq!(discover_units(&unit8.repeat(3), &[motif10]), vec!["ACGTGTCA"]);
        assert_eq!(discover_units(&unit12.repeat(3), &[motif10]), vec!["ACGTGTCAGCTA"]);
        assert_eq!(discover_units(&unit13.repeat(3), &[motif10]), Vec::<String>::new());

        // L=18: tolerance is 3 -> allows 15..=21 and 36, ...; rejects 14 and 22
        let motif18: &[u8] = b"TTTTTTTTTTTTTTTTTA";
        let unit14 = b"ACGTACGTACGTAA";
        let unit15 = b"ACGTACGTACGTAAG";
        let unit21 = b"ACGTACGTACGTAAGTCAGTG";
        let unit22 = b"ACGTACGTACGTAAGTCAGTGC";
        assert_eq!(discover_units(&unit14.repeat(3), &[motif18]), Vec::<String>::new());
        assert_eq!(discover_units(&unit15.repeat(3), &[motif18]), vec![String::from_utf8_lossy(unit15).into_owned()]);
        assert_eq!(discover_units(&unit21.repeat(3), &[motif18]), vec![String::from_utf8_lossy(unit21).into_owned()]);
        assert_eq!(discover_units(&unit22.repeat(3), &[motif18]), Vec::<String>::new());
    }

    #[test]
    fn multi_motif_vc_uses_union_of_allowed_lengths_without_homopolymer_unlocking_all_lengths() {
        // MOTIFS lengths [1, 10]: allows 1, 8..=12 and 20, ...; rejects 3bp and 5bp
        let motifs: &[&[u8]] = &[b"A", b"TTTTTTTTTA"];
        assert_eq!(discover_units(b"CCCCCCCCCC", motifs), vec!["C"]);
        assert_eq!(discover_units(&b"ACGTGTCA".repeat(3), motifs), vec!["ACGTGTCA"]);
        assert_eq!(discover_units(b"CCGCCGCCG", motifs), Vec::<String>::new());
        assert_eq!(discover_units(b"CCCTTCCCTTCCCTT", motifs), Vec::<String>::new());
    }

    #[test]
    fn long_homopolymer_at_a_trinucleotide_locus_yields_nothing() {
        assert_eq!(discover_units(&b"C".repeat(10_000), &[b"CAG"]), Vec::<String>::new());
    }

    #[test]
    fn discovery_matches_a_search_that_compares_every_position_on_random_sequences() {
        let mut random_numbers = DeterministicRandomNumbers { state: 0xD1B5_4A32_D192_ED03 };
        let catalog_motif_sets: &[&[&[u8]]] = &[
            &[b"T"],
            &[b"TG"],
            &[b"TTG"],
            &[b"TTTG"],
            &[b"TTTTG"],
            &[b"TTTTTTTTTG"],
            &[b"T", b"TTTTG"],
            &[b"TTG", b"TTTTTTTG"],
        ];
        for test_index in 0..3000 {
            // Cycle through every pairing of catalog motif set and alphabet; the alphabets lack T, so no candidate is a
            // rotation of a catalog motif
            let alphabet: &[u8] = [&b"AC"[..], b"ACG"][(test_index / catalog_motif_sets.len()) % 2];
            let catalog_motifs = catalog_motif_sets[test_index % catalog_motif_sets.len()];
            let sequence = random_sequence_of_repeats(&mut random_numbers, alphabet, 12, 9, 5);
            let mut allowed_unit_lengths = Vec::new();
            collect_allowed_unit_lengths(catalog_motifs, sequence.len(), &mut allowed_unit_lengths);
            let expected_units: Vec<String> =
                find_candidates_by_comparing_every_position(&sequence, |length| allowed_unit_lengths.contains(&length))
                    .iter()
                    .map(|run| {
                        String::from_utf8_lossy(&sequence[run.start_position..run.start_position + run.unit_length])
                            .into_owned()
                    })
                    .collect();
            assert_eq!(
                discover_units(&sequence, catalog_motifs),
                expected_units,
                "catalog motifs {:?}, sequence {}",
                catalog_motifs,
                String::from_utf8_lossy(&sequence)
            );
        }
    }

    #[test]
    fn ties_in_covered_bases_go_to_the_shorter_unit_then_to_the_leftmost_start() {
        // A x12 and AAG x4 (starting at the last two A's) both cover 12 bases; A wins
        let sequence = [b"A".repeat(12), b"GAAGAAGAAG".to_vec()].concat();
        assert_eq!(
            find_repeat_run_covering_the_most_bases(&sequence),
            Some(DiscoveredRepeatRun { start_position: 0, unit_length: 1, number_of_copies: 12 })
        );
        // AC x5 at 0 and CG x5 at 9 both cover 10 bases with 2bp units; the leftmost wins
        assert_eq!(
            find_repeat_run_covering_the_most_bases(b"ACACACACACGCGCGCGCG"),
            Some(DiscoveredRepeatRun { start_position: 0, unit_length: 2, number_of_copies: 5 })
        );
        assert_eq!(find_repeat_run_covering_the_most_bases(b"ACGTTGCA"), None);
    }

    #[test]
    fn the_run_covering_the_most_bases_matches_a_search_that_compares_every_position_on_random_sequences() {
        let mut random_numbers = DeterministicRandomNumbers { state: 0x9E37_79B9_7F4A_7C15 };
        for test_index in 0..3000 {
            let alphabet: &[u8] = [&b"AC"[..], b"ACG", b"ACGT"][test_index % 3];
            let sequence = random_sequence_of_repeats(&mut random_numbers, alphabet, 10, 6, 6);
            let expected_run =
                find_candidates_by_comparing_every_position(&sequence, |_| true).into_iter().min_by_key(|run| {
                    (Reverse(run.number_of_copies * run.unit_length), run.unit_length, run.start_position)
                });
            assert_eq!(
                find_repeat_run_covering_the_most_bases(&sequence),
                expected_run,
                "sequence {}",
                String::from_utf8_lossy(&sequence)
            );
        }
    }
}
