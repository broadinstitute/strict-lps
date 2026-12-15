//! The greedy search for repeat units in the bases of an allele that no catalog motif copy covers.
//!
//! A candidate is a run of at least MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY exact consecutive copies of a primitive
//! unit, covering at least MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY bases, lying entirely inside one stretch of unmarked
//! bases. The search repeatedly takes the candidate that covers the most bases (ties go to the shorter unit, then to
//! the leftmost start), marks only that run's bases, and continues until no candidate is left.
//!
//! When catalog motif lengths are provided (VCF mode), discovery runs in two stages:
//! 1. Tolerance window around each catalog motif length `L`: `±0` for `L <= 4`, `±1` for `5..=9`, `±2` for `10..=17`,
//!    and `±min(20, max(3, (L + 5) / 10))` for `L >= 18`.
//! 2. Exact integer multiples `2*L, 3*L, ...` of each catalog motif length `L >= 2` (excluding lengths already
//!    searched in stage 1), run on the unmarked bases remaining after stage 1.

use std::cmp::Reverse;

#[cfg(test)]
use crate::longest_pure_segment::find_unmarked_stretches;

/// The fewest consecutive copies a run needs before its unit is reported.
pub const MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY: usize = 3;

/// The fewest bases a run's whole copies must cover before its unit is reported.
pub const MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY: usize = 9;

/// The maximum allowed length difference (in bases) between a catalog motif and a discovered motif in stage 1.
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

/// Returns the minimum unmarked-stretch length needed before any repeat unit can possibly be discovered for the given
/// catalog motif lengths. Returns `usize::MAX` if no positive catalog motif length is present.
pub fn minimum_stretch_length_for_catalog_motif_lengths(catalog_motif_lengths: &[usize]) -> usize {
    let Some(min_allowed_unit_length) = catalog_motif_lengths
        .iter()
        .copied()
        .filter(|&length| length > 0)
        .map(|length| length.saturating_sub(max_discovered_motif_length_difference(length)).max(1))
        .min()
    else {
        return usize::MAX;
    };
    MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY
        .max(min_allowed_unit_length.saturating_mul(MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY))
}

/// Populates `out` with the sorted, deduplicated stage-1 allowed unit lengths (tolerance windows around each catalog
/// motif length) that are `<= max_unit_length`.
fn collect_tolerance_window_unit_lengths(
    catalog_motif_lengths: &[usize],
    max_unit_length: usize,
    out: &mut Vec<usize>,
) {
    out.clear();
    for &catalog_length in catalog_motif_lengths {
        if catalog_length == 0 {
            continue;
        }
        let tolerance = max_discovered_motif_length_difference(catalog_length);
        let low = catalog_length.saturating_sub(tolerance).max(1);
        let high = catalog_length.saturating_add(tolerance).min(max_unit_length);
        if low <= high {
            out.extend(low..=high);
        }
    }
    out.sort_unstable();
    out.dedup();
}

/// Populates `out` with the sorted, deduplicated stage-2 allowed unit lengths: exact integer multiples `2*L, 3*L, ...`
/// of each catalog motif length `L >= 2` up to `max_unit_length`, excluding lengths already present in the sorted
/// `stage1_unit_lengths` slice.
fn collect_multiple_unit_lengths(
    catalog_motif_lengths: &[usize],
    stage1_unit_lengths: &[usize],
    max_unit_length: usize,
    out: &mut Vec<usize>,
) {
    out.clear();
    for &catalog_length in catalog_motif_lengths {
        if catalog_length < 2 {
            continue;
        }
        for factor in 2..=max_unit_length / catalog_length {
            let multiple = factor * catalog_length;
            if stage1_unit_lengths.binary_search(&multiple).is_err() {
                out.push(multiple);
            }
        }
    }
    out.sort_unstable();
    out.dedup();
}

/// Given an enclosing stretch `[stretch_start, stretch_end)` and pairwise-disjoint marked intervals lying inside it,
/// appends every remaining unmarked sub-stretch of length `>= MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY` to `out`.
fn collect_remaining_stretches_after_marking(
    stretch_start: usize,
    stretch_end: usize,
    marked_intervals: &mut [(usize, usize)],
    out: &mut Vec<(usize, usize)>,
) {
    marked_intervals.sort_unstable_by_key(|&(start, _)| start);
    let mut cursor = stretch_start;
    for &(marked_start, marked_end) in marked_intervals.iter() {
        if marked_start > cursor && marked_start - cursor >= MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY {
            out.push((cursor, marked_start));
        }
        cursor = cursor.max(marked_end);
    }
    if stretch_end > cursor && stretch_end - cursor >= MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY {
        out.push((cursor, stretch_end));
    }
}

/// A run of consecutive exact copies chosen by the greedy search. Its unit is
/// `sequence[start_position..start_position + unit_length]`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DiscoveredRepeatRun {
    pub start_position: usize,
    pub unit_length: usize,
    pub number_of_copies: usize,
}

/// A maximal stretch of bases, inside one unmarked stretch, in which every base equals the base `unit_length`
/// positions later (as long as that base is inside the stretch too). Its best candidate starts at its first base and
/// takes as many whole copies as fit.
#[derive(Clone, Copy, Debug)]
struct PeriodicSegment {
    start_position: usize,
    end_position: usize,
    unit_length: usize,
}

impl PeriodicSegment {
    fn number_of_whole_copies(&self) -> usize {
        (self.end_position - self.start_position) / self.unit_length
    }

    fn number_of_bases_in_whole_copies(&self) -> usize {
        self.number_of_whole_copies() * self.unit_length
    }

    fn meets_discovery_thresholds(&self) -> bool {
        self.number_of_whole_copies() >= MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY
            && self.number_of_bases_in_whole_copies() >= MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY
    }
}

/// Reusable scratch buffers for repeat discovery, so worker threads avoid repeated heap allocations across alleles.
#[derive(Default)]
pub struct RepeatDiscoveryScratch {
    candidate_segments: Vec<PeriodicSegment>,
    split_right_segments: Vec<PeriodicSegment>,
    /// Previously found periodic runs `(start, end, period)` relative to the current stretch, sorted by their
    /// Fine & Wilf dead-zone start `start + period - 1`.
    active_dead_zone_runs: Vec<(usize, usize, usize)>,
    newly_found_runs: Vec<(usize, usize, usize)>,
    stage1_unit_lengths: Vec<usize>,
    stage2_unit_lengths: Vec<usize>,
    stage1_marked_intervals: Vec<(usize, usize)>,
    stage2_remaining_stretches: Vec<(usize, usize)>,
}

/// Returns the shortest period `p` dividing `unit.len()` such that `unit` is a repetition of `unit[..p]`.
/// A non-empty unit is primitive (not a repetition of a shorter string, as AAAA and ATAT are of A and AT) iff this
/// returns `unit.len()`; for a non-primitive unit it returns the primitive root's length.
///
/// Only periods `p / q` for prime factors `q` of the current period are tried, so no heap allocation is needed.
fn smallest_repeating_unit_length(unit: &[u8]) -> usize {
    let mut period_length = unit.len();
    let mut remaining = period_length;
    let mut divisor = 2usize;
    while divisor * divisor <= remaining {
        if remaining % divisor == 0 {
            while remaining % divisor == 0 {
                remaining /= divisor;
                let candidate = period_length / divisor;
                if unit[..period_length - candidate] == unit[candidate..period_length] {
                    period_length = candidate;
                } else {
                    while remaining % divisor == 0 {
                        remaining /= divisor;
                    }
                    break;
                }
            }
        }
        divisor += if divisor == 2 { 1 } else { 2 };
    }
    if remaining > 1 {
        let candidate = period_length / remaining;
        if unit[..period_length - candidate] == unit[candidate..period_length] {
            period_length = candidate;
        }
    }
    period_length
}

/// Scans one `unit_length` across `stretch` (`&sequence[stretch_start..stretch_end]`), appending qualifying primitive
/// segments to `candidate_segments` and recording periodic runs for Fine & Wilf dead-zone pruning of larger lengths.
#[allow(clippy::too_many_arguments)]
#[inline]
fn scan_single_unit_length_in_stretch(
    stretch: &[u8],
    stretch_start: usize,
    unit_length: usize,
    active_dead_zone_runs: &mut Vec<(usize, usize, usize)>,
    newly_found_runs: &mut Vec<(usize, usize, usize)>,
    candidate_segments: &mut Vec<PeriodicSegment>,
) {
    let stretch_length = stretch.len();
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
    let end_of_compared_positions = stretch_length - unit_length;
    let left = &stretch[..end_of_compared_positions];
    let right = &stretch[unit_length..];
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
            let period = smallest_repeating_unit_length(&stretch[run_start..run_start + unit_length]);
            if period == unit_length {
                candidate_segments.push(PeriodicSegment {
                    start_position: stretch_start + run_start,
                    end_position: stretch_start + segment_end,
                    unit_length,
                });
            }
            // A non-primitive unit records its underlying primitive period `p < unit_length` as a dead zone, so
            // larger allowed lengths skip long homopolymers or short-period runs even when `p` was not searched.
            newly_found_runs.push((run_start, segment_end, period));
        }
        first_position_not_yet_searched = run_end + 1;
    }
}

/// Adds to `candidate_segments` every periodic segment inside `sequence[stretch_start..stretch_end]` whose unit is
/// primitive, has an allowed length, and whose whole copies meet the discovery thresholds.
///
/// When `allowed_unit_lengths` is `None`, searches every unit length `k` from 1 to a third of the stretch length.
/// When `Some(lengths)`, `lengths` must be sorted in strictly increasing order of positive unit lengths; only lengths
/// `<= stretch_length / MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY` are searched.
///
/// Previously discovered periodic runs `[a, b)` of shorter period `p < k` also prune the search via Fine & Wilf's
/// periodicity lemma: any primitive segment of period `k > p` with at least 3 copies overlaps `[a, b)` by fewer than
/// `p + k` bases, so it can contain no equal-at-distance-`k` position in `[a + p - 1, b - p - k + 1)`. Skipping these
/// dead zones eliminates the `O(L^2 / p)` blowup on long periodic stretches (such as homopolymers or novel expansions).
fn find_candidate_segments_in_unmarked_stretch_with_scratch(
    sequence: &[u8],
    stretch_start: usize,
    stretch_end: usize,
    allowed_unit_lengths: Option<&[usize]>,
    active_dead_zone_runs: &mut Vec<(usize, usize, usize)>,
    newly_found_runs: &mut Vec<(usize, usize, usize)>,
    candidate_segments: &mut Vec<PeriodicSegment>,
) {
    let stretch = &sequence[stretch_start..stretch_end];
    let stretch_length = stretch.len();
    if stretch_length < MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY {
        return;
    }
    let max_unit_length = stretch_length / MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY;
    active_dead_zone_runs.clear();
    newly_found_runs.clear();

    match allowed_unit_lengths {
        None => {
            for unit_length in 1..=max_unit_length {
                scan_single_unit_length_in_stretch(
                    stretch,
                    stretch_start,
                    unit_length,
                    active_dead_zone_runs,
                    newly_found_runs,
                    candidate_segments,
                );
            }
        }
        Some(lengths) => {
            for &unit_length in lengths {
                if unit_length == 0 {
                    continue;
                }
                if unit_length > max_unit_length {
                    break;
                }
                scan_single_unit_length_in_stretch(
                    stretch,
                    stretch_start,
                    unit_length,
                    active_dead_zone_runs,
                    newly_found_runs,
                    candidate_segments,
                );
            }
        }
    }
}

/// Removes a newly marked run's bases from `candidate_segments` in place. A segment that overlaps the run keeps the
/// parts on either side of it that still meet the thresholds; the others stay as they are.
///
/// This gives exactly the candidates that a fresh search of the two stretches the run splits off would find: the
/// part of a periodic segment that lies inside a smaller stretch is a maximal periodic segment of that stretch,
/// marking never creates new segments, and the parts keep a primitive unit since their units are rotations of the
/// segment's unit. The cap on the unit length (a third of the new stretch's length) needs no separate check, because
/// a run of at least 3 copies that fits in a stretch has a unit no longer than a third of it.
fn remove_marked_run_from_candidate_segments_in_place(
    candidate_segments: &mut Vec<PeriodicSegment>,
    split_right_segments: &mut Vec<PeriodicSegment>,
    run_start: usize,
    run_end: usize,
) {
    split_right_segments.clear();
    let mut write_index = 0usize;
    for read_index in 0..candidate_segments.len() {
        let segment = candidate_segments[read_index];
        if segment.end_position <= run_start || segment.start_position >= run_end {
            candidate_segments[write_index] = segment;
            write_index += 1;
            continue;
        }
        let mut kept_left_part = false;
        if segment.start_position < run_start {
            let part_before_run = PeriodicSegment { end_position: run_start, ..segment };
            if part_before_run.meets_discovery_thresholds() {
                candidate_segments[write_index] = part_before_run;
                write_index += 1;
                kept_left_part = true;
            }
        }
        if segment.end_position > run_end {
            let part_after_run = PeriodicSegment { start_position: run_end, ..segment };
            if part_after_run.meets_discovery_thresholds() {
                if kept_left_part {
                    split_right_segments.push(part_after_run);
                } else {
                    candidate_segments[write_index] = part_after_run;
                    write_index += 1;
                }
            }
        }
    }
    candidate_segments.truncate(write_index);
    candidate_segments.extend_from_slice(split_right_segments);
}

/// Returns the run the greedy search takes next: the candidate covering the most bases, with ties going to the
/// shorter unit and then to the leftmost start.
fn choose_candidate_covering_the_most_bases(candidate_segments: &[PeriodicSegment]) -> Option<DiscoveredRepeatRun> {
    candidate_segments
        .iter()
        .min_by_key(|segment| {
            (Reverse(segment.number_of_bases_in_whole_copies()), segment.unit_length, segment.start_position)
        })
        .map(|segment| DiscoveredRepeatRun {
            start_position: segment.start_position,
            unit_length: segment.unit_length,
            number_of_copies: segment.number_of_whole_copies(),
        })
}

/// Repeatedly takes the run the greedy search chooses from `candidate_segments`, calls `on_chosen_run` with it, and
/// removes its bases from the remaining candidates, until no candidate is left.
fn take_candidates_greedily(
    candidate_segments: &mut Vec<PeriodicSegment>,
    split_right_segments: &mut Vec<PeriodicSegment>,
    mut on_chosen_run: impl FnMut(DiscoveredRepeatRun),
) {
    while let Some(chosen_run) = choose_candidate_covering_the_most_bases(candidate_segments) {
        on_chosen_run(chosen_run);
        remove_marked_run_from_candidate_segments_in_place(
            candidate_segments,
            split_right_segments,
            chosen_run.start_position,
            chosen_run.start_position + chosen_run.number_of_copies * chosen_run.unit_length,
        );
    }
}

/// Returns the first run the greedy search would choose:the candidate covering the most bases, with ties going to
/// the shorter unit and then to the leftmost start. Its number of copies is the strict LPS of its unit, since a
/// longer run of the same unit would be a candidate covering more bases.
///
/// Args:
///     sequence: the uppercase sequence
///     unmarked_stretches: the stretches to search, e.g. `[(0, sequence.len())]` for the whole sequence
///
/// Returns:
///     the run, or None if no candidate meets the discovery thresholds
pub fn find_repeat_run_covering_the_most_bases(
    sequence: &[u8],
    unmarked_stretches: &[(usize, usize)],
) -> Option<DiscoveredRepeatRun> {
    let mut scratch = RepeatDiscoveryScratch::default();
    for &(stretch_start, stretch_end) in unmarked_stretches {
        find_candidate_segments_in_unmarked_stretch_with_scratch(
            sequence,
            stretch_start,
            stretch_end,
            None,
            &mut scratch.active_dead_zone_runs,
            &mut scratch.newly_found_runs,
            &mut scratch.candidate_segments,
        );
    }
    choose_candidate_covering_the_most_bases(&scratch.candidate_segments)
}

/// Runs the two-stage greedy search inside a single unmarked stretch `stretch` (`0..stretch.len()`), calling
/// `on_discovered_run` with each chosen run (positions relative to `stretch`). Disjoint unmarked stretches don't
/// interact, so running per stretch chooses the exact same runs as searching all stretches together, with smaller
/// candidate lists and reusable scratch.
///
/// The two stages are:
/// 1. Tolerance-window unit lengths around each catalog motif length.
/// 2. Exact integer multiples `2*L, 3*L, ...` of each catalog motif length `L >= 2` on the unmarked bases remaining
///    after stage 1.
pub fn discover_repeat_units_in_single_stretch(
    stretch: &[u8],
    catalog_motif_lengths: &[usize],
    scratch: &mut RepeatDiscoveryScratch,
    mut on_discovered_run: impl FnMut(DiscoveredRepeatRun),
) {
    if stretch.len() < MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY {
        return;
    }
    let max_unit_length = stretch.len() / MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY;
    collect_tolerance_window_unit_lengths(catalog_motif_lengths, max_unit_length, &mut scratch.stage1_unit_lengths);

    // Stage 1: tolerance-window lengths
    scratch.stage1_marked_intervals.clear();
    if !scratch.stage1_unit_lengths.is_empty() {
        scratch.candidate_segments.clear();
        find_candidate_segments_in_unmarked_stretch_with_scratch(
            stretch,
            0,
            stretch.len(),
            Some(&scratch.stage1_unit_lengths),
            &mut scratch.active_dead_zone_runs,
            &mut scratch.newly_found_runs,
            &mut scratch.candidate_segments,
        );
        take_candidates_greedily(&mut scratch.candidate_segments, &mut scratch.split_right_segments, |chosen_run| {
            scratch.stage1_marked_intervals.push((
                chosen_run.start_position,
                chosen_run.start_position + chosen_run.number_of_copies * chosen_run.unit_length,
            ));
            on_discovered_run(chosen_run);
        });
    }

    // Stage 2: exact multiples of catalog motif lengths >= 2 on the unmarked bases remaining after stage 1
    scratch.stage2_remaining_stretches.clear();
    collect_remaining_stretches_after_marking(
        0,
        stretch.len(),
        &mut scratch.stage1_marked_intervals,
        &mut scratch.stage2_remaining_stretches,
    );
    let Some(max_remaining_stretch_length) =
        scratch.stage2_remaining_stretches.iter().map(|&(start, end)| end - start).max()
    else {
        return;
    };
    collect_multiple_unit_lengths(
        catalog_motif_lengths,
        &scratch.stage1_unit_lengths,
        max_remaining_stretch_length / MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY,
        &mut scratch.stage2_unit_lengths,
    );
    if scratch.stage2_unit_lengths.is_empty() {
        return;
    }
    for stretch_index in 0..scratch.stage2_remaining_stretches.len() {
        let (gap_start, gap_end) = scratch.stage2_remaining_stretches[stretch_index];
        scratch.candidate_segments.clear();
        find_candidate_segments_in_unmarked_stretch_with_scratch(
            stretch,
            gap_start,
            gap_end,
            Some(&scratch.stage2_unit_lengths),
            &mut scratch.active_dead_zone_runs,
            &mut scratch.newly_found_runs,
            &mut scratch.candidate_segments,
        );
        take_candidates_greedily(
            &mut scratch.candidate_segments,
            &mut scratch.split_right_segments,
            &mut on_discovered_run,
        );
    }
}

/// Runs the unrestricted greedy search for repeat units in the bases not marked as catalog motif copies.
///
/// Args:
///     sequence: the uppercase allele sequence
///     unmarked_stretches: the maximal stretches of bases that no catalog motif copy covers, from
///         find_unmarked_stretches
///
/// Returns:
///     the chosen runs, in the order the search chose them
pub fn discover_repeat_runs_greedily(
    sequence: &[u8],
    unmarked_stretches: &[(usize, usize)],
) -> Vec<DiscoveredRepeatRun> {
    let mut scratch = RepeatDiscoveryScratch::default();
    for &(stretch_start, stretch_end) in unmarked_stretches {
        find_candidate_segments_in_unmarked_stretch_with_scratch(
            sequence,
            stretch_start,
            stretch_end,
            None,
            &mut scratch.active_dead_zone_runs,
            &mut scratch.newly_found_runs,
            &mut scratch.candidate_segments,
        );
    }
    let mut chosen_runs = Vec::new();
    take_candidates_greedily(&mut scratch.candidate_segments, &mut scratch.split_right_segments, |chosen_run| {
        chosen_runs.push(chosen_run)
    });
    chosen_runs
}

#[cfg(test)]
mod tests {
    use super::*;

    fn discover_units(sequence: &[u8], is_marked_by_catalog_motif_copy: &[bool]) -> Vec<String> {
        discover_repeat_runs_greedily(sequence, &find_unmarked_stretches(is_marked_by_catalog_motif_copy))
            .iter()
            .map(|run| {
                String::from_utf8_lossy(&sequence[run.start_position..run.start_position + run.unit_length])
                    .into_owned()
            })
            .collect()
    }

    fn discover_units_with_nothing_marked(sequence: &[u8]) -> Vec<String> {
        discover_units(sequence, &vec![false; sequence.len()])
    }

    fn is_primitive_unit_by_trying_every_shorter_unit(unit: &[u8]) -> bool {
        !unit.is_empty()
            && (1..unit.len())
                .filter(|shorter_length| unit.len() % shorter_length == 0)
                .all(|shorter_length| unit[..shorter_length].repeat(unit.len() / shorter_length) != unit)
    }

    /// Follows the definition literally: before every pick, recomputes the unmarked stretches and their caps on the
    /// unit length, and tries every start position and every unit length for which `is_allowed_unit_length` is true.
    /// Marks each chosen run in `is_marked` and appends it to `chosen_runs`.
    fn append_runs_by_trying_every_candidate(
        sequence: &[u8],
        is_marked: &mut [bool],
        is_allowed_unit_length: impl Fn(usize) -> bool,
        chosen_runs: &mut Vec<DiscoveredRepeatRun>,
    ) {
        loop {
            let mut best_run: Option<DiscoveredRepeatRun> = None;
            for (stretch_start, stretch_end) in find_unmarked_stretches(is_marked) {
                for unit_length in 1..=(stretch_end - stretch_start) / 3 {
                    if !is_allowed_unit_length(unit_length) {
                        continue;
                    }
                    for start_position in stretch_start..=stretch_end - unit_length {
                        let unit = &sequence[start_position..start_position + unit_length];
                        if !is_primitive_unit_by_trying_every_shorter_unit(unit) {
                            continue;
                        }
                        let mut number_of_copies = 1;
                        while start_position + (number_of_copies + 1) * unit_length <= stretch_end
                            && &sequence[start_position + number_of_copies * unit_length
                                ..start_position + (number_of_copies + 1) * unit_length]
                                == unit
                        {
                            number_of_copies += 1;
                        }
                        if number_of_copies < 3 || number_of_copies * unit_length < 9 {
                            continue;
                        }
                        let run = DiscoveredRepeatRun { start_position, unit_length, number_of_copies };
                        let sort_key = |run: &DiscoveredRepeatRun| {
                            (Reverse(run.number_of_copies * run.unit_length), run.unit_length, run.start_position)
                        };
                        if best_run.is_none_or(|best_run| sort_key(&run) < sort_key(&best_run)) {
                            best_run = Some(run);
                        }
                    }
                }
            }
            let Some(best_run) = best_run else { break };
            for entry in &mut is_marked
                [best_run.start_position..best_run.start_position + best_run.number_of_copies * best_run.unit_length]
            {
                *entry = true;
            }
            chosen_runs.push(best_run);
        }
    }

    fn discover_repeat_runs_by_trying_every_candidate(sequence: &[u8], is_marked: &[bool]) -> Vec<DiscoveredRepeatRun> {
        let mut chosen_runs = Vec::new();
        append_runs_by_trying_every_candidate(sequence, &mut is_marked.to_vec(), |_| true, &mut chosen_runs);
        chosen_runs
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
    /// repeated a few times so that it has plenty of repeats, and marks up to 2 random short intervals in it.
    fn random_sequence_with_marked_bases(
        random_numbers: &mut DeterministicRandomNumbers,
        alphabet: &[u8],
        minimum_length: usize,
        maximum_unit_length: usize,
        maximum_number_of_copies: usize,
    ) -> (Vec<u8>, Vec<bool>) {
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
        let mut is_marked = vec![false; sequence.len()];
        for _ in 0..random_numbers.next_below(3) {
            let marked_start = random_numbers.next_below(sequence.len());
            let marked_end = (marked_start + 1 + random_numbers.next_below(8)).min(sequence.len());
            for entry in &mut is_marked[marked_start..marked_end] {
                *entry = true;
            }
        }
        (sequence, is_marked)
    }

    #[test]
    fn primitive_units() {
        for unit in [&b"A"[..], b"AT", b"CAG", b"AAT", b"ATATA", b"GATGGT", b"CCCTT"] {
            assert_eq!(smallest_repeating_unit_length(unit), unit.len(), "{}", String::from_utf8_lossy(unit));
        }
        for unit in [&b"AA"[..], b"AAAA", b"ATAT", b"CAGCAG", b"GATGGTGATGGT"] {
            assert!(smallest_repeating_unit_length(unit) < unit.len(), "{}", String::from_utf8_lossy(unit));
        }
    }

    #[test]
    fn eight_copies_of_a_single_base_are_not_discovered_and_nine_are() {
        assert_eq!(discover_units_with_nothing_marked(b"AGTCCCCCCCCTGA"), Vec::<String>::new());
        assert_eq!(discover_units_with_nothing_marked(b"AGTCCCCCCCCCTGA"), vec!["C"]);
    }

    #[test]
    fn four_copies_of_a_two_base_unit_are_not_discovered_and_five_are() {
        assert_eq!(discover_units_with_nothing_marked(b"GGCATATATATCGG"), Vec::<String>::new());
        assert_eq!(discover_units_with_nothing_marked(b"GGCATATATATATCGG"), vec!["AT"]);
    }

    #[test]
    fn three_copies_of_a_three_base_unit_covering_nine_bases_are_discovered() {
        assert_eq!(discover_units_with_nothing_marked(b"CCGTAGTAGTACC"), vec!["GTA"]);
        assert_eq!(discover_units_with_nothing_marked(b"CCGTAGTACC"), Vec::<String>::new());
    }

    #[test]
    fn non_primitive_units_are_never_reported() {
        assert_eq!(discover_units_with_nothing_marked(b"AAAAAAAAAAAAAAAAAAAAAAAA"), vec!["A"]);
        assert_eq!(discover_units_with_nothing_marked(b"GATATATATATATATATATATATAG"), vec!["AT"]);
        assert_eq!(discover_units_with_nothing_marked(b"CAGCAGCAGCAGCAGCAGCAGCAG"), vec!["CAG"]);
    }

    #[test]
    fn units_are_reported_as_their_exact_string_without_merging_rotations() {
        // Both runs have unit length 2 and 5 copies; TA starts at the T after the G
        assert_eq!(discover_units_with_nothing_marked(b"ATATATATATGTATATATATA"), vec!["AT", "TA"]);
    }

    #[test]
    fn ties_in_covered_bases_go_to_the_shorter_unit() {
        // A x12 and AAG x4 (starting at the last two A's) both cover 12 bases. A wins, which leaves GAAGAAGAA, so GAA
        // x3 is discovered next. If AAG won, A x10 would follow instead.
        let sequence = [b"A".repeat(12), b"GAAGAAGAAG".to_vec()].concat();
        assert_eq!(discover_units_with_nothing_marked(&sequence), vec!["A", "GAA"]);
    }

    #[test]
    fn ties_in_covered_bases_and_unit_length_go_to_the_leftmost_start() {
        // AC x5 at 0 and CG x5 at 9 share the C at position 9. AC wins, which leaves GC x4 (8 bases), too few.
        assert_eq!(discover_units_with_nothing_marked(b"ACACACACACGCGCGCGCG"), vec!["AC"]);
    }

    #[test]
    fn the_run_covering_the_most_bases_is_chosen_first_and_splits_its_stretch() {
        // CAG x5 (15 bases) wins over A x9 (9 bases); A x9 lies outside it and is found next
        let sequence = [b"AAAAAAAAA".to_vec(), b"T".to_vec(), b"CAG".repeat(5), b"T".to_vec()].concat();
        let runs = discover_repeat_runs_greedily(&sequence, &[(0, sequence.len())]);
        assert_eq!(
            runs,
            vec![
                DiscoveredRepeatRun { start_position: 10, unit_length: 3, number_of_copies: 5 },
                DiscoveredRepeatRun { start_position: 0, unit_length: 1, number_of_copies: 9 },
            ]
        );
    }

    #[test]
    fn the_unit_length_cap_is_recomputed_for_the_stretches_left_after_a_split() {
        // The whole sequence starts as one 30-base stretch (cap 10). After C x12 is marked, the stretches on either
        // side are exactly GTAGTAGTA, 9 bases each, whose cap of 3 still allows GTA, so both are found.
        let sequence = [b"GTAGTAGTA".to_vec(), b"C".repeat(12), b"GTAGTAGTA".to_vec()].concat();
        assert_eq!(discover_units_with_nothing_marked(&sequence), vec!["C", "GTA", "GTA"]);
    }

    #[test]
    fn a_candidate_that_overlaps_the_chosen_run_keeps_only_the_copies_outside_it() {
        // TA x5 ends with the A where A x11 starts. Once A x11 is taken, only TA x4 (8 bases) is left, too few.
        let sequence = [b"TATATATATA".to_vec(), b"A".repeat(10)].concat();
        assert_eq!(discover_units_with_nothing_marked(&sequence), vec!["A"]);
    }

    #[test]
    fn candidates_must_lie_inside_one_unmarked_stretch() {
        let sequence = b"CCCCCGCCCCC";
        let mut is_marked = vec![false; sequence.len()];
        assert_eq!(discover_units(sequence, &is_marked), Vec::<String>::new());
        let sequence = b"CCCCCCCCCCCC";
        is_marked = vec![false; sequence.len()];
        is_marked[6] = true;
        assert_eq!(discover_units(sequence, &is_marked), Vec::<String>::new());
        is_marked[6] = false;
        is_marked[11] = true;
        assert_eq!(discover_units(sequence, &is_marked), vec!["C"]);
    }

    #[test]
    fn greedy_search_matches_a_search_that_tries_every_candidate_and_recomputes_the_stretches_after_every_pick() {
        let mut random_numbers = DeterministicRandomNumbers { state: 0x9E37_79B9_7F4A_7C15 };
        for test_index in 0..3000 {
            let alphabet: &[u8] = [&b"AC"[..], b"ACG", b"ACGT"][test_index % 3];
            let (sequence, is_marked) = random_sequence_with_marked_bases(&mut random_numbers, alphabet, 10, 6, 6);
            assert_eq!(
                discover_repeat_runs_greedily(&sequence, &find_unmarked_stretches(&is_marked)),
                discover_repeat_runs_by_trying_every_candidate(&sequence, &is_marked),
                "sequence {} with marked bases {:?}",
                String::from_utf8_lossy(&sequence),
                is_marked
            );
        }
    }

    /// Brute-force two-stage oracle: runs stage 1 over tolerance-window lengths (recomputing unmarked stretches after
    /// every pick), then stage 2 over exact multiples of catalog motif lengths >= 2 on the remaining unmarked stretches.
    fn discover_repeat_runs_for_catalog_lengths_by_trying_every_candidate(
        sequence: &[u8],
        is_marked: &[bool],
        catalog_motif_lengths: &[usize],
    ) -> Vec<DiscoveredRepeatRun> {
        let is_stage1_length = |unit_length: usize| -> bool {
            catalog_motif_lengths.iter().copied().filter(|&l| l > 0).any(|catalog_length| {
                let tolerance = max_discovered_motif_length_difference(catalog_length);
                unit_length >= catalog_length.saturating_sub(tolerance).max(1)
                    && unit_length <= catalog_length.saturating_add(tolerance)
            })
        };
        let is_stage2_length = |unit_length: usize| -> bool {
            catalog_motif_lengths
                .iter()
                .copied()
                .filter(|&l| l >= 2)
                .any(|catalog_length| unit_length >= 2 * catalog_length && unit_length % catalog_length == 0)
        };
        let mut is_marked = is_marked.to_vec();
        let mut chosen_runs = Vec::new();
        append_runs_by_trying_every_candidate(sequence, &mut is_marked, is_stage1_length, &mut chosen_runs);
        append_runs_by_trying_every_candidate(sequence, &mut is_marked, is_stage2_length, &mut chosen_runs);
        chosen_runs
    }

    /// Runs the two-stage search on each unmarked stretch and returns every chosen run, with positions relative to
    /// `sequence`, in the order the search chose them.
    fn discover_runs_for_catalog_lengths(
        sequence: &[u8],
        unmarked_stretches: &[(usize, usize)],
        catalog_motif_lengths: &[usize],
    ) -> Vec<DiscoveredRepeatRun> {
        let mut runs = Vec::new();
        let mut scratch = RepeatDiscoveryScratch::default();
        for &(stretch_start, stretch_end) in unmarked_stretches {
            discover_repeat_units_in_single_stretch(
                &sequence[stretch_start..stretch_end],
                catalog_motif_lengths,
                &mut scratch,
                |run| runs.push(DiscoveredRepeatRun { start_position: stretch_start + run.start_position, ..run }),
            );
        }
        runs
    }

    fn discover_units_for_catalog_lengths(sequence: &[u8], catalog_motif_lengths: &[usize]) -> Vec<String> {
        discover_runs_for_catalog_lengths(sequence, &[(0, sequence.len())], catalog_motif_lengths)
            .iter()
            .map(|run| {
                String::from_utf8_lossy(&sequence[run.start_position..run.start_position + run.unit_length])
                    .into_owned()
            })
            .collect()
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
    fn smallest_repeating_unit_length_matches_brute_force() {
        for length in 1..=8 {
            for number in 0..(1usize << (2 * length)) {
                let unit: Vec<u8> = (0..length).map(|index| b"ACGT"[(number >> (2 * index)) & 3]).collect();
                let brute_force_period = (1..=length)
                    .find(|&period| length % period == 0 && unit[..period].repeat(length / period) == unit)
                    .unwrap();
                assert_eq!(
                    smallest_repeating_unit_length(&unit),
                    brute_force_period,
                    "unit {}",
                    String::from_utf8_lossy(&unit)
                );
            }
        }
    }

    #[test]
    fn tolerance_windows_and_multiples_are_enforced_during_discovery() {
        // L=1: allows only length 1 (no multiples)
        assert_eq!(discover_units_for_catalog_lengths(b"CCCCCCCCCC", &[1]), vec!["C"]);
        assert_eq!(discover_units_for_catalog_lengths(b"GTGTGTGTGT", &[1]), Vec::<String>::new());
        assert_eq!(discover_units_for_catalog_lengths(b"CCGCCGCCG", &[1]), Vec::<String>::new());

        // L=2: allows 2 (stage 1) and 4, 6, ... (stage 2); rejects 1, 3, 5
        assert_eq!(discover_units_for_catalog_lengths(b"GTGTGTGTGT", &[2]), vec!["GT"]);
        assert_eq!(discover_units_for_catalog_lengths(b"ACGTACGTACGT", &[2]), vec!["ACGT"]);
        assert_eq!(discover_units_for_catalog_lengths(b"CCCCCCCCCC", &[2]), Vec::<String>::new());
        assert_eq!(discover_units_for_catalog_lengths(b"CCGCCGCCG", &[2]), Vec::<String>::new());

        // L=3: allows 3 (stage 1) and 6, 9, ... (stage 2); rejects 1, 2, 4, 5, 7
        assert_eq!(discover_units_for_catalog_lengths(b"CCGCCGCCG", &[3]), vec!["CCG"]);
        assert_eq!(discover_units_for_catalog_lengths(b"CAACCGCAACCGCAACCG", &[3]), vec!["CAACCG"]);
        assert_eq!(discover_units_for_catalog_lengths(b"CAACAACCGCAACAACCGCAACAACCG", &[3]), vec!["CAACAACCG"]);
        assert_eq!(discover_units_for_catalog_lengths(b"CCCCCCCCCC", &[3]), Vec::<String>::new());
        assert_eq!(discover_units_for_catalog_lengths(b"GTGTGTGTGT", &[3]), Vec::<String>::new());
        assert_eq!(discover_units_for_catalog_lengths(b"ACGTACGTACGT", &[3]), Vec::<String>::new());
        assert_eq!(discover_units_for_catalog_lengths(b"ACGTGACGTGACGTG", &[3]), Vec::<String>::new());

        // L=5: allows 4, 5, 6 (stage 1) and 10, 15, ... (stage 2); rejects 3 and 7
        assert_eq!(discover_units_for_catalog_lengths(b"ACGTACGTACGT", &[5]), vec!["ACGT"]);
        assert_eq!(discover_units_for_catalog_lengths(b"CCCTGGCCCTGGCCCTGG", &[5]), vec!["CCCTGG"]);
        assert_eq!(discover_units_for_catalog_lengths(b"ACGTACGTAGACGTACGTAGACGTACGTAG", &[5]), vec!["ACGTACGTAG"]);
        assert_eq!(discover_units_for_catalog_lengths(b"CCGCCGCCG", &[5]), Vec::<String>::new());
        assert_eq!(discover_units_for_catalog_lengths(b"ACGTGTCACGTGTCACGTGTC", &[5]), Vec::<String>::new());

        // L=10: allows 8..=12 (stage 1) and 20, ... (stage 2); rejects 7 and 13
        let unit7 = b"ACGTGTC";
        let unit8 = b"ACGTGTCA";
        let unit12 = b"ACGTGTCAGCTA";
        let unit13 = b"ACGTGTCAGCTAG";
        assert_eq!(discover_units_for_catalog_lengths(&unit7.repeat(3), &[10]), Vec::<String>::new());
        assert_eq!(discover_units_for_catalog_lengths(&unit8.repeat(3), &[10]), vec!["ACGTGTCA"]);
        assert_eq!(discover_units_for_catalog_lengths(&unit12.repeat(3), &[10]), vec!["ACGTGTCAGCTA"]);
        assert_eq!(discover_units_for_catalog_lengths(&unit13.repeat(3), &[10]), Vec::<String>::new());

        // L=18: tolerance is 3 -> allows 15..=21 (stage 1) and 36, ... (stage 2); rejects 14 and 22
        let unit14 = b"ACGTACGTACGTAA";
        let unit15 = b"ACGTACGTACGTAAG";
        let unit21 = b"ACGTACGTACGTAAGTCAGTG";
        let unit22 = b"ACGTACGTACGTAAGTCAGTGC";
        assert_eq!(discover_units_for_catalog_lengths(&unit14.repeat(3), &[18]), Vec::<String>::new());
        assert_eq!(
            discover_units_for_catalog_lengths(&unit15.repeat(3), &[18]),
            vec![String::from_utf8_lossy(unit15).into_owned()]
        );
        assert_eq!(
            discover_units_for_catalog_lengths(&unit21.repeat(3), &[18]),
            vec![String::from_utf8_lossy(unit21).into_owned()]
        );
        assert_eq!(discover_units_for_catalog_lengths(&unit22.repeat(3), &[18]), Vec::<String>::new());
    }

    #[test]
    fn stage1_exhausts_tolerance_window_before_stage2_multiples() {
        // (CAA)3 CCG repeated 3 times (36 bp) contains both 3bp CAA x3 and 12bp CAACAACAACCG x3.
        // Stage 1 exhausts 3bp CAA first, marking all three (CAA)3 blocks and leaving only 3bp CCG gaps.
        let sequence = b"CAACAACAACCG".repeat(3);
        assert_eq!(discover_units_for_catalog_lengths(&sequence, &[3]), vec!["CAA", "CAA", "CAA"]);

        // When a stretch has both a 3bp repeat (TTC x3) and a disjoint 6bp multiple (CAACCG x4), stage 1 finds TTC
        // first and stage 2 finds CAACCG on the remaining unmarked bases.
        let mixed = [b"CAACCG".repeat(4), b"TTC".repeat(3)].concat();
        assert_eq!(discover_units_for_catalog_lengths(&mixed, &[3]), vec!["TTC", "CAACCG"]);
    }

    #[test]
    fn multi_motif_vc_uses_union_of_allowed_lengths_without_homopolymer_unlocking_all_lengths() {
        // MOTIFS lengths [1, 10]: allows 1 and 8..=12 (stage 1), 20, ... (stage 2); rejects 3bp and 5bp
        assert_eq!(discover_units_for_catalog_lengths(b"CCCCCCCCCC", &[1, 10]), vec!["C"]);
        assert_eq!(discover_units_for_catalog_lengths(&b"ACGTGTCA".repeat(3), &[1, 10]), vec!["ACGTGTCA"]);
        assert_eq!(discover_units_for_catalog_lengths(b"CCGCCGCCG", &[1, 10]), Vec::<String>::new());
        assert_eq!(discover_units_for_catalog_lengths(b"CCCTTCCCTTCCCTT", &[1, 10]), Vec::<String>::new());

        // MOTIFS lengths [3, 8]: 9bp is in stage 1 (8 + 1) and also 3 * 3; it is found in stage 1 and not duplicated
        let unit9 = b"CAACAACCG";
        assert_eq!(discover_units_for_catalog_lengths(&unit9.repeat(3), &[3, 8]), vec!["CAACAACCG"]);
    }

    #[test]
    fn long_homopolymer_in_restricted_mode_discovers_nothing_for_trinucleotide() {
        let sequence = b"C".repeat(10_000);
        assert_eq!(discover_units_for_catalog_lengths(&sequence, &[3]), Vec::<String>::new());
    }

    #[test]
    fn two_stage_greedy_search_matches_brute_force_oracle_on_random_sequences() {
        let mut random_numbers = DeterministicRandomNumbers { state: 0xD1B5_4A32_D192_ED03 };
        let catalog_length_sets: &[&[usize]] = &[&[1], &[2], &[3], &[4], &[5], &[10], &[1, 5], &[3, 8], &[2, 6]];
        for test_index in 0..2000 {
            // Cycle through every pairing of catalog length set and alphabet
            let alphabet: &[u8] = [&b"AC"[..], b"ACG", b"ACGT"][(test_index / catalog_length_sets.len()) % 3];
            let catalog_lengths = catalog_length_sets[test_index % catalog_length_sets.len()];
            let (sequence, is_marked) = random_sequence_with_marked_bases(&mut random_numbers, alphabet, 12, 9, 5);
            // Per-stretch search visits stretches (and stage-2 gaps) one at a time, so compare runs by position
            let mut actual_runs =
                discover_runs_for_catalog_lengths(&sequence, &find_unmarked_stretches(&is_marked), catalog_lengths);
            actual_runs.sort_unstable_by_key(|run| run.start_position);
            let mut expected_runs = discover_repeat_runs_for_catalog_lengths_by_trying_every_candidate(
                &sequence,
                &is_marked,
                catalog_lengths,
            );
            expected_runs.sort_unstable_by_key(|run| run.start_position);
            assert_eq!(
                actual_runs,
                expected_runs,
                "catalog_lengths {:?}, sequence {} with marked bases {:?}",
                catalog_lengths,
                String::from_utf8_lossy(&sequence),
                is_marked
            );
        }
    }
}
