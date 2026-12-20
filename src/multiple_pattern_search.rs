//! Finding every occurrence of several patterns in one pass over a sequence (the Aho-Corasick algorithm), so that the
//! values of many discovered units can be computed without one full pass over each allele per unit.

use std::collections::VecDeque;

/// Marks a missing trie edge or absent link in compact u32 tables.
const NO_STATE: u32 = u32::MAX;

/// High bit set on entries in `next_state_table` whose target state has at least one matching pattern (either itself
/// or a shorter suffix pattern). Non-matching bytes never touch the match metadata tables.
const HAS_MATCH_BIT: u32 = 1 << 31;
const STATE_INDEX_MASK: u32 = !HAS_MATCH_BIT;

/// A search table built from a list of distinct, non-empty patterns. Each state stands for a string: the longest end
/// of the text read so far that is the start of some pattern.
pub struct MultiplePatternSearcher {
    /// Maps each byte to its column in `next_state_table`. Bytes that occur in no pattern share column 0.
    column_by_byte: [u8; 256],
    /// Power-of-two stride shift (`stride = 1 << stride_shift >= number_of_columns`) so transitions avoid multiplies.
    stride_shift: u32,
    /// `next_state_table[(state << stride_shift) + column]` holds `target_state | HAS_MATCH_BIT` (if the target state
    /// has any match) or `target_state`. State 0 is the empty string.
    next_state_table: Vec<u32>,
    /// For each state, the state of the longest matching pattern ending there (`state` itself if it matches, else its
    /// longest matching proper suffix state), or `NO_STATE` if none.
    first_match_state_by_state: Vec<u32>,
    /// The index of the pattern equal to each state's string, or `NO_STATE` if none.
    pattern_index_by_state: Vec<u32>,
    /// For each state, the state of the longest pattern that is a proper suffix of the state's string, or `NO_STATE`.
    next_shorter_pattern_state_by_state: Vec<u32>,
    pattern_lengths: Vec<usize>,
}

impl MultiplePatternSearcher {
    /// Builds the search table from owned pattern vectors.
    ///
    /// Args:
    ///     patterns: distinct, non-empty patterns
    ///
    /// Returns:
    ///     the searcher
    pub fn new(patterns: &[Vec<u8>]) -> Self {
        let slices: Vec<&[u8]> = patterns.iter().map(Vec::as_slice).collect();
        Self::from_slices(&slices)
    }

    /// Builds the search table from pattern byte slices without cloning them.
    ///
    /// Args:
    ///     patterns: distinct, non-empty patterns
    ///
    /// Returns:
    ///     the searcher
    pub fn from_slices(patterns: &[&[u8]]) -> Self {
        let mut column_by_byte = [0u8; 256];
        let mut number_of_columns = 1usize;
        for &byte in patterns.iter().copied().flatten() {
            if column_by_byte[byte as usize] == 0 {
                debug_assert!(number_of_columns < 256);
                column_by_byte[byte as usize] = number_of_columns as u8;
                number_of_columns += 1;
            }
        }
        let stride = number_of_columns.next_power_of_two();
        let stride_shift = stride.trailing_zeros();

        let total_pattern_bytes: usize = patterns.iter().map(|pattern| pattern.len()).sum();
        let estimated_states = total_pattern_bytes + 1;
        let mut next_state_table = Vec::with_capacity(estimated_states * stride);
        next_state_table.resize(stride, NO_STATE);
        let mut pattern_index_by_state = Vec::with_capacity(estimated_states);
        pattern_index_by_state.push(NO_STATE);

        // A tree of the patterns' starts, one state per distinct start
        for (pattern_index, &pattern) in patterns.iter().enumerate() {
            let mut state = 0usize;
            for &byte in pattern {
                let cell = (state << stride_shift) + column_by_byte[byte as usize] as usize;
                if next_state_table[cell] == NO_STATE {
                    let new_state = pattern_index_by_state.len() as u32;
                    assert!(new_state < HAS_MATCH_BIT, "too many Aho-Corasick states");
                    next_state_table[cell] = new_state;
                    pattern_index_by_state.push(NO_STATE);
                    next_state_table.resize(next_state_table.len() + stride, NO_STATE);
                }
                state = next_state_table[cell] as usize;
            }
            pattern_index_by_state[state] = pattern_index as u32;
        }

        // Visiting states in order of string length, each state's fallback is the state of the longest proper suffix
        // of its string. A missing edge leads where the fallback's edge leads.
        let number_of_states = pattern_index_by_state.len();
        let mut fallback_state_by_state = vec![0usize; number_of_states];
        let mut next_shorter_pattern_state_by_state = vec![NO_STATE; number_of_states];
        let mut states_to_visit = VecDeque::with_capacity(number_of_states);
        for cell in next_state_table.iter_mut().take(number_of_columns) {
            if *cell == NO_STATE {
                *cell = 0;
            } else {
                states_to_visit.push_back(*cell as usize);
            }
        }
        while let Some(state) = states_to_visit.pop_front() {
            let fallback_row_offset = fallback_state_by_state[state] << stride_shift;
            let state_row_offset = state << stride_shift;
            for column in 0..number_of_columns {
                let cell = state_row_offset + column;
                let state_after_fallback = next_state_table[fallback_row_offset + column] as usize;
                if next_state_table[cell] == NO_STATE {
                    next_state_table[cell] = state_after_fallback as u32;
                    continue;
                }
                let child_state = next_state_table[cell] as usize;
                fallback_state_by_state[child_state] = state_after_fallback;
                next_shorter_pattern_state_by_state[child_state] =
                    if pattern_index_by_state[state_after_fallback] != NO_STATE {
                        state_after_fallback as u32
                    } else {
                        next_shorter_pattern_state_by_state[state_after_fallback]
                    };
                states_to_visit.push_back(child_state);
            }
        }

        let first_match_state_by_state: Vec<u32> = (0..number_of_states)
            .map(|state| {
                if pattern_index_by_state[state] != NO_STATE {
                    state as u32
                } else {
                    next_shorter_pattern_state_by_state[state]
                }
            })
            .collect();

        // Tag transitions into matching states with HAS_MATCH_BIT so non-matching steps skip match table lookups
        for state in 0..number_of_states {
            let row_offset = state << stride_shift;
            for column in 0..number_of_columns {
                let target_state = next_state_table[row_offset + column];
                if first_match_state_by_state[target_state as usize] != NO_STATE {
                    next_state_table[row_offset + column] = target_state | HAS_MATCH_BIT;
                }
            }
        }

        MultiplePatternSearcher {
            column_by_byte,
            stride_shift,
            next_state_table,
            first_match_state_by_state,
            pattern_index_by_state,
            next_shorter_pattern_state_by_state,
            pattern_lengths: patterns.iter().map(|pattern| pattern.len()).collect(),
        }
    }

    pub fn number_of_patterns(&self) -> usize {
        self.pattern_lengths.len()
    }

    pub fn pattern_length(&self, pattern_index: usize) -> usize {
        self.pattern_lengths[pattern_index]
    }

    /// Reports every occurrence of every pattern in `sequence`, overlapping occurrences included. Occurrences come in
    /// increasing order of end position, so the occurrences of any one pattern come in increasing order of start
    /// position.
    ///
    /// Args:
    ///     sequence: the sequence to search
    ///     record_occurrence: called with (pattern index, start position) for each occurrence
    pub fn find_all_occurrences(&self, sequence: &[u8], mut record_occurrence: impl FnMut(usize, usize)) {
        if self.pattern_lengths.is_empty() {
            return;
        }
        let mut state = 0usize;
        let stride_shift = self.stride_shift;
        let table = &self.next_state_table;
        let columns = &self.column_by_byte;
        for (position, &byte) in sequence.iter().enumerate() {
            let entry = table[(state << stride_shift) + columns[byte as usize] as usize];
            state = (entry & STATE_INDEX_MASK) as usize;
            if (entry & HAS_MATCH_BIT) != 0 {
                let end_position = position + 1;
                let mut match_state = self.first_match_state_by_state[state];
                while match_state != NO_STATE {
                    let pattern_index = self.pattern_index_by_state[match_state as usize] as usize;
                    record_occurrence(pattern_index, end_position - self.pattern_lengths[pattern_index]);
                    match_state = self.next_shorter_pattern_state_by_state[match_state as usize];
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::longest_pure_segment::find_all_occurrence_start_positions;

    fn find_occurrences_by_pattern(searcher: &MultiplePatternSearcher, sequence: &[u8]) -> Vec<Vec<usize>> {
        let mut start_positions_by_pattern = vec![Vec::new(); searcher.number_of_patterns()];
        searcher.find_all_occurrences(sequence, |pattern_index, start_position| {
            start_positions_by_pattern[pattern_index].push(start_position)
        });
        start_positions_by_pattern
    }

    #[test]
    fn finds_overlapping_occurrences_and_patterns_inside_other_patterns() {
        let patterns = vec![b"A".to_vec(), b"ATA".to_vec(), b"TA".to_vec(), b"ATATA".to_vec(), b"G".to_vec()];
        let searcher = MultiplePatternSearcher::new(&patterns);
        let sequence = b"CATATATNA";
        assert_eq!(
            find_occurrences_by_pattern(&searcher, sequence),
            vec![vec![1, 3, 5, 8], vec![1, 3], vec![2, 4], vec![1], vec![]]
        );
    }

    #[test]
    fn an_empty_sequence_has_no_occurrences() {
        let searcher = MultiplePatternSearcher::new(&[b"CAG".to_vec(), b"G".to_vec()]);
        assert_eq!(find_occurrences_by_pattern(&searcher, b""), vec![Vec::<usize>::new(), Vec::new()]);
    }

    #[test]
    fn no_patterns() {
        let searcher = MultiplePatternSearcher::new(&[]);
        assert_eq!(find_occurrences_by_pattern(&searcher, b"ACGT"), Vec::<Vec<usize>>::new());
    }

    #[test]
    fn matches_a_separate_search_for_each_pattern() {
        // Every pattern of 1 to 4 bases over A, C and T, searched at once in sequences over A, C, T and N
        let mut patterns = Vec::new();
        for length in 1..=4u32 {
            for number in 0..3usize.pow(length) {
                patterns.push((0..length).map(|index| b"ACT"[number / 3usize.pow(index) % 3]).collect::<Vec<u8>>());
            }
        }
        let searcher = MultiplePatternSearcher::new(&patterns);
        let mut state = 12345u64;
        for _ in 0..200 {
            let sequence: Vec<u8> = (0..60)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"AACCTTN"[(state >> 33) as usize % 7]
                })
                .collect();
            let start_positions_by_pattern = find_occurrences_by_pattern(&searcher, &sequence);
            for (pattern, start_positions) in patterns.iter().zip(&start_positions_by_pattern) {
                assert_eq!(start_positions, &find_all_occurrence_start_positions(&sequence, pattern));
            }
        }
    }
}
