//! strict-lps: the strict longest pure segment (LPS) of each motif in each allele of a TRGT VCF, plus repeat units
//! discovered in each allele that are near or a multiple of a catalog motif's length, or the longest repeat in a single
//! sequence.

pub mod cloud_storage_reading;
pub mod longest_pure_segment;
pub mod multiple_pattern_search;
pub mod output_writing;
pub mod record_processing;
pub mod repeat_unit_discovery;
pub mod sequence_input;
pub mod vcf_reading;
