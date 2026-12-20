//! Opening a TRGT VCF (plain text, gzip or bgzip; local, gs:// or s3://) and parsing its header and records.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::sync::Arc;

use flate2::bufread::MultiGzDecoder;
use flate2::read::GzDecoder;
use rayon::prelude::*;

use crate::cloud_storage_reading::{is_cloud_storage_url, open_cloud_storage_object_for_reading};

/// The first two bytes of every gzip file, bgzip included.
const GZIP_MAGIC_BYTES: [u8; 2] = [0x1f, 0x8b];

/// The empty BGZF block that ends every complete BGZF file (SAMv1 specification, section 4.1.2). Concatenated BGZF
/// files also have it in the middle.
const BGZF_END_OF_FILE_MARKER: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00, 0x1b, 0x00, 0x03,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Number of BGZF blocks framed and decompressed in parallel per batch (~4 MB uncompressed).
const BGZF_BLOCKS_PER_PARALLEL_BATCH: usize = 64;

/// Maximum uncompressed size hint allocated up front from a BGZF block's ISIZE trailer (valid BGZF blocks are <= 64 KB).
const MAXIMUM_BGZF_UNCOMPRESSED_HINT_BYTES: usize = 1 << 20;

pub(crate) const READ_BUFFER_SIZE_IN_BYTES: usize = 1 << 20;

/// Sentinel value for a missing allele (`.`) in [`CompactSampleGenotypes`].
pub const MISSING_ALLELE_INDEX: u32 = u32::MAX;

/// Compact, reusable storage for all sample genotypes of one VCF record without per-sample heap allocations.
#[derive(Default)]
pub struct CompactSampleGenotypes {
    /// Allele indices of every sample concatenated in sample order, in GT order within a sample (0 for REF, 1 for the
    /// first ALT allele, and so on; `MISSING_ALLELE_INDEX` for `.`). For example `0/1` adds 0 and 1, `1/.` adds 1 and
    /// `MISSING_ALLELE_INDEX`, and the haploid no-call `.` adds one `MISSING_ALLELE_INDEX`.
    pub allele_indices: Vec<u32>,
    /// Number of alleles (ploidy) of each sample, in sample order.
    pub ploidies: Vec<u32>,
    /// True when every sample has ploidy 2, allowing a tight diploid-only formatting loop.
    pub all_diploid: bool,
}

impl CompactSampleGenotypes {
    pub fn clear(&mut self) {
        self.allele_indices.clear();
        self.ploidies.clear();
        self.all_diploid = true;
    }

    pub fn number_of_samples(&self) -> usize {
        self.ploidies.len()
    }
}

/// Reusable scratch storage that [`parse_trgt_vcf_record_borrowed`] fills for each record without per-line
/// allocations.
#[derive(Default)]
pub struct VcfRecordParseScratch {
    /// Whether some sample carries each allele (REF first)
    pub is_allele_carried: Vec<bool>,
    pub sample_genotypes: CompactSampleGenotypes,
}

/// Opens a VCF for reading line by line: a local file, or a gs:// or s3:// object. A file that starts with the gzip
/// magic bytes is read with a decoder that reads every gzip member, which bgzip files need; anything else is read as
/// plain text. The file is read only forward, so a named pipe works too. When `thread_pool` has more than one thread
/// and the input is BGZF-compressed, its blocks are decompressed in parallel.
///
/// Args:
///     path_or_url: the VCF's local path, or its gs:// or s3:// URL
///     thread_pool: the threads to decompress BGZF blocks on, or None to decompress on the calling thread
///
/// Returns:
///     a buffered reader of the uncompressed text, or an error message
pub fn open_vcf_for_reading_with_thread_pool(
    path_or_url: &str,
    thread_pool: Option<Arc<rayon::ThreadPool>>,
) -> Result<Box<dyn BufRead + Send>, String> {
    let file: Box<dyn Read + Send> = if is_cloud_storage_url(path_or_url) {
        Box::new(open_cloud_storage_object_for_reading(path_or_url)?)
    } else {
        Box::new(File::open(path_or_url).map_err(|error| format!("could not open {}: {}", path_or_url, error))?)
    };
    decompress_if_gzip(file, thread_pool).map_err(|error| format!("could not read {}: {}", path_or_url, error))
}

/// Parses a BGZF block header (RFC 1952 + SAMv1 BGZF `BC` extra subfield) and returns the total compressed block size
/// (`BSIZE + 1`) if valid, or `None` if `header` is not a BGZF header.
fn parse_bgzf_block_size(header: &[u8]) -> Option<usize> {
    if header.len() < 12 || header[0] != 0x1f || header[1] != 0x8b || header[2] != 0x08 || (header[3] & 0x04) == 0 {
        return None;
    }
    let xlen = u16::from_le_bytes([header[10], header[11]]) as usize;
    let extra_end = 12 + xlen;
    if header.len() < extra_end {
        return None;
    }
    let extra = &header[12..extra_end];
    let mut pos = 0usize;
    while pos + 4 <= extra.len() {
        let si1 = extra[pos];
        let si2 = extra[pos + 1];
        let slen = u16::from_le_bytes([extra[pos + 2], extra[pos + 3]]) as usize;
        pos += 4;
        if pos + slen > extra.len() {
            return None;
        }
        if si1 == b'B' && si2 == b'C' && slen == 2 {
            let bsize = u16::from_le_bytes([extra[pos], extra[pos + 1]]) as usize;
            let block_size = bsize + 1;
            // Must fit the header + extra subfields + 8-byte CRC32/ISIZE trailer
            if block_size >= extra_end + 8 {
                return Some(block_size);
            }
            return None;
        }
        pos += slen;
    }
    None
}

/// Reads up to `buf.len()` bytes from `reader`, looping across short reads until `buf` is full or EOF is reached.
fn read_exact_or_eof(reader: &mut impl Read, buf: &mut [u8]) -> io::Result<usize> {
    let mut total = 0usize;
    while total < buf.len() {
        match reader.read(&mut buf[total..]) {
            Ok(0) => break,
            Ok(n) => total += n,
            Err(error) if error.kind() == io::ErrorKind::Interrupted => continue,
            Err(error) => return Err(error),
        }
    }
    Ok(total)
}

/// Decompresses a single raw BGZF block using `zlib-rs` (verifying gzip header, CRC32, and ISIZE). Returns the text
/// decompressed before any error along with the error, so that a damaged block yields the same text before its error
/// as a single-threaded decoder gives.
fn decompress_single_bgzf_block(raw_block: &[u8]) -> (Vec<u8>, Option<io::Error>) {
    let isize_hint = if raw_block.len() >= 4 {
        let raw_hint = u32::from_le_bytes([
            raw_block[raw_block.len() - 4],
            raw_block[raw_block.len() - 3],
            raw_block[raw_block.len() - 2],
            raw_block[raw_block.len() - 1],
        ]) as usize;
        raw_hint.min(MAXIMUM_BGZF_UNCOMPRESSED_HINT_BYTES)
    } else {
        0
    };
    let mut decompressed = Vec::with_capacity(isize_hint);
    // On an error, read_to_end keeps the bytes it read before it in `decompressed`
    let error = GzDecoder::new(raw_block).read_to_end(&mut decompressed).err();
    (decompressed, error)
}

/// The error for a BGZF stream that ends without [`BGZF_END_OF_FILE_MARKER`], as an interrupted download or copy
/// does when it stops between two blocks.
fn describe_missing_bgzf_end_of_file_marker() -> io::Error {
    io::Error::new(
        io::ErrorKind::UnexpectedEof,
        "the file ends without the BGZF end-of-file marker, so it looks truncated",
    )
}

/// Passes a compressed stream through unchanged while remembering its last bytes, to check at its end whether it ends
/// with [`BGZF_END_OF_FILE_MARKER`].
struct LastBytesRememberingReader {
    inner: Box<dyn BufRead + Send>,
    last_bytes: [u8; BGZF_END_OF_FILE_MARKER.len()],
}

impl Read for LastBytesRememberingReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let count = self.inner.read(buf)?;
        let new_bytes = &buf[..count];
        let number_of_remembered_bytes = self.last_bytes.len();
        if count >= number_of_remembered_bytes {
            self.last_bytes.copy_from_slice(&new_bytes[count - number_of_remembered_bytes..]);
        } else {
            self.last_bytes.copy_within(count.., 0);
            self.last_bytes[number_of_remembered_bytes - count..].copy_from_slice(new_bytes);
        }
        Ok(count)
    }
}

/// Decodes the gzip members of a BGZF stream one after another, and at the end of the stream returns
/// [`describe_missing_bgzf_end_of_file_marker`]'s error unless the stream ended with [`BGZF_END_OF_FILE_MARKER`].
struct BgzfMemberDecoderCheckingTheEndOfFileMarker {
    decoder: MultiGzDecoder<BufReader<LastBytesRememberingReader>>,
}

impl Read for BgzfMemberDecoderCheckingTheEndOfFileMarker {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let count = self.decoder.read(buf)?;
        if count == 0 && !buf.is_empty() && self.decoder.get_ref().get_ref().last_bytes != BGZF_END_OF_FILE_MARKER {
            return Err(describe_missing_bgzf_end_of_file_marker());
        }
        Ok(count)
    }
}

/// Returns a buffered reader of the uncompressed text of a BGZF stream, decompressed on the calling thread, that
/// reports a missing [`BGZF_END_OF_FILE_MARKER`] as an error after the last of the text.
fn decompress_bgzf_checking_the_end_of_file_marker(compressed: Box<dyn BufRead + Send>) -> Box<dyn BufRead + Send> {
    let compressed_reader =
        LastBytesRememberingReader { inner: compressed, last_bytes: [0; BGZF_END_OF_FILE_MARKER.len()] };
    Box::new(BufReader::with_capacity(
        READ_BUFFER_SIZE_IN_BYTES,
        BgzfMemberDecoderCheckingTheEndOfFileMarker {
            decoder: MultiGzDecoder::new(BufReader::with_capacity(READ_BUFFER_SIZE_IN_BYTES, compressed_reader)),
        },
    ))
}

/// Reads BGZF-compressed streams by framing compressed blocks sequentially and decompressing batches of blocks in
/// parallel on a Rayon thread pool. If a non-BGZF gzip member is encountered mid-stream, transparently falls back to
/// `MultiGzDecoder` for the remainder. Like the single-threaded path, it reports a stream that doesn't end with
/// [`BGZF_END_OF_FILE_MARKER`] as an error after the last of the text.
struct ParallelBgzfReader {
    inner: Option<Box<dyn BufRead + Send>>,
    fallback: Option<Box<dyn BufRead + Send>>,
    thread_pool: Arc<rayon::ThreadPool>,
    decompressed_blocks: Vec<Vec<u8>>,
    current_block_index: usize,
    current_block_offset: usize,
    raw_block_batch: Vec<Vec<u8>>,
    /// An error to return once the caller has consumed `decompressed_blocks`, which hold the text before it.
    pending_error: Option<io::Error>,
    /// Whether the last block framed so far is [`BGZF_END_OF_FILE_MARKER`]
    last_framed_block_is_end_of_file_marker: bool,
}

impl ParallelBgzfReader {
    fn new(inner: Box<dyn BufRead + Send>, thread_pool: Arc<rayon::ThreadPool>) -> Self {
        Self {
            inner: Some(inner),
            fallback: None,
            thread_pool,
            decompressed_blocks: Vec::new(),
            current_block_index: 0,
            current_block_offset: 0,
            raw_block_batch: Vec::with_capacity(BGZF_BLOCKS_PER_PARALLEL_BATCH),
            pending_error: None,
            last_framed_block_is_end_of_file_marker: false,
        }
    }

    /// Frames the next batch of compressed blocks and decompresses them in parallel. An error, whether reading the
    /// compressed stream or decompressing a block, is kept for `fill_buf` to return after the blocks before it.
    fn refill_decompressed_batch(&mut self) {
        self.decompressed_blocks.clear();
        self.current_block_index = 0;
        self.current_block_offset = 0;

        let Some(mut inner) = self.inner.take() else {
            return;
        };

        self.raw_block_batch.clear();
        let mut fallback_prefix: Option<Vec<u8>> = None;
        let mut keep_inner = true;

        let raw_block_batch = &mut self.raw_block_batch;
        let last_framed_block_is_end_of_file_marker = &mut self.last_framed_block_is_end_of_file_marker;
        let read_result = (|| -> io::Result<()> {
            for _ in 0..BGZF_BLOCKS_PER_PARALLEL_BATCH {
                let mut fixed_header = [0u8; 12];
                let fixed_read = read_exact_or_eof(&mut inner, &mut fixed_header)?;
                if fixed_read == 0 {
                    keep_inner = false;
                    if !*last_framed_block_is_end_of_file_marker {
                        return Err(describe_missing_bgzf_end_of_file_marker());
                    }
                    break;
                }
                if fixed_read < 12
                    || fixed_header[0] != 0x1f
                    || fixed_header[1] != 0x8b
                    || fixed_header[2] != 0x08
                    || (fixed_header[3] & 0x04) == 0
                {
                    fallback_prefix = Some(fixed_header[..fixed_read].to_vec());
                    keep_inner = false;
                    break;
                }
                let xlen = u16::from_le_bytes([fixed_header[10], fixed_header[11]]) as usize;
                let header_end = 12 + xlen;
                let mut block = Vec::with_capacity(header_end);
                block.extend_from_slice(&fixed_header);
                block.resize(header_end, 0);
                let extra_read = read_exact_or_eof(&mut inner, &mut block[12..])?;
                block.truncate(12 + extra_read);

                let Some(block_size) = parse_bgzf_block_size(&block) else {
                    fallback_prefix = Some(block);
                    keep_inner = false;
                    break;
                };

                block.resize(block_size, 0);
                let body_read = read_exact_or_eof(&mut inner, &mut block[header_end..])?;
                block.truncate(header_end + body_read);
                *last_framed_block_is_end_of_file_marker = block == BGZF_END_OF_FILE_MARKER;
                raw_block_batch.push(block);
                if header_end + body_read < block_size {
                    // Truncated block; decompression will report UnexpectedEof
                    keep_inner = false;
                    break;
                }
            }
            Ok(())
        })();

        if let Some(prefix) = fallback_prefix {
            self.fallback =
                Some(decompress_bgzf_checking_the_end_of_file_marker(Box::new(io::Cursor::new(prefix).chain(inner))));
        } else if keep_inner && read_result.is_ok() {
            self.inner = Some(inner);
        }

        if !self.raw_block_batch.is_empty() {
            let results: Vec<(Vec<u8>, Option<io::Error>)> = self
                .thread_pool
                .install(|| self.raw_block_batch.par_iter().map(|block| decompress_single_bgzf_block(block)).collect());
            for (decompressed, decompression_error) in results {
                if !decompressed.is_empty() {
                    self.decompressed_blocks.push(decompressed);
                }
                if let Some(decompression_error) = decompression_error {
                    // This block comes before anything a read error stopped at, so its error is the one to report
                    self.stop_after_current_blocks_with_error(decompression_error);
                    return;
                }
            }
        }
        if let Err(read_error) = read_result {
            self.stop_after_current_blocks_with_error(read_error);
        }
    }

    /// Makes `fill_buf` return `error` once the caller has consumed the blocks decompressed so far, and stops reading
    /// after that, like a single-threaded decoder that reaches the damaged or unreadable part of the stream.
    fn stop_after_current_blocks_with_error(&mut self, error: io::Error) {
        self.pending_error = Some(error);
        self.inner = None;
        self.fallback = None;
    }
}

impl Read for ParallelBgzfReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let available = self.fill_buf()?;
        let count = available.len().min(buf.len());
        buf[..count].copy_from_slice(&available[..count]);
        self.consume(count);
        Ok(count)
    }
}

impl BufRead for ParallelBgzfReader {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        loop {
            while self.current_block_index < self.decompressed_blocks.len()
                && self.current_block_offset >= self.decompressed_blocks[self.current_block_index].len()
            {
                self.current_block_index += 1;
                self.current_block_offset = 0;
            }
            if self.current_block_index < self.decompressed_blocks.len() {
                return Ok(&self.decompressed_blocks[self.current_block_index][self.current_block_offset..]);
            }
            if let Some(error) = self.pending_error.take() {
                return Err(error);
            }
            if self.inner.is_none() {
                break;
            }
            self.refill_decompressed_batch();
        }
        match self.fallback {
            Some(ref mut fallback) => fallback.fill_buf(),
            None => Ok(&[]),
        }
    }

    fn consume(&mut self, amount: usize) {
        if self.current_block_index < self.decompressed_blocks.len() {
            self.current_block_offset += amount;
        } else if let Some(ref mut fallback) = self.fallback {
            fallback.consume(amount);
        }
    }
}

/// Returns a buffered reader of a file's uncompressed text, decompressing it if it starts with the gzip magic bytes. A
/// stream that starts with a BGZF header must end with [`BGZF_END_OF_FILE_MARKER`]; one that doesn't is reported as an
/// error after the last of its text. Uses parallel BGZF block decompression when `thread_pool` has >1 thread.
fn decompress_if_gzip(
    file: Box<dyn Read + Send>,
    thread_pool: Option<Arc<rayon::ThreadPool>>,
) -> io::Result<Box<dyn BufRead + Send>> {
    let mut buffered_file = BufReader::with_capacity(READ_BUFFER_SIZE_IN_BYTES, file);
    // Read enough leading bytes (typically available in one fill_buf) to detect gzip and a BGZF header (18 bytes)
    let initial = buffered_file.fill_buf()?;
    let (is_gzip, is_bgzf, whole_file): (bool, bool, Box<dyn BufRead + Send>) = if initial.len() >= 18 {
        let is_gzip = initial.starts_with(&GZIP_MAGIC_BYTES);
        let is_bgzf = parse_bgzf_block_size(initial).is_some();
        (is_gzip, is_bgzf, Box::new(buffered_file))
    } else {
        // Small file or short initial read (e.g. a pipe delivering a few bytes at a time): read up to 18 bytes safely
        let mut first_bytes = [0u8; 18];
        let number_of_bytes_read = read_exact_or_eof(&mut buffered_file, &mut first_bytes)?;
        let first_bytes = &first_bytes[..number_of_bytes_read];
        (
            first_bytes.starts_with(&GZIP_MAGIC_BYTES),
            parse_bgzf_block_size(first_bytes).is_some(),
            Box::new(io::Cursor::new(first_bytes.to_vec()).chain(buffered_file)),
        )
    };
    if !is_gzip {
        return Ok(whole_file);
    }
    if !is_bgzf {
        return Ok(Box::new(BufReader::with_capacity(READ_BUFFER_SIZE_IN_BYTES, MultiGzDecoder::new(whole_file))));
    }
    Ok(match thread_pool.filter(|pool| pool.current_num_threads() > 1) {
        Some(pool) => Box::new(ParallelBgzfReader::new(whole_file, pool)),
        None => decompress_bgzf_checking_the_end_of_file_marker(whole_file),
    })
}

/// Returns the sample names from the `#CHROM` header line: the columns after FORMAT.
///
/// Args:
///     header_line: the `#CHROM` line, without its line ending
///
/// Returns:
///     the sample names in order
pub fn parse_sample_names_from_header_line(header_line: &str) -> Vec<String> {
    header_line.split('\t').skip(9).map(String::from).collect()
}

/// Returns true if `byte` is a GT allele that the fast paths of [`parse_genotype_bytes_into`] handle: `.` or one digit.
#[inline(always)]
fn is_single_character_allele(byte: u8) -> bool {
    byte == b'.' || byte.is_ascii_digit()
}

/// Checks that `allele_index` refers to one of the record's alleles and marks that allele as carried.
///
/// Args:
///     allele_index: the allele index from the GT value (0 for REF, 1 for the first ALT allele, and so on)
///     genotype_bytes: the whole GT value, for the error message
///     is_allele_carried: whether some sample carries each of the record's alleles (REF plus ALT), updated in place
///
/// Returns:
///     the allele index, or an error message if the record has no such allele
#[inline(always)]
fn check_and_mark_called_allele(
    allele_index: usize,
    genotype_bytes: &[u8],
    is_allele_carried: &mut [bool],
) -> Result<u32, String> {
    match is_allele_carried.get_mut(allele_index) {
        Some(is_carried) => {
            *is_carried = true;
            Ok(allele_index as u32)
        }
        None => Err(describe_allele_index_out_of_range(genotype_bytes, allele_index, is_allele_carried.len())),
    }
}

/// Decodes a single-character allele accepted by [`is_single_character_allele`]: `.` gives `MISSING_ALLELE_INDEX`, and
/// a digit is checked and marked by [`check_and_mark_called_allele`].
#[inline(always)]
fn decode_single_character_allele(
    byte: u8,
    genotype_bytes: &[u8],
    is_allele_carried: &mut [bool],
) -> Result<u32, String> {
    if byte == b'.' {
        return Ok(MISSING_ALLELE_INDEX);
    }
    check_and_mark_called_allele((byte - b'0') as usize, genotype_bytes, is_allele_carried)
}

#[cold]
fn describe_allele_index_out_of_range(genotype_bytes: &[u8], allele_index: usize, number_of_alleles: usize) -> String {
    format!(
        "the genotype '{}' refers to allele {}, but the record has only {} alleles",
        String::from_utf8_lossy(genotype_bytes),
        allele_index,
        number_of_alleles
    )
}

/// Parses a single GT byte slice into `allele_indices`, marking carried alleles in `is_allele_carried` (one entry per
/// allele of the record, REF first, which also bounds the allowed allele indices), and returns
/// `(ploidy, any_allele_carried)`.
///
/// Fast-paths 1-byte and 3-byte single-digit/missing genotypes (covering >99% of human VCF samples without iterators
/// or `str::parse`), falling back to the general parser for multi-digit allele indices, polyploid genotypes, or errors.
#[inline]
fn parse_genotype_bytes_into(
    genotype_bytes: &[u8],
    allele_indices: &mut Vec<u32>,
    is_allele_carried: &mut [bool],
) -> Result<(u32, bool), String> {
    // Fast path: 3-byte diploid single-digit/missing genotype (e.g. `0/1`, `1|2`, `./.`, `1/.`)
    if genotype_bytes.len() == 3
        && (genotype_bytes[1] == b'/' || genotype_bytes[1] == b'|')
        && is_single_character_allele(genotype_bytes[0])
        && is_single_character_allele(genotype_bytes[2])
    {
        let a0 = decode_single_character_allele(genotype_bytes[0], genotype_bytes, is_allele_carried)?;
        let a1 = decode_single_character_allele(genotype_bytes[2], genotype_bytes, is_allele_carried)?;
        allele_indices.push(a0);
        allele_indices.push(a1);
        return Ok((2, a0 != MISSING_ALLELE_INDEX || a1 != MISSING_ALLELE_INDEX));
    }
    // Fast path: 1-byte haploid genotype (`.`, `0`, `1`, ...)
    if genotype_bytes.len() == 1 && is_single_character_allele(genotype_bytes[0]) {
        let a0 = decode_single_character_allele(genotype_bytes[0], genotype_bytes, is_allele_carried)?;
        allele_indices.push(a0);
        return Ok((1, a0 != MISSING_ALLELE_INDEX));
    }
    parse_genotype_bytes_general(genotype_bytes, allele_indices, is_allele_carried)
}

#[cold]
fn parse_genotype_bytes_general(
    genotype_bytes: &[u8],
    allele_indices: &mut Vec<u32>,
    is_allele_carried: &mut [bool],
) -> Result<(u32, bool), String> {
    let genotype_text = std::str::from_utf8(genotype_bytes)
        .map_err(|_| format!("could not parse the genotype '{}'", String::from_utf8_lossy(genotype_bytes)))?;
    let mut ploidy = 0u32;
    let mut carried = false;
    for allele_text in genotype_text.split(['/', '|']) {
        ploidy += 1;
        if allele_text == "." {
            allele_indices.push(MISSING_ALLELE_INDEX);
            continue;
        }
        let allele_index: usize =
            allele_text.parse().map_err(|_| format!("could not parse the genotype '{}'", genotype_text))?;
        allele_indices.push(check_and_mark_called_allele(allele_index, genotype_bytes, is_allele_carried)?);
        carried = true;
    }
    Ok((ploidy, carried))
}

/// Returns a column-count mismatch error if the line has the wrong number of tab-separated columns. The parser reports
/// a wrong column count in preference to any other error in the line.
#[cold]
fn check_column_count_error(line: &str, number_of_samples: usize) -> Option<String> {
    let number_of_columns = 1 + memchr::memchr_iter(b'\t', line.as_bytes()).count();
    let number_of_sample_columns = number_of_columns.saturating_sub(9);
    if number_of_columns < 8 || number_of_sample_columns != number_of_samples {
        Some(format!(
            "expected {} columns ({} samples) but found {}",
            if number_of_samples == 0 { 8 } else { 9 + number_of_samples },
            number_of_samples,
            number_of_columns
        ))
    } else {
        None
    }
}

/// Extracts the next tab-delimited slice from `bytes`, advancing `bytes` past the tab (or emptying it at the end).
#[inline]
fn next_tab_field<'a>(bytes: &mut &'a [u8], done: &mut bool) -> Option<&'a [u8]> {
    if *done {
        return None;
    }
    match memchr::memchr(b'\t', bytes) {
        Some(tab_position) => {
            let field = &bytes[..tab_position];
            *bytes = &bytes[tab_position + 1..];
            Some(field)
        }
        None => {
            *done = true;
            let field = *bytes;
            *bytes = &[];
            Some(field)
        }
    }
}

/// Extracts the `genotype_field_index`-th `:`-separated subfield of a sample column, or `.` (a haploid no-call) if the
/// column has fewer subfields.
#[inline]
fn extract_genotype_subfield(sample_bytes: &[u8], genotype_field_index: usize) -> &[u8] {
    let mut subfield_rest = sample_bytes;
    for _ in 0..genotype_field_index {
        match memchr::memchr(b':', subfield_rest) {
            Some(colon) => subfield_rest = &subfield_rest[colon + 1..],
            None => return b".",
        }
    }
    match memchr::memchr(b':', subfield_rest) {
        Some(colon) => &subfield_rest[..colon],
        None => subfield_rest,
    }
}

/// Parses a VCF record line without allocating `String`s, `Vec<&str>`, or per-sample `Vec`s. A wrong column count is
/// reported in preference to any other error in the line.
///
/// Args:
///     line: the record line, without its line ending
///     number_of_samples: the number of samples in the `#CHROM` header line
///     raw_alleles_out: set to REF followed by the ALT alleles, each without its first (padding) base, as written in
///         the VCF (not uppercased)
///     catalog_motifs_out: set to INFO/MOTIFS, as written in the VCF
///     scratch: set to the sample genotypes and to which alleles some sample carries
///
/// Returns:
///     INFO/TRID and whether any sample has a called allele, or an error message saying what is missing or malformed
pub fn parse_trgt_vcf_record_borrowed<'a>(
    line: &'a str,
    number_of_samples: usize,
    raw_alleles_out: &mut Vec<&'a [u8]>,
    catalog_motifs_out: &mut Vec<&'a str>,
    scratch: &mut VcfRecordParseScratch,
) -> Result<(&'a str, bool), String> {
    let mut rest = line.as_bytes();
    let mut done = false;

    // Columns 0..8: CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO
    let mut fixed_columns: [&[u8]; 8] = [b""; 8];
    for column in &mut fixed_columns {
        *column = next_tab_field(&mut rest, &mut done)
            .ok_or_else(|| check_column_count_error(line, number_of_samples).unwrap())?;
    }
    let [_, _, _, ref_field, alt_field, _, _, info_field] = fixed_columns;

    // If number_of_samples == 0, an optional FORMAT column (9th column) is allowed, but a 10th column is an error.
    let format_field = if number_of_samples == 0 {
        let _optional_format = next_tab_field(&mut rest, &mut done);
        if next_tab_field(&mut rest, &mut done).is_some() {
            return Err(check_column_count_error(line, number_of_samples).unwrap());
        }
        None
    } else {
        match next_tab_field(&mut rest, &mut done) {
            Some(f) => Some(f),
            None => return Err(check_column_count_error(line, number_of_samples).unwrap()),
        }
    };

    // Collect raw allele slices (without padding base) without copying or uppercasing
    raw_alleles_out.clear();
    raw_alleles_out.push(ref_field.get(1..).unwrap_or(&[]));
    if alt_field != b"." {
        let mut alt_rest = alt_field;
        loop {
            match memchr::memchr(b',', alt_rest) {
                Some(comma) => {
                    raw_alleles_out.push(alt_rest[..comma].get(1..).unwrap_or(&[]));
                    alt_rest = &alt_rest[comma + 1..];
                }
                None => {
                    raw_alleles_out.push(alt_rest.get(1..).unwrap_or(&[]));
                    break;
                }
            }
        }
    }
    // SAFETY: `info_field` is a subslice of valid UTF-8 `line` bounded by ASCII `\t` delimiters.
    let info_str = unsafe { std::str::from_utf8_unchecked(info_field) };
    let mut tandem_repeat_id = None;
    let mut motifs_str = None;
    for info_entry in info_str.split(';') {
        if let Some(value) = info_entry.strip_prefix("TRID=") {
            tandem_repeat_id = Some(value);
        } else if let Some(value) = info_entry.strip_prefix("MOTIFS=") {
            motifs_str = Some(value);
        }
    }
    let tandem_repeat_id = match tandem_repeat_id {
        Some(id) => id,
        None => {
            if let Some(col_err) = check_column_count_error(line, number_of_samples) {
                return Err(col_err);
            }
            return Err("the INFO column has no TRID".to_string());
        }
    };
    let motifs_str = match motifs_str {
        Some(m) => m,
        None => {
            if let Some(col_err) = check_column_count_error(line, number_of_samples) {
                return Err(col_err);
            }
            return Err("the INFO column has no MOTIFS".to_string());
        }
    };
    catalog_motifs_out.clear();
    catalog_motifs_out.extend(motifs_str.split(','));

    scratch.is_allele_carried.clear();
    scratch.is_allele_carried.resize(raw_alleles_out.len(), false);
    scratch.sample_genotypes.clear();
    let mut any_allele_carried = false;

    if let Some(format_bytes) = format_field {
        let genotype_field_index = if format_bytes == b"GT" || format_bytes.starts_with(b"GT:") {
            0usize
        } else {
            // SAFETY: `format_bytes` is a subslice of valid UTF-8 `line` bounded by ASCII `\t`.
            let format_str = unsafe { std::str::from_utf8_unchecked(format_bytes) };
            match format_str.split(':').position(|key| key == "GT") {
                Some(index) => index,
                None => {
                    if let Some(col_err) = check_column_count_error(line, number_of_samples) {
                        return Err(col_err);
                    }
                    return Err("the FORMAT column has no GT field".to_string());
                }
            }
        };

        scratch.sample_genotypes.ploidies.reserve(number_of_samples);
        scratch.sample_genotypes.allele_indices.reserve(number_of_samples * 2);

        let mut sample_index = 0usize;
        while let Some(sample_bytes) = next_tab_field(&mut rest, &mut done) {
            if sample_index >= number_of_samples {
                return Err(check_column_count_error(line, number_of_samples).unwrap());
            }
            let (ploidy, carried) = match parse_genotype_bytes_into(
                extract_genotype_subfield(sample_bytes, genotype_field_index),
                &mut scratch.sample_genotypes.allele_indices,
                &mut scratch.is_allele_carried,
            ) {
                Ok(v) => v,
                Err(error_message) => {
                    if let Some(col_err) = check_column_count_error(line, number_of_samples) {
                        return Err(col_err);
                    }
                    return Err(format!("sample {}: {}", sample_index + 1, error_message));
                }
            };
            if ploidy != 2 {
                scratch.sample_genotypes.all_diploid = false;
            }
            scratch.sample_genotypes.ploidies.push(ploidy);
            any_allele_carried |= carried;
            sample_index += 1;
        }
        if sample_index != number_of_samples {
            return Err(check_column_count_error(line, number_of_samples).unwrap());
        }
    }

    Ok((tandem_repeat_id, any_allele_carried))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One sample's genotype in GT order, with None for a missing allele.
    type TestGenotype = Vec<Option<u32>>;

    /// Splits compact genotypes into one [`TestGenotype`] per sample.
    fn split_genotypes_by_sample(genotypes: &CompactSampleGenotypes) -> Vec<TestGenotype> {
        let mut remaining_allele_indices = genotypes.allele_indices.as_slice();
        genotypes
            .ploidies
            .iter()
            .map(|&ploidy| {
                let (sample_allele_indices, rest) = remaining_allele_indices.split_at(ploidy as usize);
                remaining_allele_indices = rest;
                sample_allele_indices.iter().map(|&index| (index != MISSING_ALLELE_INDEX).then_some(index)).collect()
            })
            .collect()
    }

    /// Parses one GT value with [`parse_genotype_bytes_into`] and returns it with the alleles it marked as carried.
    fn parse_genotype_text(genotype_text: &str, number_of_alleles: usize) -> Result<(TestGenotype, Vec<bool>), String> {
        let mut allele_indices = Vec::new();
        let mut is_allele_carried = vec![false; number_of_alleles];
        let (ploidy, any_allele_carried) =
            parse_genotype_bytes_into(genotype_text.as_bytes(), &mut allele_indices, &mut is_allele_carried)?;
        assert_eq!(ploidy as usize, allele_indices.len());
        assert_eq!(any_allele_carried, is_allele_carried.contains(&true));
        let genotypes = CompactSampleGenotypes { allele_indices, ploidies: vec![ploidy], all_diploid: ploidy == 2 };
        Ok((split_genotypes_by_sample(&genotypes).remove(0), is_allele_carried))
    }

    /// What [`parse_trgt_vcf_record_borrowed`] returns for a record, with the raw alleles and genotypes copied out.
    #[derive(Debug, PartialEq)]
    struct ParsedRecord {
        tandem_repeat_id: String,
        catalog_motifs: Vec<String>,
        raw_alleles: Vec<Vec<u8>>,
        sample_genotypes: Vec<TestGenotype>,
        is_allele_carried: Vec<bool>,
        any_allele_carried: bool,
    }

    fn parse_record(line: &str, number_of_samples: usize) -> Result<ParsedRecord, String> {
        let mut raw_alleles = Vec::new();
        let mut catalog_motifs = Vec::new();
        let mut scratch = VcfRecordParseScratch::default();
        let (tandem_repeat_id, any_allele_carried) = parse_trgt_vcf_record_borrowed(
            line,
            number_of_samples,
            &mut raw_alleles,
            &mut catalog_motifs,
            &mut scratch,
        )?;
        Ok(ParsedRecord {
            tandem_repeat_id: tandem_repeat_id.to_string(),
            catalog_motifs: catalog_motifs.into_iter().map(String::from).collect(),
            raw_alleles: raw_alleles.into_iter().map(<[u8]>::to_vec).collect(),
            sample_genotypes: split_genotypes_by_sample(&scratch.sample_genotypes),
            is_allele_carried: scratch.is_allele_carried,
            any_allele_carried,
        })
    }

    #[test]
    fn diploid_unphased_and_phased_genotypes() {
        assert_eq!(parse_genotype_text("0/1", 2), Ok((vec![Some(0), Some(1)], vec![true, true])));
        assert_eq!(parse_genotype_text("1|0", 2), Ok((vec![Some(1), Some(0)], vec![true, true])));
        assert_eq!(parse_genotype_text("1/1", 3), Ok((vec![Some(1), Some(1)], vec![false, true, false])));
        let mut expected_carried_alleles = vec![false; 13];
        expected_carried_alleles[3] = true;
        expected_carried_alleles[12] = true;
        assert_eq!(parse_genotype_text("12/3", 13), Ok((vec![Some(12), Some(3)], expected_carried_alleles)));
    }

    #[test]
    fn haploid_genotype() {
        assert_eq!(parse_genotype_text("1", 2), Ok((vec![Some(1)], vec![false, true])));
        assert_eq!(parse_genotype_text("10", 11).map(|(genotype, _)| genotype), Ok(vec![Some(10)]));
    }

    #[test]
    fn partial_genotypes_keep_the_missing_allele_in_its_place() {
        assert_eq!(parse_genotype_text("1/.", 2), Ok((vec![Some(1), None], vec![false, true])));
        assert_eq!(parse_genotype_text(".|0", 2), Ok((vec![None, Some(0)], vec![true, false])));
    }

    #[test]
    fn no_call_genotypes_keep_their_number_of_alleles() {
        assert_eq!(parse_genotype_text(".", 2), Ok((vec![None], vec![false, false])));
        assert_eq!(parse_genotype_text("./.", 2), Ok((vec![None, None], vec![false, false])));
        assert_eq!(parse_genotype_text(".|.", 2), Ok((vec![None, None], vec![false, false])));
        assert_eq!(parse_genotype_text("././.", 2), Ok((vec![None, None, None], vec![false, false])));
    }

    #[test]
    fn malformed_genotypes_and_out_of_range_allele_indices_are_errors() {
        assert_eq!(parse_genotype_text("", 2), Err("could not parse the genotype ''".to_string()));
        assert_eq!(parse_genotype_text("A/1", 2), Err("could not parse the genotype 'A/1'".to_string()));
        for (genotype_text, allele_index) in [("0/2", 2), ("2|0", 2), ("2", 2), ("0/12", 12)] {
            assert_eq!(
                parse_genotype_text(genotype_text, 2),
                Err(format!(
                    "the genotype '{}' refers to allele {}, but the record has only 2 alleles",
                    genotype_text, allele_index
                ))
            );
        }
    }

    #[test]
    fn record_with_alt_alleles_drops_the_padding_base_and_finds_gt_by_name() {
        let line = "chr1\t100\t.\tTcagcag\tTCAG,TCAGCAGCAG\t.\t.\tTRID=1-100-106-CAG;END=106;MOTIFS=CAG;STRUC=x\t\
                    AL:GT\t3,6:0/1\t9:2\t.:.\t3:1/.";
        let record = parse_record(line, 4).unwrap();
        assert_eq!(record.tandem_repeat_id, "1-100-106-CAG");
        assert_eq!(record.catalog_motifs, vec!["CAG"]);
        // The parser leaves the alleles as written; record_processing uppercases the carried ones
        assert_eq!(record.raw_alleles, vec![b"cagcag".to_vec(), b"CAG".to_vec(), b"CAGCAGCAG".to_vec()]);
        assert_eq!(
            record.sample_genotypes,
            vec![vec![Some(0), Some(1)], vec![Some(2)], vec![None], vec![Some(1), None]]
        );
        assert_eq!(record.is_allele_carried, vec![true, true, true]);
        assert!(record.any_allele_carried);
    }

    #[test]
    fn record_without_alt_alleles_and_with_several_motifs() {
        let line = "chr1\t100\t.\tACAGCAGTTTT\t.\t.\t.\tTRID=VC1;END=110;MOTIFS=CAG,T\tGT\t0/0\t.";
        let record = parse_record(line, 2).unwrap();
        assert_eq!(record.catalog_motifs, vec!["CAG", "T"]);
        assert_eq!(record.raw_alleles, vec![b"CAGCAGTTTT".to_vec()]);
        assert_eq!(record.sample_genotypes, vec![vec![Some(0), Some(0)], vec![None]]);
    }

    #[test]
    fn a_record_in_which_no_sample_has_a_called_allele_carries_no_allele() {
        let line = "chr1\t100\t.\tACAG\tACAGCAG\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t./.\t.\t.|.";
        let record = parse_record(line, 3).unwrap();
        assert_eq!(record.sample_genotypes, vec![vec![None, None], vec![None], vec![None, None]]);
        assert_eq!(record.is_allele_carried, vec![false, false]);
        assert!(!record.any_allele_carried);
    }

    #[test]
    fn a_sample_column_that_leaves_out_gt_is_a_haploid_no_call() {
        let line = "chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tAL:GT\t3";
        let record = parse_record(line, 1).unwrap();
        assert_eq!(record.sample_genotypes, vec![vec![None]]);
    }

    #[test]
    fn records_missing_required_parts_are_errors() {
        assert!(parse_record("chr1\t100\t.\tACAG\t.\t.\t.\tMOTIFS=CAG\tGT\t0/0", 1).is_err());
        assert!(parse_record("chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x\tGT\t0/0", 1).is_err());
        assert!(parse_record("chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tAL\t3", 1).is_err());
        assert!(parse_record("chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t0/0", 2).is_err());
        assert!(parse_record("chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t0/1", 1).is_err());
    }

    #[test]
    fn sample_names_come_from_the_columns_after_format() {
        assert_eq!(
            parse_sample_names_from_header_line("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2"),
            vec!["S1", "S2"]
        );
        assert_eq!(
            parse_sample_names_from_header_line("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"),
            Vec::<String>::new()
        );
    }

    #[test]
    fn empty_gt_or_colon_leading_sample_column_is_error() {
        assert!(parse_record("chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT:AL\t:3", 1).is_err());
        assert_eq!(
            parse_record("chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT:AL\t0:1:2", 1).unwrap().sample_genotypes,
            vec![vec![Some(0)]]
        );
    }

    #[test]
    fn parallel_bgzf_reader_matches_plain_vcf_and_handles_concatenated_bgzf_and_plain_gzip() {
        use std::path::PathBuf;
        let data_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests").join("data");
        let plain_bytes = std::fs::read(data_dir.join("small_trgt.vcf")).unwrap();
        let bgzf_bytes = std::fs::read(data_dir.join("small_trgt.vcf.gz")).unwrap();
        let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap());

        // Single BGZF file via open_vcf_for_reading_with_thread_pool
        let mut reader = open_vcf_for_reading_with_thread_pool(
            data_dir.join("small_trgt.vcf.gz").to_str().unwrap(),
            Some(Arc::clone(&pool)),
        )
        .unwrap();
        let mut decompressed = Vec::new();
        reader.read_to_end(&mut decompressed).unwrap();
        assert_eq!(decompressed, plain_bytes);

        // Concatenated BGZF (>64 blocks + empty EOF markers in the middle) followed by a plain gzip member and, since
        // the stream starts as BGZF, the BGZF end-of-file marker
        let mut combined_compressed = Vec::new();
        let mut expected = Vec::new();
        for _ in 0..80 {
            combined_compressed.extend_from_slice(&bgzf_bytes);
            expected.extend_from_slice(&plain_bytes);
        }
        let mut plain_gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        io::Write::write_all(&mut plain_gz, b"TRAILING_PLAIN_GZIP\n").unwrap();
        combined_compressed.extend_from_slice(&plain_gz.finish().unwrap());
        combined_compressed.extend_from_slice(&BGZF_END_OF_FILE_MARKER);
        expected.extend_from_slice(b"TRAILING_PLAIN_GZIP\n");

        for thread_pool in [None, Some(pool)] {
            let mut reader =
                decompress_if_gzip(Box::new(io::Cursor::new(combined_compressed.clone())), thread_pool).unwrap();
            let mut actual = Vec::new();
            reader.read_to_end(&mut actual).unwrap();
            assert_eq!(actual, expected);
        }
    }

    /// Decompresses `compressed_bytes` with one thread and with four, and returns both results.
    fn decompress_with_one_and_with_several_threads(compressed_bytes: &[u8]) -> [io::Result<Vec<u8>>; 2] {
        let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap());
        [None, Some(pool)].map(|thread_pool| {
            let mut decompressed = Vec::new();
            decompress_if_gzip(Box::new(io::Cursor::new(compressed_bytes.to_vec())), thread_pool)?
                .read_to_end(&mut decompressed)?;
            Ok(decompressed)
        })
    }

    #[test]
    fn bgzip_files_their_concatenations_and_plain_multi_member_gzip_files_are_read_in_full() {
        use std::path::PathBuf;
        let data_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests").join("data");
        let plain_bytes = std::fs::read(data_dir.join("small_trgt.vcf")).unwrap();
        let bgzf_bytes = std::fs::read(data_dir.join("small_trgt.vcf.gz")).unwrap();
        assert!(bgzf_bytes.ends_with(&BGZF_END_OF_FILE_MARKER));

        let mut plain_multi_member_gzip_bytes = Vec::new();
        for half in plain_bytes.chunks(plain_bytes.len().div_ceil(2)) {
            let mut member = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
            io::Write::write_all(&mut member, half).unwrap();
            plain_multi_member_gzip_bytes.extend_from_slice(&member.finish().unwrap());
        }

        for (compressed_bytes, expected_bytes) in [
            (bgzf_bytes.clone(), plain_bytes.clone()),
            // The end-of-file marker of the first file is in the middle
            (bgzf_bytes.repeat(2), plain_bytes.repeat(2)),
            (plain_multi_member_gzip_bytes, plain_bytes.clone()),
        ] {
            for result in decompress_with_one_and_with_several_threads(&compressed_bytes) {
                assert_eq!(result.unwrap(), expected_bytes);
            }
        }
    }

    #[test]
    fn a_bgzip_file_truncated_between_blocks_is_reported_after_the_same_lines_with_one_or_several_threads() {
        use std::path::PathBuf;
        let data_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests").join("data");
        let bgzf_bytes = std::fs::read(data_dir.join("small_trgt.vcf.gz")).unwrap();
        let without_the_end_of_file_marker =
            |bytes: &[u8]| bytes[..bytes.len() - BGZF_END_OF_FILE_MARKER.len()].to_vec();

        let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap());
        for truncated_bytes in [
            // After the second of the 5 data blocks (289 + 169 bytes)
            bgzf_bytes[..458].to_vec(),
            // After the last data block
            without_the_end_of_file_marker(&bgzf_bytes),
            // After the last data block of 80 copies (480 blocks, in several parallel batches)
            without_the_end_of_file_marker(&bgzf_bytes.repeat(80)),
        ] {
            let single_threaded_result = count_lines_before_error(
                decompress_if_gzip(Box::new(io::Cursor::new(truncated_bytes.clone())), None).unwrap(),
            );
            let parallel_result = count_lines_before_error(
                decompress_if_gzip(Box::new(io::Cursor::new(truncated_bytes)), Some(Arc::clone(&pool))).unwrap(),
            );
            assert_eq!(
                single_threaded_result.1.as_deref(),
                Some("the file ends without the BGZF end-of-file marker, so it looks truncated")
            );
            assert_eq!(parallel_result, single_threaded_result);
        }
    }

    /// Reads lines the way the strict-lps binary does until the end or an error, and returns the number of lines read
    /// and the error message.
    fn count_lines_before_error(mut reader: Box<dyn BufRead + Send>) -> (usize, Option<String>) {
        let mut number_of_lines = 0;
        let mut line = Vec::new();
        loop {
            line.clear();
            match reader.read_until(b'\n', &mut line) {
                Ok(0) => return (number_of_lines, None),
                Ok(_) => number_of_lines += 1,
                Err(error) => return (number_of_lines, Some(error.to_string())),
            }
        }
    }

    #[test]
    fn a_damaged_bgzf_block_mid_file_is_reported_after_the_same_lines_with_one_or_several_threads() {
        use std::path::PathBuf;
        let data_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests").join("data");
        // small_trgt.vcf.gz has 5 data blocks and an empty end-of-file block, so 80 copies have 480 blocks, which the
        // parallel reader decompresses in batches of 64
        let bgzf_bytes = std::fs::read(data_dir.join("small_trgt.vcf.gz")).unwrap().repeat(80);
        let block_start_and_size = |block_index: usize| {
            let mut block_start = 0;
            for _ in 0..block_index {
                block_start += parse_bgzf_block_size(&bgzf_bytes[block_start..]).unwrap();
            }
            (block_start, parse_bgzf_block_size(&bgzf_bytes[block_start..]).unwrap())
        };

        // Block 74 is the 11th block of the second batch; its CRC32 (the 8th to 5th last bytes) no longer matches
        let (block_start, block_size) = block_start_and_size(74);
        let mut bytes_with_a_wrong_checksum = bgzf_bytes.clone();
        bytes_with_a_wrong_checksum[block_start + block_size - 8] ^= 0xff;
        // The file ends in the middle of block 100, like an interrupted download
        let (block_start, block_size) = block_start_and_size(100);
        let truncated_bytes = bgzf_bytes[..block_start + block_size / 2].to_vec();

        let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap());
        for damaged_bytes in [bytes_with_a_wrong_checksum, truncated_bytes] {
            let single_threaded_result = count_lines_before_error(
                decompress_if_gzip(Box::new(io::Cursor::new(damaged_bytes.clone())), None).unwrap(),
            );
            let parallel_result = count_lines_before_error(
                decompress_if_gzip(Box::new(io::Cursor::new(damaged_bytes)), Some(Arc::clone(&pool))).unwrap(),
            );
            assert!(single_threaded_result.1.is_some(), "{:?}", single_threaded_result);
            // Each copy of the file has 13 lines, and the damage is in the 13th or 17th copy
            assert!(single_threaded_result.0 >= 12 * 13, "{:?}", single_threaded_result);
            assert_eq!(parallel_result, single_threaded_result);
        }
    }
}
