use std::io::{self, BufRead, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::{mpsc, Arc};

use clap::Parser;
use rayon::prelude::*;

use strict_lps::cloud_storage_reading::is_cloud_storage_url;
use strict_lps::output_writing::OutputDestination;
use strict_lps::record_processing::{format_header_line, parse_and_compute_output_rows_into, RecordProcessingScratch};
use strict_lps::sequence_input::{
    describe_longest_repeat_in_sequence, describe_motif_repeats_in_sequence, parse_nucleotide_sequence,
};
use strict_lps::vcf_reading::{open_vcf_for_reading_with_thread_pool, parse_sample_names_from_header_line};

/// Records are grouped into batches of at most this many records for parallel processing.
const MAXIMUM_NUMBER_OF_RECORDS_PER_BATCH: usize = 2000;

/// A batch also ends once its raw record bytes reach this threshold, bounding in-flight pipeline memory when records
/// are wide (e.g. thousands of samples).
const MAXIMUM_NUMBER_OF_INPUT_BYTES_PER_BATCH: usize = 16 * 1024 * 1024;

/// Number of batches buffered between pipeline stages (reader -> compute -> writer).
const PIPELINE_CHANNEL_CAPACITY: usize = 2;

const WRITE_BUFFER_SIZE_IN_BYTES: usize = 1 << 20;

/// Flush threshold for single-threaded streaming output buffer.
const SINGLE_THREAD_OUTPUT_FLUSH_BYTES: usize = 64 * 1024;

/// Computes the longest uninterrupted run of each repeat motif in the allele sequences of a TRGT VCF (either
/// single-sample or multi-sample). It outputs a table with one row per (locus, motif) pair and one column per sample,
/// indicating how many repeats of that motif are present in the longest pure segment (LPS) on each haplotype in the
/// given sample. Alternatively, you can provide a literal DNA sequence on the command line instead of the VCF path to
/// see how the tool parses it, adding --motifs to see what it would report for a VCF record with those catalog motifs
/// whose only allele is that sequence.
#[derive(Parser)]
#[command(name = "strict-lps", version)]
struct CommandLineArguments {
    /// Number of threads to use
    #[arg(long, value_name = "N", default_value_t = 1, value_parser = clap::value_parser!(u32).range(1..))]
    threads: u32,

    /// Only report the motifs in INFO/MOTIFS (or --motifs), and skip the search for other repeat units
    #[arg(long)]
    only_known_motifs: bool,

    /// With a sequence: the catalog motifs, comma-separated like INFO/MOTIFS (e.g. CAG,CCG). Each one's LPS is
    /// reported, followed by the LPS of the other repeat units found in the sequence
    #[arg(long, value_name = "MOTIFS", value_delimiter = ',')]
    motifs: Vec<String>,

    /// Write the table to this file instead of stdout, gzipped if the name ends in .gz
    #[arg(long, value_name = "FILE")]
    output: Option<PathBuf>,

    /// A TRGT VCF (plain, gzipped or bgzipped) as a local path or a gs:// or s3:// URL, or a DNA sequence such as
    /// CAGCAGCAG
    #[arg(value_name = "VCF_OR_SEQUENCE")]
    trgt_vcf_or_sequence: String,
}

fn main() {
    let command_line_arguments = CommandLineArguments::parse();
    if let Err(error_message) = run(&command_line_arguments) {
        eprintln!("strict-lps: {}", error_message);
        std::process::exit(1);
    }
}

/// Writes bytes to the output. Exits quietly if the reader of stdout closed it early (e.g. `| head`).
fn write_output(output_writer: &mut impl Write, bytes: &[u8]) -> Result<(), String> {
    match output_writer.write_all(bytes) {
        Ok(()) => Ok(()),
        Err(error) if error.kind() == io::ErrorKind::BrokenPipe => std::process::exit(0),
        Err(error) => Err(format!("could not write the output: {}", error)),
    }
}

/// Writes what is left in the buffer and finishes the output (for a gzip file, its last block). A reader of stdout
/// that closed it early is not an error.
fn finish_output(output_writer: BufWriter<OutputDestination>) -> Result<(), String> {
    match output_writer.into_inner().map_err(|error| error.into_error()).and_then(OutputDestination::finish) {
        Ok(()) => Ok(()),
        Err(error) if error.kind() == io::ErrorKind::BrokenPipe => Ok(()),
        Err(error) => Err(format!("could not write the output: {}", error)),
    }
}

/// Reads the next line's raw bytes (without its trailing `\n` or `\r\n`) by appending into `buffer`.
/// Returns `Ok(None)` at EOF, `Ok(Some((start, end)))` giving the line's byte range inside `buffer`, or an error message
/// naming the line if it can't be read.
///
/// Args:
///     vcf_reader: the VCF's text
///     buffer: the line is appended here
///     line_number: the 1-based number of the line being read, for the error message
///     vcf_path_or_url: the VCF's path or URL, for the error message
#[inline]
fn read_raw_line_into(
    vcf_reader: &mut dyn BufRead,
    buffer: &mut Vec<u8>,
    line_number: usize,
    vcf_path_or_url: &str,
) -> Result<Option<(usize, usize)>, String> {
    let start = buffer.len();
    let bytes_read = vcf_reader
        .read_until(b'\n', buffer)
        .map_err(|error| format!("could not read line {} of {}: {}", line_number, vcf_path_or_url, error))?;
    if bytes_read == 0 {
        return Ok(None);
    }
    let mut end = start + bytes_read;
    if end > start && buffer[end - 1] == b'\n' {
        end -= 1;
    }
    if end > start && buffer[end - 1] == b'\r' {
        end -= 1;
    }
    buffer.truncate(end);
    Ok(Some((start, end)))
}

/// Returns a VCF line as text, or an error message if it isn't valid UTF-8.
#[inline]
fn decode_line_as_utf8<'a>(line_bytes: &'a [u8], line_number: usize, vcf_path_or_url: &str) -> Result<&'a str, String> {
    std::str::from_utf8(line_bytes).map_err(|_| {
        format!("could not read line {} of {}: stream did not contain valid UTF-8", line_number, vcf_path_or_url)
    })
}

/// Classifies a line that comes after the `#CHROM` header line.
///
/// Args:
///     line_bytes: the line, without its line ending
///     line_number: the 1-based line number, for error messages
///     vcf_path_or_url: the VCF's path or URL, for error messages
///
/// Returns:
///     true for a record line (its UTF-8 is checked when it is parsed), false for an empty or `##` line to skip, or an
///     error message for a skipped line that isn't valid UTF-8 or for a second `#CHROM` header line
#[inline]
fn is_record_line_after_header(line_bytes: &[u8], line_number: usize, vcf_path_or_url: &str) -> Result<bool, String> {
    if line_bytes.is_empty() || line_bytes.starts_with(b"##") {
        decode_line_as_utf8(line_bytes, line_number, vcf_path_or_url)?;
        return Ok(false);
    }
    if line_bytes[0] == b'#' {
        return Err(format!("line {}: a second #CHROM header line", line_number));
    }
    Ok(true)
}

/// Appends the output rows of one record line to `output`, or returns an error message naming the line.
///
/// Args:
///     line_bytes: the record line, without its line ending
///     line_number: the 1-based line number, for error messages
///     vcf_path_or_url: the VCF's path or URL, for error messages
///     number_of_samples: the number of samples in the `#CHROM` header line
///     only_known_motifs: write only the catalog motif rows
///     scratch: reusable buffers
///     output: the rows are appended here
#[inline]
fn append_rows_of_record_line(
    line_bytes: &[u8],
    line_number: usize,
    vcf_path_or_url: &str,
    number_of_samples: usize,
    only_known_motifs: bool,
    scratch: &mut RecordProcessingScratch,
    output: &mut Vec<u8>,
) -> Result<(), String> {
    let line = decode_line_as_utf8(line_bytes, line_number, vcf_path_or_url)?;
    parse_and_compute_output_rows_into(line, number_of_samples, only_known_motifs, scratch, output)
        .map_err(|error_message| format!("line {}: {}", line_number, error_message))
}

/// A batch of raw VCF record lines stored contiguously in one byte buffer, avoiding per-line `String` allocations and
/// moving UTF-8 validation onto worker threads.
struct RawRecordBatch {
    bytes: Vec<u8>,
    /// `(line_number, start_offset, end_offset)` for each record in `bytes`.
    lines: Vec<(usize, usize, usize)>,
}

impl RawRecordBatch {
    fn new() -> Self {
        Self { bytes: Vec::new(), lines: Vec::new() }
    }

    fn clear(&mut self) {
        self.bytes.clear();
        self.lines.clear();
    }
}

fn run(command_line_arguments: &CommandLineArguments) -> Result<(), String> {
    let vcf_path_or_sequence = &command_line_arguments.trgt_vcf_or_sequence;
    let output_path = command_line_arguments.output.as_deref();
    // A gs:// or s3:// URL, or any existing path that isn't a directory, is read as a VCF. Paths include named pipes
    // such as <(...) and /dev/stdin.
    if is_cloud_storage_url(vcf_path_or_sequence)
        || std::fs::metadata(vcf_path_or_sequence).is_ok_and(|metadata| !metadata.is_dir())
    {
        if !command_line_arguments.motifs.is_empty() {
            return Err(
                "--motifs can only be used with a sequence, since a VCF's motifs come from INFO/MOTIFS".to_string()
            );
        }
        return process_vcf(
            vcf_path_or_sequence,
            command_line_arguments.threads,
            command_line_arguments.only_known_motifs,
            output_path,
        );
    }
    let Some(sequence) = parse_nucleotide_sequence(vcf_path_or_sequence) else {
        return Err(describe_argument_that_is_neither_a_file_nor_a_sequence(vcf_path_or_sequence));
    };
    let catalog_motifs = command_line_arguments
        .motifs
        .iter()
        .map(|motif| {
            parse_nucleotide_sequence(motif)
                .ok_or_else(|| format!("--motifs: '{}' isn't a sequence of A, C, G and T", motif))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if command_line_arguments.only_known_motifs && catalog_motifs.is_empty() {
        return Err(
            "--only-known-motifs can't be used with a sequence unless --motifs gives its catalog motifs".to_string()
        );
    }
    let description = if catalog_motifs.is_empty() {
        describe_longest_repeat_in_sequence(&sequence)
    } else {
        describe_motif_repeats_in_sequence(&sequence, &catalog_motifs, command_line_arguments.only_known_motifs)
    };
    let mut output_writer = BufWriter::new(OutputDestination::open(output_path)?);
    write_output(&mut output_writer, format!("{}\n", description).as_bytes())?;
    finish_output(output_writer)
}

/// Returns the error message for an argument that is neither an existing file nor a nucleotide sequence, naming the
/// first character that isn't A, C, G or T.
fn describe_argument_that_is_neither_a_file_nor_a_sequence(argument: &str) -> String {
    const MAXIMUM_NUMBER_OF_CHARACTERS_TO_SHOW: usize = 50;
    let mut argument_to_show: String = argument.chars().take(MAXIMUM_NUMBER_OF_CHARACTERS_TO_SHOW).collect();
    if argument.chars().count() > MAXIMUM_NUMBER_OF_CHARACTERS_TO_SHOW {
        argument_to_show.push_str("...");
    }
    let mut error_message =
        format!("'{}' is neither an existing file nor a sequence of A, C, G and T", argument_to_show);
    if let Some(character) = argument.chars().find(|character| !"ACGTacgt".contains(*character)) {
        error_message.push_str(&format!(" (it contains '{}')", character));
    }
    error_message
}

/// Reads a TRGT VCF and writes the output table. If an output file was given and an error stops the run after the
/// file was created, the file is deleted, so that no partial table is left behind, unless the output path was a
/// device, a named pipe or a symlink before the run.
fn process_vcf(
    vcf_path_or_url: &str,
    threads: u32,
    only_known_motifs: bool,
    output_path: Option<&Path>,
) -> Result<(), String> {
    let thread_pool = if threads > 1 {
        Some(Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads as usize)
                .build()
                .map_err(|error| format!("could not start {} threads: {}", threads, error))?,
        ))
    } else {
        None
    };

    // Creating the output file truncates it, so an output path that names the input VCF would destroy the input
    if let Some(output_path) = output_path {
        let canonical_output_path = std::fs::canonicalize(output_path).ok();
        if canonical_output_path.is_some() && canonical_output_path == std::fs::canonicalize(vcf_path_or_url).ok() {
            return Err(format!("--output {} is the input VCF", output_path.display()));
        }
    }
    // The VCF is opened before the output file is created, so that a VCF that can't be read leaves an existing
    // output file untouched
    let vcf_reader = open_vcf_for_reading_with_thread_pool(vcf_path_or_url, thread_pool.clone())?;
    // Only a regular file, or one this run creates, may be deleted on failure. Deleting a device such as /dev/null, a
    // named pipe or a symlink would remove something the run didn't make.
    let output_path_to_delete_on_failure =
        output_path.filter(|output_path| match std::fs::symlink_metadata(output_path) {
            Ok(metadata) => metadata.is_file(),
            Err(error) => error.kind() == io::ErrorKind::NotFound,
        });
    let output_destination = OutputDestination::open_with_thread_pool(output_path, thread_pool.clone())?;
    let buffer_capacity = if matches!(output_destination, OutputDestination::ParallelGzipFile(_)) {
        // ParallelGzipWriter already buffers uncompressed chunks internally
        0
    } else {
        WRITE_BUFFER_SIZE_IN_BYTES
    };
    let output_writer = BufWriter::with_capacity(buffer_capacity, output_destination);
    let result = match thread_pool {
        None => write_output_table_single_threaded(vcf_reader, vcf_path_or_url, only_known_motifs, output_writer),
        Some(pool) => write_output_table_pipelined(vcf_reader, vcf_path_or_url, pool, only_known_motifs, output_writer),
    };
    if result.is_err() {
        if let Some(output_path) = output_path_to_delete_on_failure {
            // The run already failed, so a failure to delete the partial file adds nothing to report
            let _ = std::fs::remove_file(output_path);
        }
    }
    result
}

/// Reads header lines until `#CHROM`, writes the output header line, and returns `(number_of_samples, last_line_number)`.
fn read_and_write_header(
    vcf_reader: &mut dyn BufRead,
    vcf_path_or_url: &str,
    output_writer: &mut impl Write,
) -> Result<(usize, usize), String> {
    let mut line_buffer = Vec::new();
    let mut line_number = 0usize;
    loop {
        line_buffer.clear();
        let Some((start, end)) = read_raw_line_into(vcf_reader, &mut line_buffer, line_number + 1, vcf_path_or_url)?
        else {
            return Err(format!("{} has no #CHROM header line", vcf_path_or_url));
        };
        line_number += 1;
        let line = decode_line_as_utf8(&line_buffer[start..end], line_number, vcf_path_or_url)?;
        if line.is_empty() || line.starts_with("##") {
            continue;
        }
        if line.starts_with('#') {
            let sample_names = parse_sample_names_from_header_line(line);
            write_output(output_writer, format_header_line(&sample_names).as_bytes())?;
            return Ok((sample_names.len(), line_number));
        }
        return Err(format!("line {}: a record before the #CHROM header line", line_number));
    }
}

/// Single-threaded streaming path: avoids Rayon startup and batch buffering, keeping buffers hot in cache.
fn write_output_table_single_threaded(
    mut vcf_reader: Box<dyn BufRead + Send>,
    vcf_path_or_url: &str,
    only_known_motifs: bool,
    mut output_writer: BufWriter<OutputDestination>,
) -> Result<(), String> {
    let (number_of_samples, mut line_number) =
        read_and_write_header(&mut *vcf_reader, vcf_path_or_url, &mut output_writer)?;
    let mut line_buffer = Vec::new();
    let mut scratch = RecordProcessingScratch::default();
    let mut output_buffer = Vec::with_capacity(SINGLE_THREAD_OUTPUT_FLUSH_BYTES * 2);

    loop {
        line_buffer.clear();
        let Some((start, end)) =
            read_raw_line_into(&mut *vcf_reader, &mut line_buffer, line_number + 1, vcf_path_or_url)?
        else {
            break;
        };
        line_number += 1;
        let line_bytes = &line_buffer[start..end];
        if !is_record_line_after_header(line_bytes, line_number, vcf_path_or_url)? {
            continue;
        }
        append_rows_of_record_line(
            line_bytes,
            line_number,
            vcf_path_or_url,
            number_of_samples,
            only_known_motifs,
            &mut scratch,
            &mut output_buffer,
        )?;
        if output_buffer.len() >= SINGLE_THREAD_OUTPUT_FLUSH_BYTES {
            write_output(&mut output_writer, &output_buffer)?;
            output_buffer.clear();
        }
    }
    if !output_buffer.is_empty() {
        write_output(&mut output_writer, &output_buffer)?;
    }
    finish_output(output_writer)
}

/// Processes a batch of raw record lines in parallel on `thread_pool`, returning one contiguous byte buffer per Rayon
/// chunk in exact record order.
fn compute_output_chunks_for_batch(
    thread_pool: &rayon::ThreadPool,
    batch: &RawRecordBatch,
    vcf_path_or_url: &str,
    number_of_samples: usize,
    only_known_motifs: bool,
) -> Result<Vec<Vec<u8>>, String> {
    if batch.lines.is_empty() {
        return Ok(Vec::new());
    }
    let number_of_threads = thread_pool.current_num_threads().max(1);
    let target_chunks = number_of_threads * 4;
    let chunk_size = batch.lines.len().div_ceil(target_chunks).max(1);

    let chunk_results: Vec<Result<Vec<u8>, String>> = thread_pool.install(|| {
        batch
            .lines
            .par_chunks(chunk_size)
            .map_init(RecordProcessingScratch::default, |scratch, chunk| {
                let mut output = Vec::new();
                for &(line_number, start, end) in chunk {
                    append_rows_of_record_line(
                        &batch.bytes[start..end],
                        line_number,
                        vcf_path_or_url,
                        number_of_samples,
                        only_known_motifs,
                        scratch,
                        &mut output,
                    )?;
                }
                Ok(output)
            })
            .collect()
    });

    let mut output_chunks = Vec::with_capacity(chunk_results.len());
    for chunk_result in chunk_results {
        let chunk_bytes = chunk_result?;
        if !chunk_bytes.is_empty() {
            output_chunks.push(chunk_bytes);
        }
    }
    Ok(output_chunks)
}

/// 3-stage concurrent pipeline for `--threads > 1`:
/// 1. Reader thread reads raw lines (using parallel BGZF decompression when applicable) into recycled batch buffers.
/// 2. Coordinator dispatches each batch across `thread_pool` with per-worker scratch reuse.
/// 3. Writer thread writes & compresses (using parallel gzip when `--output *.gz`) completed batches in record order.
fn write_output_table_pipelined(
    mut vcf_reader: Box<dyn BufRead + Send>,
    vcf_path_or_url: &str,
    thread_pool: Arc<rayon::ThreadPool>,
    only_known_motifs: bool,
    mut output_writer: BufWriter<OutputDestination>,
) -> Result<(), String> {
    let (number_of_samples, header_line_number) =
        read_and_write_header(&mut *vcf_reader, vcf_path_or_url, &mut output_writer)?;

    let (raw_batch_tx, raw_batch_rx) = mpsc::sync_channel::<Result<RawRecordBatch, String>>(PIPELINE_CHANNEL_CAPACITY);
    let (recycle_tx, recycle_rx) = mpsc::sync_channel::<RawRecordBatch>(PIPELINE_CHANNEL_CAPACITY + 2);
    let (output_batch_tx, output_batch_rx) = mpsc::sync_channel::<Vec<Vec<u8>>>(PIPELINE_CHANNEL_CAPACITY);

    let vcf_path_owned = vcf_path_or_url.to_string();
    let reader_handle = std::thread::spawn(move || {
        let mut line_number = header_line_number;
        let mut batch = RawRecordBatch::new();
        loop {
            let line_span =
                match read_raw_line_into(&mut *vcf_reader, &mut batch.bytes, line_number + 1, &vcf_path_owned) {
                    Ok(span) => span,
                    Err(error_message) => {
                        let _ = raw_batch_tx.send(Err(error_message));
                        return;
                    }
                };
            let Some((start, end)) = line_span else {
                if !batch.lines.is_empty() {
                    let _ = raw_batch_tx.send(Ok(batch));
                }
                return;
            };
            line_number += 1;
            match is_record_line_after_header(&batch.bytes[start..end], line_number, &vcf_path_owned) {
                Ok(true) => {}
                Ok(false) => {
                    batch.bytes.truncate(start);
                    continue;
                }
                Err(error_message) => {
                    let _ = raw_batch_tx.send(Err(error_message));
                    return;
                }
            }
            batch.lines.push((line_number, start, end));
            if batch.lines.len() >= MAXIMUM_NUMBER_OF_RECORDS_PER_BATCH
                || batch.bytes.len() >= MAXIMUM_NUMBER_OF_INPUT_BYTES_PER_BATCH
            {
                let completed_batch =
                    std::mem::replace(&mut batch, recycle_rx.try_recv().unwrap_or_else(|_| RawRecordBatch::new()));
                batch.clear();
                if raw_batch_tx.send(Ok(completed_batch)).is_err() {
                    return;
                }
            }
        }
    });

    let writer_handle = std::thread::spawn(move || -> Result<(), String> {
        while let Ok(output_chunks) = output_batch_rx.recv() {
            for chunk in output_chunks {
                write_output(&mut output_writer, &chunk)?;
            }
        }
        finish_output(output_writer)
    });

    let mut pipeline_error: Option<String> = None;
    while let Ok(batch_result) = raw_batch_rx.recv() {
        let mut batch = match batch_result {
            Ok(batch) => batch,
            Err(error_message) => {
                pipeline_error = Some(error_message);
                break;
            }
        };
        let output_chunks = match compute_output_chunks_for_batch(
            &thread_pool,
            &batch,
            vcf_path_or_url,
            number_of_samples,
            only_known_motifs,
        ) {
            Ok(chunks) => chunks,
            Err(error_message) => {
                pipeline_error = Some(error_message);
                break;
            }
        };
        batch.clear();
        let _ = recycle_tx.try_send(batch);
        if !output_chunks.is_empty() && output_batch_tx.send(output_chunks).is_err() {
            // Writer exited early after a write error (a broken pipe exits the process from the writer thread)
            break;
        }
    }

    // Signal both background threads to wind down cleanly before joining
    drop(raw_batch_rx);
    drop(recycle_tx);
    drop(output_batch_tx);

    let reader_result = reader_handle.join();
    let writer_result = writer_handle.join().unwrap_or_else(|_| Err("writer thread panicked".into()));

    if let Some(error_message) = pipeline_error {
        return Err(error_message);
    }
    // A reader thread that panicked closed its channel as if the VCF had ended, so the table is incomplete
    reader_result.map_err(|_| "reader thread panicked".to_string())?;
    writer_result
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;

    /// Gives its text, then panics instead of reporting the end, like a decompressor with a bug.
    struct ReaderThatPanicsAtTheEnd(&'static [u8]);

    impl Read for ReaderThatPanicsAtTheEnd {
        fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
            if self.0.is_empty() {
                panic!("the reader failed");
            }
            self.0.read(buffer)
        }
    }

    #[test]
    fn a_panic_in_the_thread_reading_the_vcf_is_an_error_with_several_threads() {
        let vcf_text = b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
                         chr1\t100\t.\tACAGCAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t0/0\n";
        let output_path = std::env::temp_dir().join(format!("strict_lps_reader_panic_test_{}.tsv", std::process::id()));
        let result = write_output_table_pipelined(
            Box::new(io::BufReader::new(ReaderThatPanicsAtTheEnd(vcf_text))),
            "test.vcf",
            Arc::new(rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap()),
            false,
            BufWriter::new(OutputDestination::open(Some(&output_path)).unwrap()),
        );
        std::fs::remove_file(&output_path).unwrap();
        assert_eq!(result, Err("reader thread panicked".to_string()));
    }
}
