//! Runs the strict-lps binary on the fixture VCFs in tests/data and compares its output with the expected tables.

use std::collections::HashSet;
use std::fs;
use std::io::{Read, Write};
use std::path::PathBuf;
use std::process::{Command, Output, Stdio};

fn path_to_test_data_file(file_name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests").join("data").join(file_name)
}

fn run_strict_lps(arguments: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_strict-lps")).args(arguments).output().expect("could not run strict-lps")
}

fn run_strict_lps_and_get_its_output(arguments: &[&str]) -> String {
    let output = run_strict_lps(arguments);
    assert!(output.status.success(), "strict-lps failed: {}", String::from_utf8_lossy(&output.stderr));
    String::from_utf8(output.stdout).expect("the output is not UTF-8")
}

fn read_expected_table() -> String {
    fs::read_to_string(path_to_test_data_file("small_trgt.expected.tsv")).unwrap()
}

/// Returns the (TRID, motif) pairs listed in INFO/MOTIFS of the plain text fixture VCF.
fn read_trid_and_catalog_motif_pairs_from_fixture_vcf() -> HashSet<(String, String)> {
    let vcf_text = fs::read_to_string(path_to_test_data_file("small_trgt.vcf")).unwrap();
    let mut trid_and_catalog_motif_pairs = HashSet::new();
    for line in vcf_text.lines().filter(|line| !line.starts_with('#')) {
        let info_column = line.split('\t').nth(7).unwrap();
        let info_value =
            |key: &str| info_column.split(';').find_map(|entry| entry.strip_prefix(key)).unwrap().to_string();
        let tandem_repeat_id = info_value("TRID=");
        for motif in info_value("MOTIFS=").split(',') {
            trid_and_catalog_motif_pairs.insert((tandem_repeat_id.clone(), motif.to_string()));
        }
    }
    trid_and_catalog_motif_pairs
}

fn is_catalog_row(row: &str, trid_and_catalog_motif_pairs: &HashSet<(String, String)>) -> bool {
    let mut columns = row.split('\t');
    let tandem_repeat_id = columns.next().unwrap().to_string();
    let motif = columns.next().unwrap().to_string();
    trid_and_catalog_motif_pairs.contains(&(tandem_repeat_id, motif))
}

#[test]
fn plain_text_vcf_gives_the_expected_table() {
    let vcf_path = path_to_test_data_file("small_trgt.vcf");
    assert_eq!(run_strict_lps_and_get_its_output(&[vcf_path.to_str().unwrap()]), read_expected_table());
}

#[test]
fn bgzipped_vcf_made_of_several_gzip_members_gives_the_expected_table() {
    let vcf_path = path_to_test_data_file("small_trgt.vcf.gz");
    assert_eq!(run_strict_lps_and_get_its_output(&[vcf_path.to_str().unwrap()]), read_expected_table());
}

#[test]
fn bgzipped_vcf_read_through_a_pipe_gives_the_expected_table() {
    let mut child_process = Command::new(env!("CARGO_BIN_EXE_strict-lps"))
        .arg("/dev/stdin")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("could not run strict-lps");
    // The input and the output are small enough to fit in the pipes' buffers, so writing all the input before reading
    // the output can't block
    child_process
        .stdin
        .take()
        .unwrap()
        .write_all(&fs::read(path_to_test_data_file("small_trgt.vcf.gz")).unwrap())
        .unwrap();
    let output = child_process.wait_with_output().unwrap();
    assert!(output.status.success(), "strict-lps failed: {}", String::from_utf8_lossy(&output.stderr));
    assert_eq!(String::from_utf8(output.stdout).unwrap(), read_expected_table());
}

#[test]
fn several_threads_give_the_same_table() {
    let vcf_path = path_to_test_data_file("small_trgt.vcf.gz");
    assert_eq!(
        run_strict_lps_and_get_its_output(&["--threads", "3", vcf_path.to_str().unwrap()]),
        read_expected_table()
    );
}

#[test]
fn only_known_motifs_gives_the_catalog_rows_of_the_default_table_and_no_discovered_rows() {
    let trid_and_catalog_motif_pairs = read_trid_and_catalog_motif_pairs_from_fixture_vcf();
    for vcf_file_name in ["small_trgt.vcf", "small_trgt.vcf.gz"] {
        let vcf_path = path_to_test_data_file(vcf_file_name);
        let default_table = run_strict_lps_and_get_its_output(&[vcf_path.to_str().unwrap()]);
        let only_known_motifs_table =
            run_strict_lps_and_get_its_output(&["--only-known-motifs", vcf_path.to_str().unwrap()]);

        let mut default_table_lines = default_table.lines();
        let header_line = default_table_lines.next().unwrap();
        let catalog_rows_of_default_table: Vec<&str> =
            default_table_lines.filter(|row| is_catalog_row(row, &trid_and_catalog_motif_pairs)).collect();
        let expected_table = format!("{}\n{}\n", header_line, catalog_rows_of_default_table.join("\n"));
        assert_eq!(only_known_motifs_table, expected_table);

        // The default table has discovered rows, and the --only-known-motifs table has none
        assert!(default_table.lines().skip(1).any(|row| !is_catalog_row(row, &trid_and_catalog_motif_pairs)));
        assert!(only_known_motifs_table.lines().skip(1).all(|row| is_catalog_row(row, &trid_and_catalog_motif_pairs)));
    }
}

#[test]
fn a_record_in_which_no_sample_has_a_called_allele_gets_no_rows_in_either_mode() {
    // In the fixture record 1-250-269-CAG, the samples' genotypes are ./., ., .|. and .
    let vcf_text = fs::read_to_string(path_to_test_data_file("small_trgt.vcf")).unwrap();
    assert!(vcf_text.contains("TRID=1-250-269-CAG;"));
    for vcf_file_name in ["small_trgt.vcf", "small_trgt.vcf.gz"] {
        let vcf_path = path_to_test_data_file(vcf_file_name);
        for arguments in [vec![vcf_path.to_str().unwrap()], vec!["--only-known-motifs", vcf_path.to_str().unwrap()]] {
            let table = run_strict_lps_and_get_its_output(&arguments);
            assert!(!table.lines().any(|row| row.starts_with("1-250-269-CAG\t")), "{:?}:\n{}", arguments, table);
            // The records before and after it still get their rows
            assert!(table.lines().any(|row| row.starts_with("1-200-212-A\t")), "{:?}:\n{}", arguments, table);
            assert!(table.lines().any(|row| row.starts_with("VC:1:300-357\t")), "{:?}:\n{}", arguments, table);
        }
    }
}

#[test]
fn a_diploid_no_call_next_to_called_samples_is_written_as_two_dots_in_either_mode() {
    // In the fixture record 1-100-115-CAG, S3's genotype is ./.
    let vcf_path = path_to_test_data_file("small_trgt.vcf");
    for arguments in [vec![vcf_path.to_str().unwrap()], vec!["--only-known-motifs", vcf_path.to_str().unwrap()]] {
        let table = run_strict_lps_and_get_its_output(&arguments);
        assert!(
            table.lines().any(|row| row == "1-100-115-CAG\tCAG\t5,4\t4,10\t.,.\t10"),
            "{:?}:\n{}",
            arguments,
            table
        );
    }
}

#[test]
fn an_argument_that_is_neither_an_existing_file_nor_a_sequence_is_an_error() {
    for argument in ["/this/path/does/not/exist.vcf", "ACGTNACGT", ""] {
        let output = run_strict_lps(&[argument]);
        assert!(!output.status.success(), "{}", argument);
        assert!(output.stdout.is_empty());
        let error_message = String::from_utf8_lossy(&output.stderr);
        assert!(
            error_message.contains("is neither an existing file nor a sequence of A, C, G and T"),
            "{}",
            error_message
        );
    }
    let error_message = String::from_utf8_lossy(&run_strict_lps(&["ACGTNACGT"]).stderr).into_owned();
    assert!(error_message.contains("(it contains 'N')"), "{}", error_message);
}

#[test]
fn a_sequence_with_a_simple_cag_repeat() {
    assert_eq!(run_strict_lps_and_get_its_output(&["TTCAGCAGCAGCAGCAGTT"]), "CAG x 5\n");
}

#[test]
fn a_sequence_with_two_repeats_reports_the_one_covering_more_bases() {
    // CAG x3 covers 9 bases and AT x6 covers 12
    assert_eq!(run_strict_lps_and_get_its_output(&["CAGCAGCAGCCATATATATATATGG"]), "AT x 6\n");
}

#[test]
fn a_sequence_with_tied_repeats_reports_the_shorter_unit_then_the_leftmost_run() {
    // A x12 and AAG x4 both cover 12 bases
    assert_eq!(run_strict_lps_and_get_its_output(&["AAAAAAAAAAAAGAAGAAGAAG"]), "A x 12\n");
    // CAG x3 and GTA x3 both cover 9 bases
    assert_eq!(run_strict_lps_and_get_its_output(&["CAGCAGCAGTTGTAGTAGTA"]), "CAG x 3\n");
}

#[test]
fn a_lowercase_sequence_is_uppercased() {
    assert_eq!(run_strict_lps_and_get_its_output(&["ttcagcagcagcagcagtt"]), "CAG x 5\n");
}

#[test]
fn a_sequence_without_a_repeat_reports_no_repeat_found() {
    assert_eq!(run_strict_lps_and_get_its_output(&["ACGTACGTTGCA"]), "no repeat found\n");
}

#[test]
fn threads_have_no_effect_on_a_sequence() {
    assert_eq!(run_strict_lps_and_get_its_output(&["--threads", "4", "TTCAGCAGCAGCAGCAGTT"]), "CAG x 5\n");
}

#[test]
fn only_known_motifs_with_a_sequence_and_no_motifs_is_an_error() {
    let output = run_strict_lps(&["--only-known-motifs", "TTCAGCAGCAGCAGCAGTT"]);
    assert!(!output.status.success());
    assert!(output.stdout.is_empty());
    let error_message = String::from_utf8_lossy(&output.stderr);
    assert!(error_message.contains("--only-known-motifs can't be used with a sequence"), "{}", error_message);
}

#[test]
fn a_sequence_with_motifs_reports_each_catalog_motif_then_each_discovered_unit() {
    // (AAG)6 (AAGAGG)10 (AAG)3: the AAG run includes the first AAG of the first AAGAGG, and the GAAGAG run starts at
    // the G before the first AAGAGG
    let sequence = ["AAG".repeat(6), "AAGAGG".repeat(10), "AAG".repeat(3)].concat();
    assert_eq!(run_strict_lps_and_get_its_output(&["--motifs", "AAG", &sequence]), "AAG x 7\nGAAGAG x 10\n");
    assert_eq!(
        run_strict_lps_and_get_its_output(&["--motifs", "aag,CCG", &sequence]),
        "AAG x 7\nCCG x 0\nGAAGAG x 10\n"
    );
    assert_eq!(
        run_strict_lps_and_get_its_output(&["--only-known-motifs", "--motifs", "AAG,CCG", &sequence]),
        "AAG x 7\nCCG x 0\n"
    );
}

#[test]
fn motifs_that_are_not_sequences_and_motifs_with_a_vcf_are_errors() {
    let vcf_path = path_to_test_data_file("small_trgt.vcf");
    for (arguments, expected_error_message) in [
        (["--motifs", "AAG,", "AAGAAGAAG"], "--motifs: '' isn't a sequence of A, C, G and T"),
        (["--motifs", "AAN", "AAGAAGAAG"], "--motifs: 'AAN' isn't a sequence of A, C, G and T"),
        (["--motifs", "AAG", vcf_path.to_str().unwrap()], "--motifs can only be used with a sequence"),
    ] {
        let output = run_strict_lps(&arguments);
        assert!(!output.status.success());
        assert!(output.stdout.is_empty());
        let error_message = String::from_utf8_lossy(&output.stderr);
        assert!(error_message.contains(expected_error_message), "{}", error_message);
    }
}

#[test]
fn a_genotype_that_refers_to_a_missing_allele_is_an_error_that_names_the_line() {
    let vcf_text = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
                    chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t0/1\n";
    let vcf_path = std::env::temp_dir().join(format!("strict_lps_test_{}.vcf", std::process::id()));
    fs::write(&vcf_path, vcf_text).unwrap();
    let output = run_strict_lps(&[vcf_path.to_str().unwrap()]);
    fs::remove_file(&vcf_path).unwrap();
    assert!(!output.status.success());
    let error_message = String::from_utf8_lossy(&output.stderr);
    assert!(error_message.contains("line 2") && error_message.contains("allele 1"), "{}", error_message);
}

fn path_in_temporary_directory(file_name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("strict_lps_command_line_test_{}_{}", std::process::id(), file_name))
}

#[test]
fn output_to_a_tsv_file_gives_the_expected_table_and_nothing_on_stdout() {
    let vcf_path = path_to_test_data_file("small_trgt.vcf.gz");
    let output_path = path_in_temporary_directory("output.tsv");
    let output = run_strict_lps(&["--output", output_path.to_str().unwrap(), vcf_path.to_str().unwrap()]);
    let table = fs::read_to_string(&output_path).unwrap();
    fs::remove_file(&output_path).unwrap();
    assert!(output.status.success(), "strict-lps failed: {}", String::from_utf8_lossy(&output.stderr));
    assert!(output.stdout.is_empty());
    assert_eq!(table, read_expected_table());
}

#[test]
fn output_to_a_tsv_gz_file_gives_the_expected_table_gzipped() {
    let vcf_path = path_to_test_data_file("small_trgt.vcf");
    let output_path = path_in_temporary_directory("output.tsv.gz");
    let output = run_strict_lps(&["--output", output_path.to_str().unwrap(), vcf_path.to_str().unwrap()]);
    let compressed_table = fs::read(&output_path).unwrap();
    fs::remove_file(&output_path).unwrap();
    assert!(output.status.success(), "strict-lps failed: {}", String::from_utf8_lossy(&output.stderr));
    let mut table = String::new();
    flate2::read::MultiGzDecoder::new(&compressed_table[..]).read_to_string(&mut table).unwrap();
    assert_eq!(table, read_expected_table());
}

#[test]
fn output_to_a_file_works_for_a_sequence() {
    let output_path = path_in_temporary_directory("sequence_output.tsv");
    let output = run_strict_lps(&["--output", output_path.to_str().unwrap(), "TTCAGCAGCAGCAGCAGTT"]);
    let text = fs::read_to_string(&output_path).unwrap();
    fs::remove_file(&output_path).unwrap();
    assert!(output.status.success(), "strict-lps failed: {}", String::from_utf8_lossy(&output.stderr));
    assert_eq!(text, "CAG x 5\n");
}

#[test]
fn an_error_after_the_output_file_was_created_deletes_it() {
    // The header line is written before the record with the bad genotype is reached
    let vcf_path = path_in_temporary_directory("bad_genotype.vcf");
    fs::write(
        &vcf_path,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t0/1\n",
    )
    .unwrap();
    let output_path = path_in_temporary_directory("partial_output.tsv");
    let output = run_strict_lps(&["--output", output_path.to_str().unwrap(), vcf_path.to_str().unwrap()]);
    fs::remove_file(&vcf_path).unwrap();
    assert!(!output.status.success());
    assert!(!output_path.exists(), "the partial output file was left behind");
}

#[cfg(unix)]
#[test]
fn an_error_after_writing_through_a_symlink_leaves_the_symlink_in_place() {
    let vcf_path = path_in_temporary_directory("bad_genotype_for_symlink.vcf");
    fs::write(
        &vcf_path,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t0/1\n",
    )
    .unwrap();
    let symlink_target_path = path_in_temporary_directory("symlink_target.tsv");
    let symlink_path = path_in_temporary_directory("output_symlink.tsv");
    fs::write(&symlink_target_path, "").unwrap();
    std::os::unix::fs::symlink(&symlink_target_path, &symlink_path).unwrap();
    let output = run_strict_lps(&["--output", symlink_path.to_str().unwrap(), vcf_path.to_str().unwrap()]);
    let symlink_is_still_there = fs::symlink_metadata(&symlink_path).is_ok();
    fs::remove_file(&vcf_path).unwrap();
    let _ = fs::remove_file(&symlink_path);
    fs::remove_file(&symlink_target_path).unwrap();
    assert!(!output.status.success());
    assert!(symlink_is_still_there, "the failed run deleted the symlink named by --output");
}

#[cfg(unix)]
#[test]
fn a_vcf_that_cannot_be_opened_leaves_an_existing_output_file_untouched() {
    use std::os::unix::fs::PermissionsExt;
    let output_path = path_in_temporary_directory("existing_output.tsv");
    fs::write(&output_path, "earlier results\n").unwrap();
    // The file exists, so it is treated as a VCF, but without read permission it can't be opened
    let unreadable_vcf_path = path_in_temporary_directory("unreadable.vcf");
    fs::copy(path_to_test_data_file("small_trgt.vcf"), &unreadable_vcf_path).unwrap();
    fs::set_permissions(&unreadable_vcf_path, fs::Permissions::from_mode(0o000)).unwrap();
    let output = run_strict_lps(&["--output", output_path.to_str().unwrap(), unreadable_vcf_path.to_str().unwrap()]);
    let text = fs::read_to_string(&output_path).unwrap();
    fs::remove_file(&output_path).unwrap();
    fs::remove_file(&unreadable_vcf_path).unwrap();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("could not open"));
    assert_eq!(text, "earlier results\n");
}

#[test]
fn an_output_path_that_names_the_input_vcf_is_an_error_and_leaves_the_input_intact() {
    let vcf_path = path_in_temporary_directory("input_and_output.vcf");
    fs::copy(path_to_test_data_file("small_trgt.vcf"), &vcf_path).unwrap();
    // The output path names the same file through a different spelling of its path
    let output_path = vcf_path.parent().unwrap().join(".").join(vcf_path.file_name().unwrap());
    let output = run_strict_lps(&["--output", output_path.to_str().unwrap(), vcf_path.to_str().unwrap()]);
    let vcf_text_after_the_run = fs::read_to_string(&vcf_path).unwrap();
    fs::remove_file(&vcf_path).unwrap();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("is the input VCF"));
    assert_eq!(vcf_text_after_the_run, fs::read_to_string(path_to_test_data_file("small_trgt.vcf")).unwrap());
}

#[test]
fn a_cloud_storage_url_without_a_file_path_is_an_error() {
    for url in ["gs://bucket", "s3://bucket/"] {
        let output = run_strict_lps(&[url]);
        assert!(!output.status.success(), "{}", url);
        let error_message = String::from_utf8_lossy(&output.stderr);
        assert!(error_message.contains("<bucket>/<path of the file>"), "{}", error_message);
    }
}

#[test]
fn zero_threads_is_rejected() {
    let vcf_path = path_to_test_data_file("small_trgt.vcf");
    assert!(!run_strict_lps(&["--threads", "0", vcf_path.to_str().unwrap()]).status.success());
}
