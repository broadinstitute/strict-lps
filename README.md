# strict-lps

[![Release binaries](https://github.com/broadinstitute/strict-lps/actions/workflows/release.yml/badge.svg)](https://github.com/broadinstitute/strict-lps/actions/workflows/release.yml)
[![Docker Build](https://github.com/broadinstitute/strict-lps/actions/workflows/docker.yml/badge.svg)](https://github.com/broadinstitute/strict-lps/actions/workflows/docker.yml)

Latest docker images:

```
strict-lps only:
   weisburd/strict-lps@sha256:16c228349ac7526a0c402fc73778c61722b01dc157fba591241eb68e9b7a4fdf
strict-lps + TRGT + str-analysis scripts:
   weisburd/str-analysis-with-trgt@sha256:ade07f1b503829e1aa312bff09a79e6249ff767ca1da1d77d173f2b850c06f63
```

`strict-lps` reads a [TRGT](https://github.com/PacificBiosciences/trgt) VCF and outputs the **strict longest pure segment (LPS)** for each motif within each allele in each
sample. It defines the LPS as the maximum number of uninterrupted repeats of the motif, starting anywhere in the allele. Its output is a TSV table in the same format as
[TRGT-LPS](https://github.com/PacificBiosciences/trgt-lps) 0.11.0, but unlike TRGT-LPS it never joins repeat runs across an interruption (see [below](#differences-from-trgt-lps-v0110)).

Besides computing the LPS for each motif listed in the `INFO/MOTIFS` field of the input VCF, it also reports the LPS counts of novel motifs that span at least 3 repeats and at least 9bp anywhere in the allele, restricted to lengths near the catalog motif lengths or integer multiples of them (see [below](#discovery-of-additional-novel-motifs)). This additional motif discovery can be disabled by specifying `--only-known-motifs`.

For easier testing, `strict-lps` also allows a literal DNA sequence to be specified on the command-line instead of a VCF path.

## Installation

With [Rust](https://www.rust-lang.org/tools/install) 1.87 or later installed:

```
cargo install --git https://github.com/broadinstitute/strict-lps
```

Prebuilt binaries for Linux (x86_64) and macOS are also available on the [Releases page](https://github.com/broadinstitute/strict-lps/releases/latest).

## Usage

```
strict-lps [--threads N] [--only-known-motifs] [--output lps.tsv.gz] <TRGT_VCF>
strict-lps <SEQUENCE>
```

- `<TRGT_VCF>`: a VCF from TRGT 1.0 or later, uncompressed, gzipped or bgzipped: a local
  path, a pipe such as `<(bcftools view ...)`, or a `gs://` or `s3://` URL (see [Cloud storage](#cloud-storage)).
- `<SEQUENCE>`: an argument that isn't an existing file or a URL is read as a sequence of A, C, G and T (lowercase or
  uppercase). Anything else is an error.
- `--threads N`: number of threads (default 1). 
- `--only-known-motifs`: only report the LPS of motifs listed in the `INFO/MOTIFS` field of the input VCF, like TRGT-LPS, and skip the search for other novel motifs.
- `--output FILE`: write the output to this file instead of to stdout. If the filename ends in .gz, the output will be gzip-compressed.

### Cloud storage

An input VCF path that starts with `gs://` or `s3://` is streamed directly from the cloud, using credentials as follows:

- Public buckets can be read without credentials by setting `GOOGLE_SKIP_SIGNATURE=true` or `AWS_SKIP_SIGNATURE=true`.
- `gs://`: the key file named by `GOOGLE_SERVICE_ACCOUNT`, else the file named by `GOOGLE_APPLICATION_CREDENTIALS` or
  written by `gcloud auth application-default login`, else the service account of a Google Cloud machine.
- `s3://`: `AWS_ACCESS_KEY_ID` and `AWS_SECRET_ACCESS_KEY` (plus `AWS_SESSION_TOKEN` if needed), else the role of an
  AWS machine or container. Profiles in `~/.aws` aren't read; run `eval "$(aws configure export-credentials --format
  env)"` to export a profile's keys. The bucket's region is looked up automatically.

## Output

A tab-separated table printed to stdout or written to the `--output` file. It contains columns `trid` (from `INFO/TRID`), `motif`, and one column per sample. There is 
one row per motif, first for motifs listed in `INFO/MOTIFS`, followed by any novel motif(s) discovered within the allele sequence, sorted by
motif length and then alphabetically. A record in which no sample has a called allele yields no output rows.

A sample's value lists the LPS of each allele in GT order, separated by commas, with `.` for a missing allele. Some examples:
`13,16` for a diploid genotype, `5` for a haploid one, `3,.` for `1/.` and `.,.` for `./.`.

This more detailed example shows the rows produced by one input record from [`tests/data/small_trgt.vcf`](tests/data/small_trgt.vcf):

```
trid           motif   S1     S2     S3     S4
VC:1:300-357   CCCTT   4,10   2,2    10,.   .
VC:1:300-357   ACGT    1,1    0,0    1,.    .
VC:1:300-357   TCCC    4,1    1,1    1,.    .
VC:1:300-357   CCAGGG  1,0    3,3    0,.    .
```

CCCTT and ACGT are the catalog motifs; TCCC and CCAGGG were discovered (within the allowed motif-length window of CCCTT/ACGT; a 12-base `A` homopolymer in S2's allele is ignored because 1bp is outside the allowed lengths). 

If the input is a literal DNA sequence, the output is a single line. For example:

```
$ strict-lps TTCAGCAGCAGCAGCAGTT
CAG x 5
$ strict-lps ACGTACGTTGCA
no repeat found
```

## How values are computed

### Alleles

In a VCF row, `strict-lps` parses the REF and ALT alleles, as well as the `GT` genotype field for each sample.
Alleles not present in any sample are skipped. 

### Catalog motifs

A motif's value is its strict LPS in the allele, or 0 if the motif doesn't occur. Overlapping occurrences are
all considered, so motifs that overlap themselves are counted correctly. For example, in `ATATATATAATATAATATA`, the ATATA copies at
positions 4, 9 and 14 form a run of 3.

### Discovery of additional novel motifs

For each motif length allowed at the locus, `strict-lps` finds every run of consecutive exact copies in each allele that can't be extended by another copy on either side, with no interruptions allowed, much like [colab-repeat-finder](https://github.com/broadinstitute/colab-repeat-finder)'s `perfect_repeat_finder.py`. It reports the motif of every run that:

- includes at least 3 uninterrupted repeats of the motif and spans at least 9 bases,
- has a motif that isn't itself a repeat of a shorter unit (like AAAA or ATAT),
- has a motif that isn't a rotation of a catalog motif (so the catalog motif's own runs, such as AAG or AGA at an AAG locus, aren't reported again),
- has an allowed motif length: for each catalog motif of length $L$, lengths within $L \pm T(L)$, where

  | Catalog motif length $L$ | Allowed difference $T(L)$ |
  | --- | --- |
  | $\le 4$ bp | $0$ |
  | $5\text{–}9$ bp | $1$ |
  | $10\text{–}17$ bp | $2$ |
  | $\ge 18$ bp | $\min(20, \max(3, \lfloor(L + 5) / 10\rfloor))$ |

  and, when $L \ge 2$, the exact multiples $2L, 3L, \dots$ (for example, a 3bp catalog motif allows 3bp, 6bp, 9bp, …; a 1bp homopolymer catalog motif allows only 1bp).

Runs may overlap each other and copies of the catalog motifs, and all of them are reported. For example:
- with MOTIFS=AAG, the allele `(AAG)6(AAGAGG)10(AAG)3` yields `GAAGAG` with an LPS of 10 (the run starts at the G before the first AAGAGG);
- with MOTIFS=CCCTT, the allele `(CCCTT)5(CCCCTT)6(CCCTT)3` yields `CCCTTC` with an LPS of 7;
- with MOTIFS=GGT, the allele `(CAACAACAACCG)3` yields both `CAA` with an LPS of 3 and `CAACAACAACCG` with an LPS of 3.

Each motif is reported in the rotation in which its run starts. Within a record, only the first rotation found of each motif gets a row, searching alleles in VCF order, so AT and TA never both get rows for the same locus.

In literal sequence mode (`strict-lps <SEQUENCE>`), there are no catalog motifs, so all motif lengths up to one-third of the sequence length are searched, and the run covering the most bases is printed (ties go to the shorter motif, then to the leftmost run).

An output row is generated for each qualifying motif found in any of the allele sequences genotyped in at least one sample. A discovered motif's value in an allele is its strict LPS, computed like a catalog motif's. The 3-copy and 9-base thresholds only apply to motif discovery, and not to the LPS values subsequently computed for individual samples, so a value can be 0, 1 or 2. 

## Performance

Records are processed in batches, so memory use doesn't grow with the size of the VCF.

## Differences from TRGT-LPS v0.11.0

Although the source code of [TRGT-LPS](https://github.com/PacificBiosciences/trgt-lps) isn't public, running it on edited VCF records showed that it:

- **Joins runs across interruptions**, and at long motifs across single substitutions. For example, `CCCTT x25, CCTT, CCCTT x25`
  is counted as 50xCCCTT by TRGT-LPS and 25xCCCTT by `strict-lps`.  
- **Includes the VCF allele's padding base**, which can add an extra copy.
- **Reports only the catalog motifs**, like `strict-lps --only-known-motifs`.

## Differences from calculateLPS.py

The code in 
[`calculateLPS.py`](https://github.com/ZuchnerLab/AoU_TRs_PLVI_Manuscript/blob/main/scripts/calculateLPS.py)
(`_find_top_lps_for_allele`) which was published as part of [[Danzi et al. 2025](https://www.biorxiv.org/content/10.1101/2025.01.06.631535v3)] and used to process the TRGT calls in the AoU phase1 and phase2 long-read datasets:

- **Reports only one motif per allele**: in most cases, it reports the LPS of the motif with the longest stretch of repeats in an allele, not necessarily of the catalog motif. In contrast, `strict-lps` reports the LPS for every catalog motif as well as any novel motifs.
- **Reports length in bases**: outputs the length in bases, while `strict-lps` outputs the number of repeats.
- **Finds runs with leftmost, non-overlapping regular expression matches**: this can miss a copy of a motif that overlaps itself. For example, in `ATATATATAATATAATATA` it finds 2 consecutive ATATA copies instead of 3.

## Tests

```
cargo test
```

Unit tests compare the strict count, the repeat-unit discovery and the search for the longest repeat with brute-force versions; integration tests run the
program on the VCFs in `tests/data`.

## License

MIT (see [LICENSE](LICENSE)).
