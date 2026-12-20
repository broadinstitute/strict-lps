# strict-lps

[![Release binaries](https://github.com/broadinstitute/strict-lps/actions/workflows/release.yml/badge.svg)](https://github.com/broadinstitute/strict-lps/actions/workflows/release.yml)
[![Docker Build](https://github.com/broadinstitute/strict-lps/actions/workflows/docker.yml/badge.svg)](https://github.com/broadinstitute/strict-lps/actions/workflows/docker.yml)

Latest docker images:

```
strict-lps only:
   weisburd/strict-lps@sha256:20d1967ff066b8e6ea729c1bf848a99f9a4125a4202505e607263a80955236b8
strict-lps + TRGT + str-analysis scripts:
   weisburd/str-analysis-with-trgt@sha256:b452725907bd13a3bedc872b64a6fdc02f60473fbd55b3ee19c50ef0d05ac102
```

`strict-lps` reads a [TRGT](https://github.com/PacificBiosciences/trgt) VCF and reports, for each repeat motif in each
allele, its **strict longest pure segment (LPS)**: the largest number of back-to-back copies of the motif, with no
interruptions, anywhere in the allele. Its output has the same format as
[TRGT-LPS](https://github.com/PacificBiosciences/trgt-lps) 0.11.0, but unlike TRGT-LPS it never joins runs across an
interruption (see [below](#differences-from-trgt-lps-v0110)).

Besides the motifs listed in the VCF's `INFO/MOTIFS` field, it also looks for other repeat motifs in each allele whose
length is close to, or a multiple of, a catalog motif's length (see [below](#discovery-of-additional-novel-motifs)).
Use `--only-known-motifs` to turn this off.

You can also give it a DNA sequence instead of a VCF to quickly see its longest repeat, or, with `--motifs`, what it
would report for a VCF record whose only allele is that sequence.

## Installation

With [Rust](https://www.rust-lang.org/tools/install) 1.87 or later installed:

```
cargo install --git https://github.com/broadinstitute/strict-lps
```

Prebuilt binaries for Linux (x86_64) and macOS are also available on the [Releases page](https://github.com/broadinstitute/strict-lps/releases/latest).

## Usage

```
strict-lps [--threads N] [--only-known-motifs] [--output lps.tsv.gz] <TRGT_VCF>
strict-lps [--motifs MOTIF1,MOTIF2,... [--only-known-motifs]] <SEQUENCE>
```

- `<TRGT_VCF>`: a VCF from TRGT 1.0 or later, plain text, gzipped or bgzipped. It can be a local file, a pipe such as
  `<(bcftools view ...)`, or a `gs://` or `s3://` URL.
- `<SEQUENCE>`: a DNA sequence of A, C, G and T.
- `--threads N`: number of threads to use (default 1).
- `--only-known-motifs`: only report the motifs in `INFO/MOTIFS` (or `--motifs`), like TRGT-LPS.
- `--motifs MOTIF1,MOTIF2,...`: with a sequence, the catalog motifs, comma-separated like `INFO/MOTIFS`.
- `--output FILE`: write the table to this file instead of stdout. A name ending in `.gz` gets gzipped output.

### Cloud storage

`gs://` and `s3://` VCFs are streamed directly, using your usual credentials:

- `gs://`: a service account key file named by `GOOGLE_SERVICE_ACCOUNT` or `GOOGLE_APPLICATION_CREDENTIALS`,
  `gcloud auth application-default login`, or the service account of a Google Cloud machine.
- `s3://`: `AWS_ACCESS_KEY_ID` and `AWS_SECRET_ACCESS_KEY` (plus `AWS_SESSION_TOKEN` if needed), or the role of an AWS
  machine. Profiles in `~/.aws` aren't read, but `eval "$(aws configure export-credentials --format env)"` exports a
  profile's keys.
- Public buckets: set `GOOGLE_SKIP_SIGNATURE=true` or `AWS_SKIP_SIGNATURE=true` to read them without credentials.

## Output

A tab-separated table with the columns `trid` (from `INFO/TRID`), `motif`, and one column per sample. Each locus gets
one row per catalog motif, in `INFO/MOTIFS` order, followed by one row per discovered motif, sorted by length and then
alphabetically.

A sample's value lists the LPS of each of its alleles in genotype order, separated by commas, with `.` for a missing
allele: for example `13,16` for a diploid call, `5` for a haploid one and `.,.` for `./.`.

Here are the rows for one record of [`tests/data/small_trgt.vcf`](tests/data/small_trgt.vcf). CCCTT and ACGT are its
catalog motifs, and TCCC and CCAGGG were discovered in its alleles:

```
trid           motif   S1     S2     S3     S4
VC:1:300-357   CCCTT   4,10   2,2    10,.   .
VC:1:300-357   ACGT    1,1    0,0    1,.    .
VC:1:300-357   TCCC    4,1    1,1    1,.    .
VC:1:300-357   CCAGGG  1,0    3,3    0,.    .
```

Given a DNA sequence, `strict-lps` searches it for repeats of any length and prints the one that covers the most bases:

```
$ strict-lps TTCAGCAGCAGCAGCAGTT
CAG x 5
$ strict-lps ACGTACGTTGCA
no repeat found
```

With `--motifs`, it instead prints the LPS of each of those motifs, followed by the LPS of each motif discovered in the
sequence, matching the rows of a VCF record whose only allele is that sequence. For example, for
`(AAG)6(AAGAGG)10(AAG)3`:

```
$ strict-lps --motifs AAG AAGAAGAAGAAGAAGAAGAAGAGGAAGAGGAAGAGGAAGAGGAAGAGGAAGAGGAAGAGGAAGAGGAAGAGGAAGAGGAAGAAGAAG
AAG x 7
GAAGAG x 10
```

## How values are computed

### LPS

A motif's LPS in an allele is the largest number of back-to-back copies of the motif, with no interruptions, starting
anywhere in the allele, or 0 if the motif isn't present at all. 

### Discovery of additional novel motifs

In each allele, `strict-lps` finds every uninterrupted run of a repeat that has at least 3 copies and spans at least
9 bp, much like [colab-repeat-finder](https://github.com/broadinstitute/colab-repeat-finder)'s `perfect_repeat_finder.py`. It reports the motif if its length follows the rules in the table below, and if it isn't a rotation of a catalog motif (like AGA at an AAG locus) or a repeat of a shorter motif (like ATAT).

For each catalog motif of length $L$, the allowed lengths are those within $L \pm T(L)$, plus the exact multiples $2L$,
$3L$, … when $L \ge 2$:

| Catalog motif length $L$ | Allowed difference $T(L)$ |
| --- | --- |
| up to 4 bp | 0 |
| 5–9 bp | 1 |
| 10–17 bp | 2 |
| 18 bp or more | $\lfloor (L + 5) / 10 \rfloor$, but at least 3 and at most 20 |

For example, at a locus with MOTIFS=AAG, the allele `(AAG)6(AAGAGG)10(AAG)3` yields the 6 bp motif `GAAGAG` (its run
starts at the G before the first AAGAGG) with an LPS of 10.

Each discovered motif gets one row per locus, and its value in each allele is its LPS, computed the same way as for a
catalog motif. The 3-copy and 9 bp thresholds only decide which motifs get a row, so a sample's value can be 0, 1 or 2.

## Performance

Records are processed in batches, so memory use doesn't grow with the size of the VCF.

## Differences from TRGT-LPS v0.11.0

The source code of [TRGT-LPS](https://github.com/PacificBiosciences/trgt-lps) isn't public, but running it on edited
VCF records shows that it:

- **Joins runs across interruptions**, and for long motifs across single substitutions. For example,
  `CCCTT x25, CCTT, CCCTT x25` counts as 50 copies of CCCTT in TRGT-LPS and 25 in `strict-lps`.
- **Includes the VCF allele's padding base**, which can add an extra copy.
- **Reports only the catalog motifs**, like `strict-lps --only-known-motifs`.

## Differences from calculateLPS.py

[`calculateLPS.py`](https://github.com/ZuchnerLab/AoU_TRs_PLVI_Manuscript/blob/main/scripts/calculateLPS.py) (`_find_top_lps_for_allele`) was published with [Danzi et al. 2025](https://www.biorxiv.org/content/10.1101/2025.01.06.631535v3) and used to process the TRGT calls in the AoU phase 1 and phase 2 long-read datasets. Compared with `strict-lps`, it:

- **Reports one motif per allele**: usually the one with the longest run, which isn't necessarily the catalog motif.
  `strict-lps` reports every catalog motif plus any discovered motifs.
- **Reports lengths in bases** instead of numbers of copies.
- **Can miss copies of motifs that overlap themselves**, because it finds runs with leftmost, non-overlapping regular
  expression matches. For example, in `ATATATATAATATAATATA` it finds 2 consecutive ATATA copies instead of 3.

## Tests

```
cargo test
```

The unit tests check the LPS counting and the motif discovery against brute-force versions, and the integration tests
run the program on the VCFs in `tests/data`.

## License

MIT (see [LICENSE](LICENSE)).
