DuckVEP and vep-rs on HG002
================

One sites-only HG002 v4.2.1 GRCh38 genome, split to one ALT allele per
record, annotated with Ensembl 116 transcripts by both tools. DuckVEP
writes its rich typed relation to Parquet; vep-rs 1.1.0 (`avx2`) writes
VEP tab text. The tools are compared as
`(allele, transcript, sorted consequence terms)` on the transcripts both
emit, and executable Ensembl VEP adjudicates every tuple where they
differ.

|                                                                                       |    DuckVEP | vep-rs 1.1.0 (`avx2`) |
|---------------------------------------------------------------------------------------|-----------:|----------------------:|
| In-DB compact annotation, one core (47.3M rows)                                       |      3.4 s |                     — |
| In-DB rich annotation, one core (47.3M rows)                                          |      8.2 s |                     — |
| Compact Parquet export, one core (47.3M rows)                                         |     16.0 s |                     — |
| Cold end-to-end wall time, one core (DuckVEP: rich joined Parquet; vep-rs: plain TSV) |     33.7 s |                23.2 s |
| Median CPU time (cold end-to-end)                                                     |     33.7 s |                23.2 s |
| Median peak memory (cold end-to-end)                                                  |   2.63 GiB |              0.82 GiB |
| Output rows                                                                           | 47,278,065 |            36,258,238 |
| Transcripts in output                                                                 |    598,993 |               421,878 |
| Tuples on shared transcripts                                                          | 34,148,222 |            34,148,222 |
| Differing tuples where VEP sides with the tool                                        |      1,628 |                     2 |

34,146,592 of 34,148,222 tuples agree (99.995%). Of the 1,630 that
differ, VEP agrees with DuckVEP on 1,628, with vep-rs on 2, and with
neither on 0.

## Paired single-core timings

The 3 cold-process pairs ran one after another on CPU 4, vep-rs first in
each pair. Each timed process includes startup, extension load, model
snapshot restore, VCF read and sort, annotation, and output.

<div class="figure" style="text-align: center">

<img src="figures/veprs-paired-wall-1.png" alt="Bars are medians; dots are the individual processes. Outputs were disk-backed." width="100%" />
<p class="caption">
Bars are medians; dots are the individual processes. Outputs were
disk-backed.
</p>

</div>

## Where the time goes in DuckVEP

A separate probe after the pairs times five complete queries on the
restored model (all producing 47.28M rows). Extension setup and restore
are outside these timers, and the queries are alternatives, not additive
steps. The vertical dashed line marks `vep-rs 1.1.0` median wall time
(23.2 s, 36.26M plain TSV rows): DuckVEP’s in-DB annotation kernel is
6.8x faster (compact) to 2.8x faster (rich), and compact Parquet export
(16.0 s) finishes ahead of `vep-rs` plain TSV while emitting 30% more
rows. Most of the 33.7 s cold rich-Parquet time is SQL string-metadata
joining and Parquet encoding, not consequence classification.

<div class="figure" style="text-align: center">

<img src="figures/veprs-query-stages-1.png" alt="Each point is one separately timed query on 47.28M rows; dashed line is vep-rs 1.1.0 median wall time (36.26M plain TSV rows)." width="100%" />
<p class="caption">
Each point is one separately timed query on 47.28M rows; dashed line is
vep-rs 1.1.0 median wall time (36.26M plain TSV rows).
</p>

</div>

## Memory control: per-contig slicing & file-backed DuckDB

The `2.63 GiB` cold end-to-end RSS above comes from loading the entire
GRCh38 Ensembl 116 database model into RAM at once (`1.3 GiB` across all
chromosomes) plus materializing two whole-genome temp tables (`ev` and
`alleles`, `~0.8 GiB`) and hash-join/Parquet buffers (`~0.5 GiB`).
Because `duckvep_model_load()` accepts ordinary SQL queries, slicing the
model into per-contig `.dvsnap` snapshots (`chr1`: 125 MB, `chr2`: 99
MB, `chr22`: 29 MB), streaming directly from
`read_bcf(..., region := chrom)` on a file-backed DuckDB database
(`SET memory_limit = '512MB'`), and calling `duckvep_model_drop()`
between contigs cuts peak RSS **6×** (to **half of `vep-rs 1.1.0`**)
while still emitting all 47.28M rows (including bgzipped VCF decoding):

| Mode                                                             |       Rows | Wall time |     Peak RSS |
|:-----------------------------------------------------------------|-----------:|----------:|-------------:|
| DuckVEP per-contig, in-DB compact count (incl. bgzip `read_bcf`) | 47,278,065 |   12.67 s | **0.27 GiB** |
| DuckVEP per-contig, compact Parquet (incl. bgzip `read_bcf`)     | 47,278,065 |   24.59 s | **0.35 GiB** |
| DuckVEP per-contig, rich joined Parquet (incl. bgzip `read_bcf`) | 47,278,065 |   36.98 s | **0.43 GiB** |
| DuckVEP whole-genome `:memory:`, rich joined Parquet (baseline)  | 47,278,065 |   33.71 s |     2.63 GiB |
| vep-rs 1.1.0 (`avx2`), plain TSV                                 | 36,258,238 |   23.22 s |     0.82 GiB |

<div class="figure" style="text-align: center">

<img src="figures/veprs-per-contig-rss-1.png" alt="Peak RSS (GiB) across single-core HG002 whole-genome modes (47.28M rows for DuckVEP, 36.26M for vep-rs). Dashed line marks the 512 MB DuckDB memory_limit." width="100%" />
<p class="caption">
Peak RSS (GiB) across single-core HG002 whole-genome modes (47.28M rows
for DuckVEP, 36.26M for vep-rs). Dashed line marks the 512 MB DuckDB
memory_limit.
</p>

</div>

## 4-thread scaling and `preserve_insertion_order = false`

Because every annotated row carries `event_index` (the input ordinal)
and `(seq_region, position)`, disabling DuckDB’s single-writer
insertion-order buffer (`SET preserve_insertion_order = false`) loses no
ordering information while unlocking full 4-thread Parquet writing.
Measured on pinned CPUs `0-3` (HG002 GRCh38, DuckDB 2.0.0 vs
`vep-rs 1.1.0 --fork 4`):

| Workload                                                                                |       Rows | Wall time | Output size |
|:----------------------------------------------------------------------------------------|-----------:|----------:|------------:|
| DuckVEP in-DB compact count                                                             | 47,278,065 |    1.50 s |           — |
| DuckVEP in-DB rich count                                                                | 47,278,065 |    3.50 s |           — |
| DuckVEP compact Parquet (`preserve_insertion_order=false`, Snappy, `PER_THREAD_OUTPUT`) | 47,278,065 |    6.67 s |       70 MB |
| DuckVEP compact Parquet (`preserve_insertion_order=false`, Snappy, single file)         | 47,278,065 |    6.72 s |       70 MB |
| DuckVEP rich joined Parquet (uncompressed)                                              | 47,278,065 |   12.01 s |      374 MB |
| DuckVEP rich joined Parquet (Snappy)                                                    | 47,278,065 |   12.10 s |      136 MB |
| DuckVEP compact Parquet (`preserve_insertion_order=true`, default Snappy)               | 47,278,065 |   14.44 s |       70 MB |
| DuckVEP compact Parquet (`preserve_insertion_order=true`, ZSTD)                         | 47,278,065 |   14.50 s |       46 MB |
| vep-rs 1.1.0 `--fork 4` plain TSV                                                       | 36,261,182 |   11.28 s |      3.9 GB |
| vep-rs 1.1.0 `--fork 4` Parquet                                                         | 36,261,182 |   22.39 s |      133 MB |

<div class="figure" style="text-align: center">

<img src="figures/veprs-four-thread-wall-1.png" alt="4-thread HG002 wall time (CPUs 0-3). Disabling insertion-order buffering cuts DuckVEP compact Parquet from 14.44 s to 6.67 s (3.4x faster than vep-rs 1.1.0 Parquet)." width="100%" />
<p class="caption">
4-thread HG002 wall time (CPUs 0-3). Disabling insertion-order buffering
cuts DuckVEP compact Parquet from 14.44 s to 6.67 s (3.4x faster than
vep-rs 1.1.0 Parquet).
</p>

</div>

## Capabilities and scope

The HG002 timed run above exercises unphased single-variant consequence
classification on GTF transcripts. Outside that common denominator,
DuckVEP and `vep-rs` take different architectural approaches: `vep-rs`
is a standalone drop-in VEP CLI with a built-in plugin catalog over
local files, whereas DuckVEP is an in-database SQL relation and R
package (`Rduckvep`) with phased whole-coding haplotypes, direct VEP
cache reading, DuckDB VFS remote I/O, and arbitrary SQL composition:

| Capability                                                            | DuckVEP 2.0.0                                                                                                                                                      | vep-rs 1.1.0                                                                                      | Ensembl VEP 116 (Perl)                                |
|-----------------------------------------------------------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------------|---------------------------------------------------------------------------------------------------|-------------------------------------------------------|
| HG002 VEP 116 adjudication (34.15M shared tuples)                     | **1,628 / 1,630**                                                                                                                                                  | 2 / 1,630                                                                                         | Oracle                                                |
| Phased whole-coding haplotypes + compound HGVSc/HGVSp + `ejc50` NMD   | **Yes** (`duckvep_haplotypes`, `duckvep_coding_calls`; Mutalyzer-verified)                                                                                         | No (`haplo` not carried)                                                                          | Separate `haplo` tool; no `ejc50` NMD                 |
| Independent-event HGVSc & HGVSp                                       | **Yes** (358,074 / 358,074 exact vs VEP 116)                                                                                                                       | Yes                                                                                               | Yes                                                   |
| RefSeq + RNA-edited transcripts + `--merged` caches                   | **Direct** (`duckvep_vep_cache_transcripts`, single-model `--merged`, no conversion)                                                                               | Converted Ensembl cache                                                                           | Yes                                                   |
| Structural variants & breakends (`DEL`/`DUP`/`INV`/`CNV`/`INS`/`BND`) | **Yes** (typed VCF/DuckHTS builders, breakend fusion SQL & structural HGVS)                                                                                        | Yes                                                                                               | Yes                                                   |
| Regulatory & motif features                                           | **Yes**                                                                                                                                                            | Yes (`--regulatory` / GFF)                                                                        | Yes                                                   |
| Plugins & LOFTEE                                                      | **SQL composition** (`duckvep_lof_sql` + arbitrary SQL joins to ClinVar, AlphaMissense, gnomAD, CADD, SpliceAI, etc.)                                              | Built-in catalog (31+ plugins incl. LoFTEE) + C-ABI                                               | Perl plugins (87 in catalog)                          |
| Execution model, browser/Wasm, remote I/O & output schemas            | **In-DB SQL + R (`Rduckvep`) + DuckDB-Wasm / webR**; DuckDB VFS (`httpfs`, `s3://`, `hf://`, `https://`, secrets); arbitrary Parquet/table schemas; mmap snapshots | Standalone CLI; local files only (refuses URLs & `--database`); fixed-schema Parquet/TSV/VCF/JSON | Standalone Perl CLI; local or tabix URLs / Ensembl DB |

## Agreement

<div class="figure" style="text-align: center">

<img src="figures/veprs-adjudicated-differences-1.png" alt="VEP verdicts on the differing tuples. The count axis is logarithmic." width="100%" />
<p class="caption">
VEP verdicts on the differing tuples. The count axis is logarithmic.
</p>

</div>

On the sites where the tools differ, VEP emits 40,783 tuples. DuckVEP
matches 40,619 and vep-rs matches 37,714. VEP has 162 rows on
transcripts DuckVEP’s database-built model does not hold and 1,434 rows
vep-rs does not emit. DuckVEP emits 0 rows absent from VEP and vep-rs
emits 0.

DuckVEP emits 178,557 transcripts that vep-rs does not, because its
model is built from the Ensembl core database while the vep-rs cache is
built from the GTF by `vep-cache-builder`. Agreement is measured only on
the 420,436 transcripts both emit, and tuples on which the tools agree
were not replayed through VEP.

The two tuples where VEP does not side with DuckVEP have [two-record
witnesses](../test/duckvep/conformance/veprs_residual_witness.vcf):

- **`e284879` on `ENST00000696609`.** A deletion across the UTR and
  start codon leaves an upstream `ATG` before the original CDS suffix.
  DuckVEP emits `start_lost` and `start_retained_variant`; VEP and
  vep-rs emit only `start_lost`.
- **`e391762` on `ENST00001011173`.** Deleting the middle base of a
  terminal `TGA` leaves `TA`, and the next base makes `TAG`. DuckVEP
  calls the stop retained; VEP and vep-rs 1.1.0 call it lost.

[Diagnostic SQL](../test/duckvep/conformance/veprs_residual_witness.sql)
reproduces DuckVEP’s rows from the runner’s snapshot and mappings; load
the extension and set the SQL variable `comparison_dir` first. Direct
VEP reruns reproduce both oracle rows.

<details>
<summary>
Run design and reproduction
</summary>

Render from the repository root with
`Rscript benchmarks/scripts/render_benchmarks.R vep_rs`. The report
reads the newest `benchmarks/data/vep_rs/*_paired` directory, here
6f43ce2_paired, measured at DuckVEP revision 6f43ce2.

vep-rs ran its release binary with `--fork 1`. DuckVEP ran with
`SET threads = 1`, so both used one worker on the pinned core. The
adjudicating VEP uses `--gtf` with the same GTF the vep-rs cache was
built from.
[`run_receipt.tsv`](data/vep_rs/6f43ce2_paired/run_receipt.tsv) records
the executables and their hashes;
[`preparation.receipt.tsv`](data/vep_rs/6f43ce2_paired/preparation.receipt.tsv)
and
[`preparation_outputs.sha256`](data/vep_rs/6f43ce2_paired/preparation_outputs.sha256)
bind the inputs and the prepared snapshot. Paths in them locate the
measurement host’s files.
[`timings.tsv`](data/vep_rs/6f43ce2_paired/timings.tsv),
[`stage_timings.tsv`](data/vep_rs/6f43ce2_paired/stage_timings.tsv) and
[`adjudication.txt`](data/vep_rs/6f43ce2_paired/adjudication.txt) are
the raw outputs this page is drawn from.

To reproduce, set `DUCKVEP_READER_EXT`, `DUCKVEP_MODEL`, `VEP_RS_CACHE`,
`VEP_GTF`, `VEP_FASTA` and `VEP_RS_DIR` as described in the header of
[`benchmark_duckvep_vep_rs.sh`](benchmark_duckvep_vep_rs.sh), set
`BENCH_OUT` to the output filesystem, and run:

``` bash
benchmark_duckvep_vep_rs.sh --vcf INPUT.vcf.gz --work WORKDIR --threads 1 --runs 3 --cpu-affinity CPU \
  | tee adjudication.txt
```

`VEP_RS_CACHE` is the species and release directory that contains
`transcripts/`. The runner rejects a vep-rs run that exits cleanly
without annotation rows. Preparation is reused only when its inputs and
generated files match their recorded hashes.

HGVS, regulatory features and plugins are outside this comparison.

</details>
