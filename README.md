
<!-- README.md is generated from README.Rmd using duckknit. Please edit that file. -->

# DuckVEP

<img src="r/Rduckvep/man/figures/logo.svg" align="right" height="139" alt="DuckVEP hex sticker" />

[![Extension CI](https://github.com/RGenomicsETL/DuckVEP/actions/workflows/MainDistributionPipeline.yml/badge.svg)](https://github.com/RGenomicsETL/DuckVEP/actions/workflows/MainDistributionPipeline.yml)
[![Site](https://github.com/RGenomicsETL/DuckVEP/actions/workflows/pages.yml/badge.svg)](https://rgenomicsetl.github.io/DuckVEP/)

**Variant effect prediction as a SQL relation inside DuckDB.** Load an Ensembl, RefSeq, or `--merged` transcript model once; consequence classification, HGVSc/HGVSp, phased whole-coding haplotypes, and LOFTEE become ordinary tables you join directly against VCFs, ClinVar, AlphaMissense, or population frequencies, with no intermediate files and no Perl plugin glue. Checked against executable Ensembl VEP 116.3.

[Install](#install) · [Capabilities](#capabilities) · [Benchmarks](#speed) · [Conformance](#conformance) · [Try it](#try-it) · [Functions](docs/functions.md) · [R package](https://rgenomicsetl.github.io/DuckVEP/Rduckvep/) · [Wasm demo](https://rgenomicsetl.github.io/DuckVEP/demo/)

## Install

### DuckDB 2.0+ (signed extension repository)

Signed builds are served from the [RGenomicsETL extension repository](https://rgenomicsetl.github.io/duckdb-extensions/) with no `-unsigned` flag required:

``` sql
SET allow_extension_repositories = 'allowed';
CREATE EXTENSION REPOSITORY rgenomicsetl
  WITH PREFIX 'https://rgenomicsetl.github.io/duckdb-extensions/dev';
INSTALL AND LOAD duckvep FROM rgenomicsetl;
```

| Channel  | Prefix                                                    | Carries              | Key fingerprint                                                           |
|----------|-----------------------------------------------------------|----------------------|---------------------------------------------------------------------------|
| `stable` | `https://rgenomicsetl.github.io/duckdb-extensions/stable` | Tagged releases      | `sha256:c11997ddf402e763899c49ef98a2d6baadf726ab5dac8ecfbf7c3f561da86652` |
| `dev`    | `https://rgenomicsetl.github.io/duckdb-extensions/dev`    | Latest `main` builds | `sha256:4e6e3fd190e775be1edd33003c3966f6fe5bd6312dfb1ca4d4ecabe7c65c9335` |

### R (`Rduckvep`)

``` r
install.packages("Rduckvep",
  repos = c("https://rgenomicsetl.r-universe.dev", "https://cloud.r-project.org"))
con <- Rduckvep::rduckvep_connect()
```

DuckVEP targets DuckDB’s stable C API `v1.5.6` (loads on DuckDB `1.5.6` and `2.0.0+`), synchronized with [DuckHTS](https://github.com/RGenomicsETL/duckhts) `2.1.0`. Setting `SET duckvep_file_system = 'duckdb'` routes FASTA, VCF/BCF, snapshot, and cache-shard reads through DuckDB’s VFS (`httpfs`, `s3://`, `hf://`, `https://`, and DuckDB secrets); all file I/O honors `enable_external_access`. See [building from source](docs/building.md) and [DuckDB hosts](docs/v2-host.md).

## Capabilities

| Capability                                                            | DuckVEP 2.0.0                                                                                                                                            | vep-rs 1.1.0                                                                                      | Ensembl VEP 116 (Perl)                                |
|-----------------------------------------------------------------------|----------------------------------------------------------------------------------------------------------------------------------------------------------|---------------------------------------------------------------------------------------------------|-------------------------------------------------------|
| HG002 VEP 116 adjudication (34,148,222 shared tuples)                 | **1,628 / 1,630**                                                                                                                                        | 2 / 1,630                                                                                         | Oracle                                                |
| Phased whole-coding haplotypes + compound HGVS + `ejc50` NMD          | **Yes** (`duckvep_haplotypes`, `duckvep_coding_calls`)                                                                                                   | No (`haplo` not carried)                                                                          | Separate `haplo` tool; no `ejc50` NMD                 |
| Independent-event HGVSc & HGVSp                                       | **Yes** (358,074 / 358,074 exact)                                                                                                                        | Yes                                                                                               | Yes                                                   |
| RefSeq + RNA-edited transcripts + `--merged` caches                   | **Direct** (`duckvep_vep_cache_transcripts`, no conversion)                                                                                              | Converted Ensembl cache                                                                           | Yes                                                   |
| Structural variants & breakends (`DEL`/`DUP`/`INV`/`CNV`/`INS`/`BND`) | **Yes** (+ breakend fusion SQL & structural HGVS)                                                                                                        | Yes                                                                                               | Yes                                                   |
| Regulatory & motif features                                           | **Yes**                                                                                                                                                  | Yes (`--regulatory` / GFF)                                                                        | Yes                                                   |
| Plugins & LOFTEE                                                      | **SQL composition** (`duckvep_lof_sql` + arbitrary SQL joins)                                                                                            | Built-in catalog (31+ plugins incl. LoFTEE) + C-ABI                                               | Perl plugins (87 in catalog)                          |
| Execution model, browser/Wasm, remote I/O & output schemas            | **In-DB SQL + R (`Rduckvep`) + DuckDB-Wasm / webR**; DuckDB VFS (`s3://`, `hf://`, `https://`, secrets); arbitrary Parquet/table schemas; mmap snapshots | Standalone CLI; local files only (refuses URLs & `--database`); fixed-schema Parquet/TSV/VCF/JSON | Standalone Perl CLI; local or tabix URLs / Ensembl DB |

## Speed

Measured on one host (Intel i5-13500, pinned cores, Ensembl 116 GRCh38 model, DuckDB 2.0.0):

| Workload                                                                                         | DuckVEP                                                                                                          | Comparison                                                                                            |
|--------------------------------------------------------------------------------------------------|------------------------------------------------------------------------------------------------------------------|-------------------------------------------------------------------------------------------------------|
| HG002 in-DB annotation (47.28M rows, 1 core)                                                     | **3.4 s** compact · **8.2 s** rich · **16.0 s** compact Parquet                                                  | [vep-rs 1.1.0](https://github.com/natera-open-source/vep-rs) (`avx2`): 23.2 s plain TSV (36.26M rows) |
| HG002 cold end-to-end (1 core: whole-genome `:memory:` rich Parquet vs plain TSV)                | 33.7 s, 2.6 GiB peak (47.28M rows)                                                                               | `vep-rs 1.1.0`: 23.2 s, 0.8 GiB peak (36.26M rows)                                                    |
| HG002 per-contig sliced, file-backed DB (`memory_limit='512MB'`, 1 core, incl. `read_bcf`)       | **12.7 s / 0.27 GiB** compact count · **24.6 s / 0.35 GiB** compact Parquet · **37.0 s / 0.43 GiB** rich Parquet | **1.9×–3.0× less RAM** than `vep-rs 1.1.0` (`0.82 GiB`) for 47.28M rows                               |
| HG002 4-core Parquet (`preserve_insertion_order=false`, 47.28M rows)                             | **1.5 s** compact count · **6.7 s** compact Parquet · **12.0 s** rich joined Parquet                             | `vep-rs 1.1.0 --fork 4`: 11.3 s TSV · 22.4 s Parquet (36.26M rows)                                    |
| HG002 public relation scaling (4,095,611 alleles, 1 → 4 cores)                                   | Compact: 1,216,759 → **4,380,333** alleles/s · Rich+HGVS: 164,608 → **584,169** alleles/s                        |                                                                                                       |
| Whole-genome composition (DeepVariant HG002 + ClinVar + AlphaMissense + constraint + regulation) | **28.8 s** for **88.4M** rich+HGVS joined Parquet rows (5.3 GiB RSS)                                             | Single SQL query, zero glue                                                                           |
| HG002 phased whole-coding haplotypes (1 core, model load included)                               | 8.7 s CLI · 9.1 s R                                                                                              | `bcftools csq` 17.1 s (`vep-rs`: unsupported)                                                         |
| Model load                                                                                       | **0.55 s** mmap snapshot (1.3 GiB)                                                                               | 2.33 s from relations (1.48 s on 8 threads)                                                           |

<figure>
<img src="benchmarks/figures/veprs-query-stages-1.png" alt="DuckVEP single-core query timings on 47.28M HG002 rows vs vep-rs 1.1.0" />
<figcaption aria-hidden="true">DuckVEP single-core query timings on 47.28M HG002 rows vs vep-rs 1.1.0</figcaption>
</figure>

<figure>
<img src="benchmarks/figures/veprs-adjudicated-differences-1.png" alt="VEP 116 adjudication of tuple differences between DuckVEP and vep-rs 1.1.0" />
<figcaption aria-hidden="true">VEP 116 adjudication of tuple differences between DuckVEP and vep-rs 1.1.0</figcaption>
</figure>

<figure>
<img src="benchmarks/figures/throughput-composition-queries-1.png" alt="Whole-genome composition from VCF to fully joined Parquet relation" />
<figcaption aria-hidden="true">Whole-genome composition from VCF to fully joined Parquet relation</figcaption>
</figure>

Full reports: [vep-rs benchmark & capability matrix](benchmarks/benchmark_duckvep_vep_rs.md) · [throughput & composition](benchmarks/duckvep_throughput.md) · [haplotypes vs csq](benchmarks/data/haplotype_scale/hg002_2417ac9/) · [model load](benchmarks/data/duckvep_model_load.csv).

## SQL composition: replacing plugins with the DuckDB ecosystem

Instead of re-implementing 80+ file-specific plugins, DuckVEP composes directly with DuckDB’s query planner and community extensions, running whole-genome DeepVariant HG002 + ClinVar + ClinvArbitration + AlphaMissense + gene constraint + Ensembl regulation (**88.4M** rich+HGVS Parquet rows) in **28.8 s** with zero glue code:

| Annotation layer                                                                 | Traditional VEP / CLI plugins                          | DuckVEP + DuckDB SQL ecosystem                                                                                                                             |
|----------------------------------------------------------------------------------|--------------------------------------------------------|------------------------------------------------------------------------------------------------------------------------------------------------------------|
| **Exact allele lookups** (ClinVar, AlphaMissense, gnomAD, CADD, SpliceAI, REVEL) | Separate per-plugin parsers & local `.vpd`/tabix files | Hash join on `(chrom, pos, ref, alt)` or 64-bit **VariantKey** over Parquet / `read_bcf` / `read_tabix` (`0.18–0.52 s` on 7.38M WGS alleles)               |
| **Interval & regulatory overlaps** (Ensembl regulation, BED, GFF, repeats)       | Custom interval code or `--regulatory`                 | **Packed RegionKey IEJoin** (`0.77 s` on 7.38M alleles × 1.38M features, **109× faster** than naive chromosome-hash join)                                  |
| **Conservation scores** (phyloP, phastCons, GERP)                                | Local bigWig plugin                                    | **[DuckHTS](https://github.com/RGenomicsETL/duckhts)** bigWig / tabix readers joined in SQL (local or remote via DuckDB VFS)                               |
| **Loss-of-function (LOFTEE)**                                                    | Perl `LoF.pm` / built-in plugin                        | Native SQL [`duckvep_lof_sql`](docs/functions.md#duckvep_lof_sql) + DuckHTS `read_fasta`                                                                   |
| **Gene / transcript scores** (LOEUF, pLI, G2P, DosageSensitivity)                | Per-plugin TSV loaders                                 | Plain `LEFT JOIN` on `gene_stable_id` / `transcript_stable_id`                                                                                             |
| **Live external APIs** (ClinGen, Ensembl REST, MyVariant, internal services)     | Unsupported (`vep-rs` refuses URLs)                    | **[`ducknng`](https://github.com/RGenomicsETL/ducknng)** fan-out HTTP/HTTPS (`ducknng_ncurl_table` / `ducknng_parse_body`) in SQL for shortlisted variants |
| **Cloud & Hugging Face datasets** (`s3://`, `hf://`, `https://`)                 | Local files only                                       | DuckDB `httpfs` + secrets + `SET duckvep_file_system = 'duckdb'`                                                                                           |

<figure>
<img src="benchmarks/figures/throughput-interval-time-1.png" alt="Packed RegionKey IEJoin vs cgranges vs chromosome-hash interval join" />
<figcaption aria-hidden="true">Packed RegionKey IEJoin vs cgranges vs chromosome-hash interval join</figcaption>
</figure>

### VEP / `vep-rs` CLI flags as plain SQL

| VEP / `vep-rs` CLI flag                                  | Equivalent in DuckVEP SQL                                                                                                                                                                               |
|----------------------------------------------------------|---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `--mane`, `--mane_select`, `--mane_plus_clinical`        | Columns already on `model_transcripts`: `t.mane_select_refseq`, `t.mane_plus_clinical_refseq` (plus `mane_grch37_mapping.parquet` on GRCh37)                                                            |
| `--canonical`                                            | Flag bit on `model_transcripts` (`(t.transcript_flags & 1) != 0`), or `is_canonical` in `duckvep_vep_cache_transcripts`                                                                                 |
| `--symbol`, `--biotype`, `--protein`, `--numbers`        | `model_transcripts` IDs, biotypes, and versions; `rich := true` adds `exon_number`, `intron_number`, `cdna_position`, `cds_position`, `protein_position`, `amino_acids`, `codons`, `distance`, `impact` |
| `--hgvs`, `--hgvsg`, `--distance N`                      | `struct_pack(rich := true, hgvs := true, distance := 5000)` in `duckvep_annotate_sql`                                                                                                                   |
| `--pick`, `--pick_allele`, `--per_gene`, `--most_severe` | `QUALIFY row_number() OVER (PARTITION BY event_index ORDER BY (t.mane_select_refseq IS NOT NULL) DESC, (t.transcript_flags & 1) DESC, a.rank) = 1`                                                      |
| `filter_vep`                                             | Standard SQL `WHERE` clause (for example `WHERE a.impact IN ('HIGH', 'MODERATE') AND t.mane_select_refseq IS NOT NULL`)                                                                                 |
| `--regulatory`                                           | Bundled in `duckvep_regulation_features` on GRCh38 Ensembl and Merged models                                                                                                                            |
| `--refseq`, `--merged`                                   | Attach `homo_sapiens_refseq_116_GRCh38.duckdb` or `homo_sapiens_merged_116_GRCh38.duckdb` (`t.transcript_source`)                                                                                       |
| `--plugin NMD`, `--plugin LoF`                           | `nmd := true` in `duckvep_annotate_sql` + native `duckvep_lof_sql`                                                                                                                                      |

## Conformance

Across 9 recorded corpora, executable Ensembl VEP and DuckVEP agree on **1,676,727 / 1,676,727** transcript and feature pairs (0 unresolved, 0 discordant). HGVS against VEP `--hgvs`: **358,074 / 358,074** HGVSc and **358,074 / 358,074** HGVSp exact (56,998 from ClinVar chr21). Full report: [conformance](benchmarks/duckvep_conformance.md) · [errata](ERRATA.md).

<figure>
<img src="benchmarks/figures/conformance-outcomes.png" alt="Exact agreement across 9 differential conformance corpora" />
<figcaption aria-hidden="true">Exact agreement across 9 differential conformance corpora</figcaption>
</figure>

<details>
<summary>
Per-corpus counts and multi-organism receipts
</summary>

| Corpus                                 | Assembly        | Oracle    |   Pairs |   Exact | Unresolved | Different | Run date   |
|:---------------------------------------|:----------------|:----------|--------:|--------:|-----------:|----------:|:-----------|
| dbSNP 157 windows                      | GRCh38          | VEP 116   |  73,620 |  73,620 |          0 |         0 | 2026-07-14 |
| GIAB HG002 small variants              | GRCh38          | VEP 116.3 | 109,275 | 109,275 |          0 |         0 | 2026-12-06 |
| ClinVar coding                         | GRCh38          | VEP 116.3 | 316,019 | 316,019 |          0 |         0 | 2026-12-06 |
| ClinVar, all chromosomes               | GRCh38          | VEP 116   | 316,397 | 316,397 |          0 |         0 | 2026-07-16 |
| GRCh37 cache corpus                    | GRCh37          | VEP 116.3 | 602,224 | 602,224 |          0 |         0 | 2026-12-06 |
| *P. falciparum* (Ensembl Genomes 63)   | GCA_000002765v3 | VEP 116.3 |  32,131 |  32,131 |          0 |         0 | 2026-12-06 |
| Paired breakends, multi-chromosome     | GRCh38          | VEP 116.3 |  91,428 |  91,428 |          0 |         0 | 2026-12-06 |
| GIAB + regulatory and motif features   | GRCh38          | VEP 116.3 |  15,409 |  15,409 |          0 |         0 | 2026-12-06 |
| Exact structural variants + regulation | GRCh38          | VEP 116.3 | 120,224 | 120,224 |          0 |         0 | 2026-12-06 |

Additional non-human differential receipts: [*P. falciparum*](benchmarks/data/plasmodium_seed11663_differential.md) · [*M. musculus* GRCm39](benchmarks/data/mouse_seed11639_differential.md) · [*D. melanogaster* BDGP6.54](benchmarks/data/fly_seed11654_differential.md) · [*A. thaliana* TAIR10](benchmarks/data/plant_seed11663_differential.md) · [*T. thermophila* (genetic code 6)](benchmarks/data/tetrahymena_seed11606_differential.md).

</details>

## Try it

Every SQL output below is evaluated live against public Ensembl 116 GRCh38, ClinVar, and GIAB HG002 inputs via `duckknit`.

### Prebuilt models ([duckvep-models on Hugging Face](https://huggingface.co/datasets/RgenomicsETL/duckvep-models))

| Model                                       | File                                                                                                                                                                  |   Size |
|---------------------------------------------|-----------------------------------------------------------------------------------------------------------------------------------------------------------------------|-------:|
| Human GRCh38, Ensembl 116                   | [`homo_sapiens_116_GRCh38.duckdb`](https://huggingface.co/datasets/RgenomicsETL/duckvep-models/resolve/main/ensembl-116/homo_sapiens_116_GRCh38.duckdb)               | 1.6 GB |
| Human GRCh38, RefSeq 116 (RNA edits)        | [`homo_sapiens_refseq_116_GRCh38.duckdb`](https://huggingface.co/datasets/RgenomicsETL/duckvep-models/resolve/main/ensembl-116/homo_sapiens_refseq_116_GRCh38.duckdb) | 1.6 GB |
| Human GRCh38, Merged 116 (Ensembl + RefSeq) | [`homo_sapiens_merged_116_GRCh38.duckdb`](https://huggingface.co/datasets/RgenomicsETL/duckvep-models/resolve/main/ensembl-116/homo_sapiens_merged_116_GRCh38.duckdb) | 3.1 GB |
| Human GRCh37, Ensembl 116                   | [`homo_sapiens_116_GRCh37.duckdb`](https://huggingface.co/datasets/RgenomicsETL/duckvep-models/resolve/main/ensembl-116/homo_sapiens_116_GRCh37.duckdb)               | 0.3 GB |
| MANE on GRCh37                              | [`mane-grch37/`](https://huggingface.co/datasets/RgenomicsETL/duckvep-models/tree/main/ensembl-116/mane-grch37)                                                       |   8 MB |

<details>
<summary>
Download commands for the examples below
</summary>

``` sh
curl -LO https://huggingface.co/datasets/RgenomicsETL/duckvep-models/resolve/main/ensembl-116/homo_sapiens_116_GRCh38.duckdb
curl -LO https://ftp.ensembl.org/pub/release-116/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
gunzip Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
samtools faidx Homo_sapiens.GRCh38.dna.primary_assembly.fa

curl -LO https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/clinvar_20260706.vcf.gz
curl -LO https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/clinvar_20260706.vcf.gz.tbi
benchmarks/prepare_hg002.sh .
```

</details>

### 1. Load a model and annotate ClinVar `HBB`

``` sql
INSTALL duckhts FROM community;
LOAD duckhts;
ATTACH 'homo_sapiens_116_GRCh38.duckdb' AS src (READ_ONLY);
SELECT loaded FROM duckvep_model_load('grch38',
  'SELECT seq_region::UINTEGER AS seq_region, sequence_length, seq_region_name
   FROM src.model_regions ORDER BY seq_region',
  'SELECT transcript_index, seq_region, transcript_start, transcript_end, strand, gene_index,
          transcript_flags, cds_start, cds_end, cds_sequence, codon_table,
          pre_cds_sequence, post_cds_sequence
   FROM src.model_transcripts',
  'SELECT transcript_index, e.exon_start, e.exon_end, e.exon_cdna_start, e.exon_cdna_end,
          e.phase, e.end_phase
   FROM src.model_transcripts, unnest(exons) u(e)',
  mature_mirna_query := 'SELECT transcript_index, x.mature_mirna_start, x.mature_mirna_end
   FROM src.model_transcripts, unnest(mature_mirna_regions) u(x)',
  peptide_edit_query := 'SELECT transcript_index, x.protein_position, x.alternate_amino_acid, x.edit_code
   FROM src.model_transcripts, unnest(peptide_edits) u(x) ORDER BY 1, 2',
  transcript_coverage_complete := TRUE,
  reference_fasta := 'Homo_sapiens.GRCh38.dna.primary_assembly.fa');
#>
#>
#>
#> ┌─────────┐
#> │ loaded  │
#> │ boolean │
#> ├─────────┤
#> │ true    │
#> └─────────┘
```

``` sql
CREATE VIEW clinvar AS
SELECT * FROM read_bcf('clinvar_20260706.vcf.gz', region := '11:5225464-5227071');
CREATE TABLE alleles AS
SELECT * FROM query(duckvep_vcf_events_sql('clinvar', 'src.model_regions'));
CREATE VIEW annotatable AS
SELECT * FROM alleles WHERE event_status = 'ok' ORDER BY event_index;
CREATE TABLE hbb AS
SELECT e.source_id AS clinvar_id, e.source_pos AS pos, e.source_ref AS ref, e.source_alt AS alt,
       a.consequence, a.impact, a.transcript_hgvs, a.protein_hgvs, a.nmd_prediction
FROM query(duckvep_annotate_sql('annotatable', 'grch38', struct_pack(rich := true, hgvs := true))) a
JOIN annotatable e USING (event_index)
JOIN src.model_transcripts t USING (transcript_index)
WHERE t.transcript_stable_id = 'ENST00000335295';
SELECT pos, ref, alt, consequence, transcript_hgvs, protein_hgvs
FROM hbb WHERE pos = 5227002 ORDER BY length(ref), alt;
#>
#>
#>
#>
#> ┌─────────┬─────────┬─────────┬────────────────────┬─────────────────┬──────────────────┐
#> │   pos   │   ref   │   alt   │    consequence     │ transcript_hgvs │   protein_hgvs   │
#> │  int64  │ varchar │ varchar │      varchar       │     varchar     │     varchar      │
#> ├─────────┼─────────┼─────────┼────────────────────┼─────────────────┼──────────────────┤
#> │ 5227002 │ T       │ A       │ missense_variant   │ c.20A>T         │ p.Glu7Val        │
#> │ 5227002 │ T       │ G       │ missense_variant   │ c.20A>C         │ p.Glu7Ala        │
#> │ 5227002 │ TC      │ AT      │ missense_variant   │ c.19_20delinsAT │ p.Glu7Met        │
#> │ 5227002 │ TC      │ T       │ frameshift_variant │ c.19del         │ p.Glu7ArgfsTer13 │
#> │ 5227002 │ TCA     │ T       │ frameshift_variant │ c.18_19del      │ p.Glu7GlyfsTer16 │
#> └─────────┴─────────┴─────────┴────────────────────┴─────────────────┴──────────────────┘
```

Join directly to ClinVar clinical significance, and inspect explicit status/reason rows where nothing is silently dropped:

``` sql
SELECT c.INFO_CLNSIG[1] AS clinvar_significance, h.impact, count(*) AS alleles
FROM hbb h JOIN clinvar c ON c.ID = h.clinvar_id
GROUP BY ALL ORDER BY alleles DESC LIMIT 8;
#> ┌──────────────────────────────────────────────┬──────────┬─────────┐
#> │             clinvar_significance             │  impact  │ alleles │
#> │                   varchar                    │ varchar  │  int64  │
#> ├──────────────────────────────────────────────┼──────────┼─────────┤
#> │ Likely_benign                                │ MODIFIER │     677 │
#> │ Pathogenic                                   │ HIGH     │     187 │
#> │ other                                        │ MODERATE │     168 │
#> │ Uncertain_significance                       │ MODERATE │     146 │
#> │ Likely_benign                                │ LOW      │     118 │
#> │ Uncertain_significance                       │ MODIFIER │      77 │
#> │ Pathogenic                                   │ MODERATE │      49 │
#> │ Conflicting_classifications_of_pathogenicity │ MODERATE │      48 │
#> └──────────────────────────────────────────────┴──────────┴─────────┘
```

``` sql
SELECT e.event_status, e.event_reason, count(*) AS alleles
FROM alleles e GROUP BY ALL
UNION ALL
SELECT 'hgvs ' || a.transcript_hgvs_status, a.transcript_hgvs_reason, count(*)
FROM query(duckvep_annotate_sql('annotatable', 'grch38', struct_pack(hgvs := true))) a
JOIN src.model_transcripts t USING (transcript_index)
WHERE t.transcript_stable_id = 'ENST00000335295'
GROUP BY ALL ORDER BY alleles DESC;
#> ┌─────────────────┬────────────────┬─────────┐
#> │  event_status   │  event_reason  │ alleles │
#> │     varchar     │    varchar     │  int64  │
#> ├─────────────────┼────────────────┼─────────┤
#> │ ok              │ NULL           │    1777 │
#> │ hgvs supported  │ NULL           │    1766 │
#> │ hgvs unresolved │ invalid_allele │      11 │
#> └─────────────────┴────────────────┴─────────┘
```

### 2. Composition and plugins: native LOFTEE in SQL

Plugins become plain SQL composition over the same DuckDB session: here [`duckvep_lof_sql`](docs/functions.md#duckvep_lof_sql) + DuckHTS `read_fasta` classify ClinVar `HBB` loss-of-function variants (`HC` / `LC`):

``` sql
CREATE TABLE hbb_proj AS
SELECT p.*
FROM query(duckvep_annotate_projected_sql('annotatable', 'grch38')) p
JOIN src.model_transcripts t USING (transcript_index)
WHERE t.transcript_stable_id = 'ENST00000335295';
CREATE VIEW hbb_tx AS
SELECT t.transcript_index, r.seq_region_name, t.strand,
       t.cds_start::BIGINT AS cds_start, t.cds_end::BIGINT AS cds_end,
       t.transcript_biotype,
       [struct_pack(exon_start := e.exon_start::BIGINT, exon_end := e.exon_end::BIGINT) FOR e IN t.exons] AS exons
FROM src.model_transcripts t
JOIN src.model_regions r USING (seq_region)
WHERE t.transcript_stable_id = 'ENST00000335295';
CREATE VIEW hbb_ref AS
SELECT '11' AS chrom, 5225000::BIGINT AS "start", 5227500::BIGINT AS "end",
       (SELECT SEQUENCE FROM read_fasta('Homo_sapiens.GRCh38.dna.primary_assembly.fa',
         region := '11:5225001-5227500')) AS seq;
SELECT l.lof, l.lof_filter, l.lof_flags, count(*) AS alleles
FROM query(duckvep_lof_sql('hbb_proj', 'hbb_tx', 'hbb_ref')) l
WHERE l.lof IS NOT NULL
GROUP BY ALL ORDER BY alleles DESC;
#>
#>
#>
#> ┌─────────┬────────────┬────────────────┬─────────┐
#> │   lof   │ lof_filter │   lof_flags    │ alleles │
#> │ varchar │  varchar   │    varchar     │  int64  │
#> ├─────────┼────────────┼────────────────┼─────────┤
#> │ HC      │ NULL       │ NULL           │     182 │
#> │ LC      │ END_TRUNC  │ NULL           │      55 │
#> │ HC      │ NULL       │ NO_EXON_NUMBER │       1 │
#> └─────────┴────────────┴────────────────┴─────────┘
```

### 3. Phased whole-coding haplotypes on full GIAB HG002

[`duckvep_coding_calls`](docs/functions.md#duckvep_coding_calls) decodes genotypes only for coding records; [`duckvep_haplotypes`](docs/functions.md#duckvep_haplotypes) rebuilds each phased transcript, translates the joint protein, predicts `ejc50` NMD, and computes compound HGVS:

``` sql
CREATE TABLE haplotypes AS
FROM duckvep_haplotypes(
  'SELECT * FROM duckvep_coding_calls(''grch38'', ''hg002.ens.vcf.gz'')', 'grch38');
SELECT prediction_status, prediction_reason, count(*) AS paths
FROM haplotypes GROUP BY ALL ORDER BY paths DESC;
#>
#> ┌───────────────────┬───────────────────────┬────────┐
#> │ prediction_status │   prediction_reason   │ paths  │
#> │      varchar      │        varchar        │ int64  │
#> ├───────────────────┼───────────────────────┼────────┤
#> │ predicted         │ supported_domain      │ 157597 │
#> │ incomplete_input  │ unphased_heterozygous │    328 │
#> │ predicted         │ per_record_terms      │    212 │
#> └───────────────────┴───────────────────────┴────────┘
```

``` sql
SELECT t.transcript_stable_id AS transcript, r.seq_region_name AS chrom,
       [c."position" FOR c IN h.contributors] AS positions,
       [c.reference || '>' || c.alternate FOR c IN h.contributors] AS changes,
       h.haplotype_consequences, h.haplotype_impact
FROM haplotypes h
JOIN src.model_transcripts t USING (transcript_index)
JOIN src.model_regions r ON r.seq_region = t.seq_region
WHERE h.prediction_reason = 'supported_domain' AND len(h.contributors) = 2
  AND t.mane_select_refseq IS NOT NULL
  AND abs(h.contributors[1]."position"::BIGINT - h.contributors[2]."position"::BIGINT) BETWEEN 1 AND 2
ORDER BY r.seq_region, positions LIMIT 4;
#> ┌─────────────────┬─────────┬──────────────────────┬────────────┬────────────────────────────────────────┬──────────────────┐
#> │   transcript    │  chrom  │      positions       │  changes   │         haplotype_consequences         │ haplotype_impact │
#> │     varchar     │ varchar │       uint64[]       │ varchar[]  │               varchar[]                │     varchar      │
#> ├─────────────────┼─────────┼──────────────────────┼────────────┼────────────────────────────────────────┼──────────────────┤
#> │ ENST00000595883 │ 19      │ [50423007, 50423008] │ [T>C, G>C] │ [missense_variant, synonymous_variant] │ MODERATE         │
#> │ ENST00000270593 │ 19      │ [50794568, 50794569] │ [G>A, C>A] │ [missense_variant]                     │ MODERATE         │
#> │ ENST00000203001 │ 20      │ [5942557, 5942558]   │ [T>C, T>C] │ [missense_variant]                     │ MODERATE         │
#> │ ENST00000255198 │ 5       │ [77077415, 77077416] │ [A>G, G>C] │ [missense_variant]                     │ MODERATE         │
#> └─────────────────┴─────────┴──────────────────────┴────────────┴────────────────────────────────────────┴──────────────────┘
```

### 4. VEP caches (Ensembl, RefSeq, and `--merged`)

[`duckvep_vep_cache_transcripts`](docs/functions.md#duckvep_vep_cache_transcripts) reads a VEP cache directory directly (`transcripts := 'ensembl' | 'refseq' | 'merged'`):

``` sql
SELECT stable_id, version, biotype, is_canonical, len(exons) AS exons, length(peptide) AS residues
FROM duckvep_vep_cache_transcripts('vep/homo_sapiens/116_GRCh38')
WHERE gene_symbol = 'HBB' ORDER BY is_canonical DESC, stable_id;
#> ┌─────────────────┬─────────┬─────────────────────────┬──────────────┬───────┬──────────┐
#> │    stable_id    │ version │         biotype         │ is_canonical │ exons │ residues │
#> │     varchar     │  int64  │         varchar         │   boolean    │ int64 │  int64   │
#> ├─────────────────┼─────────┼─────────────────────────┼──────────────┼───────┼──────────┤
#> │ ENST00000335295 │       4 │ protein_coding          │ true         │     3 │      147 │
#> │ LRG_1232t1      │       1 │ LRG_gene                │ true         │     3 │      147 │
#> │ ENST00000380315 │       2 │ protein_coding          │ NULL         │     4 │       90 │
#> │ ENST00000475226 │       1 │ retained_intron         │ NULL         │     2 │     NULL │
#> │ ENST00000485743 │       2 │ protein_coding          │ NULL         │     2 │      111 │
#> │ ENST00000633227 │       1 │ nonsense_mediated_decay │ NULL         │     3 │       55 │
#> │ ENST00000647020 │       1 │ protein_coding          │ NULL         │     3 │      147 │
#> │ ENST00000883533 │       1 │ protein_coding          │ NULL         │     4 │      147 │
#> │ ENST00001098717 │       1 │ protein_coding          │ NULL         │     4 │      147 │
#> │ ENST00001098718 │       1 │ protein_coding          │ NULL         │     4 │      147 │
#> │ ENST00001098719 │       1 │ protein_coding          │ NULL         │     2 │       60 │
#> │ ENST00001098720 │       1 │ nonsense_mediated_decay │ NULL         │     3 │       54 │
#> │ ENST00001098721 │       1 │ protein_coding          │ NULL         │     3 │      135 │
#> │ ENST00001098722 │       1 │ protein_coding          │ NULL         │     3 │      151 │
#> │ ENST00001098723 │       1 │ nonsense_mediated_decay │ NULL         │     3 │       35 │
#> │ ENST00001098724 │       1 │ nonsense_mediated_decay │ NULL         │     3 │       37 │
#> │ ENST00001098725 │       1 │ protein_coding          │ NULL         │     3 │      162 │
#> │ ENST00001098726 │       1 │ protein_coding          │ NULL         │     3 │      124 │
#> │ ENST00001098727 │       1 │ protein_coding          │ NULL         │     3 │       81 │
#> │ ENST00001098728 │       1 │ protein_coding          │ NULL         │     3 │      121 │
#> └─────────────────┴─────────┴─────────────────────────┴──────────────┴───────┴──────────┘
#>   20 rows                                                                     6 columns
```

Build a standalone model from any cache with [`scripts/build_cache_model.R`](scripts/build_cache_model.R) ([RefSeq sources](benchmarks/data/human_refseq_grch38_sources.md)).

### 5. Exporting to Parquet, TSV, or BGZF CSQ VCF

Because every annotated row carries `event_index` (exact input ordinal) and `(seq_region, position)`, `SET preserve_insertion_order = false` unlocks full parallel `COPY` throughput without losing orderability *(keep default ordering or add `ORDER BY` when streaming directly into `duckvep_haplotypes`)*:

``` sql
SET preserve_insertion_order = false;

-- Parallel Parquet (ZSTD shrinks 47.28M HG002 compact rows to 46 MB; 6.7 s at 4 cores)
COPY (SELECT * FROM hbb) TO 'hbb.parquet' (FORMAT parquet, COMPRESSION zstd);

-- Tab-delimited TSV
COPY (SELECT * FROM hbb ORDER BY pos, ref, alt)
  TO 'hbb.tsv' (FORMAT csv, DELIMITER '\t', HEADER true);

-- Native BGZF VCF with INFO/CSQ (supports 5-, 8-, or 9-column projections; avoids DuckHTS FORMAT vcf)
COPY (
  SELECT '11' AS chrom, pos, ref, alt,
         string_agg(concat_ws('|', consequence, impact,
           coalesce(transcript_hgvs, ''), coalesce(protein_hgvs, '')), ',') AS csq
  FROM hbb
  GROUP BY pos, ref, alt
  ORDER BY pos, ref, alt
) TO 'hbb.annotated.vcf.gz' (
  FORMAT csq,
  HEADER_VCF 'clinvar_20260706.vcf.gz',
  CSQ_TAG 'CSQ',
  CSQ_FORMAT 'Consequence|IMPACT|HGVSc|HGVSp'
);
```

## Engineering discipline & errata

Every semantic claim is bound to a clean Git commit, locked oracle receipt, and executable verification gate:

| Gate                                 | Scope & method                                                                                                                                                                             | Latest result                                            |
|--------------------------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|----------------------------------------------------------|
| **VEP 116.3 differential campaigns** | 11 campaigns (GRCh38, GRCh37, ClinVar, GIAB, *P. falciparum*, regulatory, SVs, paired BNDs, NMD, HGVS) pinned to locked `bioconda::ensembl-vep=116.3` (`make duckvep-state-current-check`) | **11 / 11 current & exact** (0 discordant, 0 unresolved) |
| **Rare-state exploration**           | `100,000` seeded boundary/rare-state variants + `100,000` property trials/property vs VEP 116.3 (`make test-duckvep-state-exploration`)                                                    | **100,268 / 100,268 exact**                              |
| **C kernel property testing**        | Host-neutral `theft` + `greatest` properties under ASan + UBSan (`make test_properties`)                                                                                                   | **389 / 389 pass** (0 leaks, 0 UB)                       |
| **OOM fault injection**              | Every native allocation failed once under ASan; checks error handling, golden recovery, and zero budget leak (`make test_fault_injection`)                                                 | **1,510 / 1,510 clean** across 204 call sites            |
| **Compound HGVS fuzzing**            | Random multi-variant phased haplotypes checked against an independent literal applier, offline Mutalyzer, and VEP 116.3 (`make test_compound_hgvs_fuzz`)                                   | **1,000 / 1,000 (`MISMATCHES 0`)**                       |
| **State-machine contract**           | 23 explicit transitions (finite-basis, property-equivalent, executable-sampled) + terminal outcome registry (`make duckvep-state-contract-check`)                                          | **23 / 23 verified**                                     |
| **SQL & R test suites**              | DuckDB SQL tests (including VFS + `enable_external_access`) and `Rduckvep` `tinytest` with `allow_unsigned_extensions = FALSE`                                                             | **57 / 57 SQL** · **16,567 R tests**                     |

### Whole-haplotype contract and documented errata

| Topic               | Behavior                                                                                                                                                                                             | Reference                                                  |
|---------------------|------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|------------------------------------------------------------|
| Phase policies      | `strict` honors GT + PS as written; `vep_compat` reads genotype slots in order; `duckvep_haplotype_arrangements` enumerates unphased alternatives.                                                   | [Haplotype contract](design/duckvep_haplotype_contract.md) |
| Joint protein & NMD | Composes overlapping edits, translates with RNA/peptide edits as reference, reads through lost stops, applies `ejc50` NMD; falls back to `per_record_terms` on splice/CDS-edge/reference-stop cases. | [Haplotypes](benchmarks/duckvep_haplotypes.md)             |
| Oracle & errata     | Executable VEP 116.3 is the oracle; breakends run isolated (`--buffer_size 1`); SVs use nominal spans; circular `MT` uses lifted intervals; unknowns carry explicit status and reason.               | [Errata](ERRATA.md)                                        |

## Documentation

| Area             | Pages                                                                                                                                                                                                                   |
|------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| **Reference**    | [SQL functions & VFS settings](docs/functions.md) · [R package (`Rduckvep`)](https://rgenomicsetl.github.io/DuckVEP/Rduckvep/) · [DuckDB hosts](docs/v2-host.md) · [Publishing models](docs/publishing-hugging-face.md) |
| **Benchmarks**   | [vep-rs 1.1.0 & capability matrix](benchmarks/benchmark_duckvep_vep_rs.md) · [Throughput & composition](benchmarks/duckvep_throughput.md) · [Scale runner](docs/scale-runner.md)                                        |
| **Conformance**  | [VEP 116 conformance](benchmarks/duckvep_conformance.md) · [Haplotypes](benchmarks/duckvep_haplotypes.md) · [Errata](ERRATA.md)                                                                                         |
| **Architecture** | [Design](design/duckvep.md) · [Haplotype contract](design/duckvep_haplotype_contract.md) · [Structural HGVS](docs/structural-identity-hgvs.md)                                                                          |

## Origins & License

> Variant annotation take time, too much time, variant_myth try to solve this problem using modern and parallel tools. — [variant_myth](https://github.com/natir/variant_myth)

Correctness rests on [Ensembl VEP](https://github.com/Ensembl/ensembl-vep) and [`bcftools csq`](https://github.com/samtools/bcftools). Developed inside [DuckHTS](https://github.com/RGenomicsETL/duckhts) and extracted with its Git history. Licensed under **GPL-2.0-or-later** ([LICENSE](LICENSE)); Ensembl data and VEP are © EMBL-EBI.
