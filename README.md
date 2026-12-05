
<!-- README.md is generated from README.Rmd using duckknit. Please edit that file. -->

# DuckVEP

<img src="r/Rduckvep/man/figures/logo.svg" align="right" height="139" alt="DuckVEP hex sticker" />

[![Extension CI](https://github.com/RGenomicsETL/DuckVEP/actions/workflows/MainDistributionPipeline.yml/badge.svg)](https://github.com/RGenomicsETL/DuckVEP/actions/workflows/MainDistributionPipeline.yml)
[![Site](https://github.com/RGenomicsETL/DuckVEP/actions/workflows/pages.yml/badge.svg)](https://rgenomicsetl.github.io/DuckVEP/)

**Variant effect prediction as a SQL relation inside DuckDB.** Load an Ensembl, RefSeq, or `--merged` transcript model once; from then on, consequence prediction, HGVS, phased whole-coding haplotypes, and LOFTEE are relations you filter, join, and aggregate next to your VCFs, ClinVar, AlphaMissense, or population frequencies—with no intermediate files and no Perl plugin glue. Everything is checked against executable Ensembl VEP 116.3.

[Install](#install) · [Try it](#try-it) · [Composition & plugins](#composition-and-plugins-loftee-in-sql) · [Haplotypes](#whole-haplotypes) · [Benchmarks](#speed) · [Conformance](#how-close-to-vep) · [Functions](docs/functions.md) · [R package](https://rgenomicsetl.github.io/DuckVEP/Rduckvep/)

## Install

From R, [Rduckvep](https://rgenomicsetl.github.io/DuckVEP/Rduckvep/) bundles the extension sources, builds offline, and adds connection, model, and haplotype helpers:

``` r
install.packages("Rduckvep",
  repos = c("https://rgenomicsetl.r-universe.dev", "https://cloud.r-project.org"))
con <- Rduckvep::rduckvep_connect()
```

From any other DuckDB client, load the extension binary unsigned ([building from source](docs/building.md)):

``` sh
duckdb -unsigned -c "LOAD 'duckvep.duckdb_extension'"
```

DuckVEP targets DuckDB’s stable C API `v1.5.6` (loading on DuckDB `1.5.6` and `2.0.0+`), synchronized with [DuckHTS](https://github.com/RGenomicsETL/duckhts) `2.1.0`. `LOAD` registers functions and nothing else. Setting `SET duckvep_file_system = 'duckdb'` routes FASTA, VCF/BCF, snapshot, and cache-shard reads through DuckDB’s virtual file system (`httpfs`, `s3://`, `hf://`, `https://`, and DuckDB secrets); all file I/O surfaces honor `enable_external_access`. An experimental host targets DuckDB 2.0.0’s unstable C API v2 ([docs/v2-host.md](docs/v2-host.md)).

### Transcript models

A transcript model comes from one of three places: a prebuilt file, a VEP cache directory, or a snapshot you saved earlier. The [duckvep-models](https://huggingface.co/datasets/RgenomicsETL/duckvep-models) dataset on Hugging Face holds one DuckDB file per assembly. Its [dataset card](https://huggingface.co/datasets/RgenomicsETL/duckvep-models/blob/main/README.md) gives the load queries, and [`SHA256SUMS`](https://huggingface.co/datasets/RgenomicsETL/duckvep-models/blob/main/SHA256SUMS) lists the checksums.

| Model                     | File                                                                                                                                                       |   Size |
|---------------------------|------------------------------------------------------------------------------------------------------------------------------------------------------------|-------:|
| Human GRCh38, Ensembl 116 | [`homo_sapiens_116_GRCh38.duckdb`](https://huggingface.co/datasets/RgenomicsETL/duckvep-models/resolve/main/ensembl-116/homo_sapiens_116_GRCh38.duckdb)    | 1.8 GB |
| Human GRCh37, Ensembl 116 | [`homo_sapiens_116_GRCh37.duckdb`](https://huggingface.co/datasets/RgenomicsETL/duckvep-models/resolve/main/ensembl-116/homo_sapiens_116_GRCh37.duckdb)    | 0.3 GB |
| MANE on GRCh37            | [`mane-grch37/`](https://huggingface.co/datasets/RgenomicsETL/duckvep-models/tree/main/ensembl-116/mane-grch37) (mapping, transcript authorities, receipt) |   8 MB |

A download link without a revision follows the dataset’s `main` branch. Record the dataset revision and the file checksum with any result you keep. [Publishing to Hugging Face](docs/publishing-hugging-face.md) describes how these files are staged, checked and uploaded.

## Try it

The examples below run on public human data: the Ensembl 116 GRCh38 model, the GRCh38 reference, ClinVar and the phased GIAB HG002 calls. Each output is the result of rendering this file against those inputs.

``` sh
# The prebuilt model, and the reference it was built from
curl -LO https://huggingface.co/datasets/RgenomicsETL/duckvep-models/resolve/main/ensembl-116/homo_sapiens_116_GRCh38.duckdb
curl -LO https://ftp.ensembl.org/pub/release-116/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
gunzip Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
samtools faidx Homo_sapiens.GRCh38.dna.primary_assembly.fa

# ClinVar, release 2026-07-06
curl -LO https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/clinvar_20260706.vcf.gz
curl -LO https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/clinvar_20260706.vcf.gz.tbi

# GIAB HG002 v4.2.1 phased calls under Ensembl contig names: hg002.ens.vcf.gz
benchmarks/prepare_hg002.sh .
```

[DuckHTS](https://github.com/RGenomicsETL/duckhts) reads the VCF files. Load the model from the prebuilt file; the reference FASTA lets HGVS shift and render:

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

The model stays resident in the session. Annotate every ClinVar record in the beta-globin gene, `HBB`, and keep its MANE Select transcript:

``` sql
CREATE VIEW clinvar AS
SELECT * FROM read_bcf('clinvar_20260706.vcf.gz', region := '11:5225464-5227071');
-- One row per ALT allele, read as VEP reads it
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

`T>A` at that position is the sickle-cell change, `p.Glu7Val`. Annotation is a relation, so the ClinVar classification is one join away:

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

A result that cannot be computed is a value with a reason, not a missing row:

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

### Composition and plugins: LOFTEE in SQL

In traditional VEP pipelines, loss-of-function filtering, clinical annotations, and frequency joins require separate Perl plugins or post-processing scripts. In DuckVEP, those are ordinary SQL compositions over the same DuckDB session. Here [`duckvep_lof_sql`](docs/functions.md#duckvep_lof_sql) classifies the live ClinVar `HBB` alleles above using LOFTEE’s rules and the reference sequence read directly by DuckHTS `read_fasta`:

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

Phased genotypes give whole-haplotype consequences. [`duckvep_coding_calls(model, path)`](docs/functions.md#duckvep_coding_calls) reads a VCF or BCF, finds the coding transcripts each record touches and decodes GT and PS only for those. [`duckvep_haplotypes`](docs/functions.md#duckvep_haplotypes) rebuilds each haplotype’s transcript. Here it is the whole HG002 genome:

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

Two changes in one codon are classified once, as the codon they make together:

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

### Models from a VEP cache (Ensembl, RefSeq, and `--merged`)

[`duckvep_vep_cache_transcripts`](docs/functions.md#duckvep_vep_cache_transcripts) reads a VEP cache directory as a relation: transcripts with their exons, mapper pairs, attributes, translation edits and sequences. `transcripts := 'refseq'` applies VEP `--refseq` selection, and `transcripts := 'merged'` builds a single Ensembl + RefSeq merged model carrying `transcript_source`.

``` sql
SELECT stable_id, version, biotype, is_canonical, len(exons) AS exons, length(peptide) AS residues
FROM duckvep_vep_cache_transcripts('vep/homo_sapiens/116_GRCh38')
WHERE gene_symbol = 'HBB' ORDER BY is_canonical DESC, stable_id;
```

[`scripts/build_cache_model.R`](scripts/build_cache_model.R) builds a model file from a cache directory and its reference FASTA (`--transcripts ensembl|refseq|merged`); [the RefSeq sources note](benchmarks/data/human_refseq_grch38_sources.md) gives the commands.

### Beyond human: multi-organism and non-standard genetic codes

The model schema is species-agnostic and supports alternative genetic codes, RNA editing, and lifted circular chromosomes. Non-human differential corpora verified against executable Ensembl VEP include *Plasmodium falciparum* (Ensembl Genomes 63, `32,131/32,131` exact; [receipt](benchmarks/data/plasmodium_seed11663_differential.md)), *Mus musculus* GRCm39 ([receipt](benchmarks/data/mouse_seed11639_differential.md)), *Drosophila melanogaster* BDGP6.54 ([receipt](benchmarks/data/fly_seed11654_differential.md)), *Arabidopsis thaliana* TAIR10 ([receipt](benchmarks/data/plant_seed11663_differential.md)), and *Tetrahymena thermophila* (genetic code 6; [receipt](benchmarks/data/tetrahymena_seed11606_differential.md)), alongside human circular mitochondrial (`MT`) lifted coordinates.

## How close to VEP

Across 9 recorded corpora, executable Ensembl VEP and DuckVEP agree on **1,676,727 of 1,676,727 transcript and feature pairs**; 0 are unresolved and 0 differ. The corpora cover GRCh37 and GRCh38, *Plasmodium falciparum* genetic codes, small variants, exact structural events, paired breakends, and regulatory and motif features. HGVS against VEP `--hgvs`: 358,074 of 358,074 HGVSc and 358,074 of 358,074 HGVSp pairs agree, 56,998 of them from ClinVar chromosome 21. The displayed corpus rows are dated 2026-11-19; the displayed HGVS rows are dated 2026-11-19. These are historical recorded results, not measurements of this checkout; changes merged after their source revisions are not covered until the corpora are rerun.

The [conformance report](benchmarks/duckvep_conformance.md) has the methods and term-level results; the [consequence](test/duckvep/conformance/data/conformance_history.csv) and [HGVS](test/duckvep/conformance/data/hgvs_history.csv) ledgers hold every run with its source revision.

<details>
<summary>
Per-corpus counts
</summary>

| Corpus                                 | Assembly        | Oracle  |   Pairs |   Exact | Unresolved | Different | Run date   |
|:---------------------------------------|:----------------|:--------|--------:|--------:|-----------:|----------:|:-----------|
| dbSNP 157 windows                      | GRCh38          | VEP 116 |  73,620 |  73,620 |          0 |         0 | 2026-07-14 |
| GIAB HG002 small variants              | GRCh38          | VEP 116 | 109,275 | 109,275 |          0 |         0 | 2026-11-19 |
| ClinVar coding                         | GRCh38          | VEP 116 | 316,019 | 316,019 |          0 |         0 | 2026-11-19 |
| ClinVar, all chromosomes               | GRCh38          | VEP 116 | 316,397 | 316,397 |          0 |         0 | 2026-07-16 |
| GRCh37 cache corpus                    | GRCh37          | VEP 116 | 602,224 | 602,224 |          0 |         0 | 2026-11-19 |
| *P. falciparum* (Ensembl Genomes 63)   | GCA_000002765v3 | VEP 116 |  32,131 |  32,131 |          0 |         0 | 2026-11-19 |
| Paired breakends, multi-chromosome     | GRCh38          | VEP 116 |  91,428 |  91,428 |          0 |         0 | 2026-11-19 |
| GIAB + regulatory and motif features   | GRCh38          | VEP 116 |  15,409 |  15,409 |          0 |         0 | 2026-11-19 |
| Exact structural variants + regulation | GRCh38          | VEP 116 | 120,224 | 120,224 |          0 |         0 | 2026-11-19 |

</details>

## Whole haplotypes

VEP annotates each record on its own. DuckVEP also rebuilds each haplotype’s transcript and classifies the whole product, following how VEP reads the same data wherever VEP defines an answer:

- **Phase.** `strict` uses GT and PS as written. `vep_compat` reads genotype slots in order, as VEP’s haplotype mode does.
- **Overlapping records** apply at their own coordinates. Records that agree compose once; two that claim one base or insertion site differently are an `edit_conflict`.
- **The product.** The edited CDS is translated, read through the 3′ UTR when the stop is lost, and classified against the reference protein. Curated translations (selenocysteine, initial Met, readthrough) and RNA editing programmes are part of the reference, as in Ensembl. NMD follows the 50-base exon-junction rule.
- **Splicing is the model’s**, as in VEP. A record that touches no exon leaves the product alone.
- **Per-record terms.** Some paths have no whole product to rebuild: an edit across a splice site or a CDS end, or an in-frame stop in the reference CDS. Those rows carry each record’s VEP terms, with reason `per_record_terms`.

On GIAB HG002 with the Ensembl 116 model and strict phase, 157,597 paths get a whole-product prediction and 212 carry per-record terms. The other 328 are `incomplete_input`: several unphased heterozygous sites on one transcript, which the calls leave undefined. [`duckvep_haplotype_arrangements`](docs/functions.md#duckvep_haplotype_arrangements) enumerates their alternatives, and `vep_compat` reads them in slot order.

[`bcftools csq`](https://github.com/samtools/bcftools) is the executable check where its model and phase rules are comparable. Single-record paths are also compared with DuckVEP’s per-variant annotation, which is exact against VEP; the [contract](design/duckvep_haplotype_contract.md) lists the rules, the evidence and the named differences.

## Speed

Measured on one host (Intel i5-13500, cores pinned) with the Ensembl 116 GRCh38 model; the receipts below record the inputs, revisions and every run.

| Workload                                                           | DuckVEP                                                                           | Comparison                                                                                            |
|--------------------------------------------------------------------|-----------------------------------------------------------------------------------|-------------------------------------------------------------------------------------------------------|
| HG002 in-DB annotation (47.28M rows), 1 core                       | 3.4 s compact · 8.2 s rich · 16.0 s compact Parquet                               | [vep-rs 1.1.0](https://github.com/natera-open-source/vep-rs) (`avx2`): 23.2 s plain TSV (36.26M rows) |
| HG002 cold end-to-end on 1 core (rich joined Parquet vs plain TSV) | 33.7 s, 2.6 GiB peak (47.28M rows)                                                | `vep-rs 1.1.0`: 23.2 s, 0.8 GiB peak (36.26M rows)                                                    |
| HG002 public relation scaling (4,095,611 alleles), 1 vs 4 cores    | Compact: 1,216,759 → 4,380,333 alleles/s · Rich+HGVS: 164,608 → 584,169 alleles/s |                                                                                                       |
| HG002 whole haplotypes on 1 core, model load included              | 8.7 s from the CLI, 9.1 s from R                                                  | `bcftools csq` 17.1 s (`vep-rs`: unsupported)                                                         |
| Load the model                                                     | 0.55 s from a snapshot (1.3 GiB)                                                  | 2.33 s from relations (1.48 s on 8 threads)                                                           |

<figure>
<img src="benchmarks/figures/veprs-query-stages-1.png" alt="DuckVEP single-core query timings on 47.28M HG002 rows vs vep-rs 1.1.0" />
<figcaption aria-hidden="true">DuckVEP single-core query timings on 47.28M HG002 rows vs vep-rs 1.1.0</figcaption>
</figure>

On the 34,148,222 shared-transcript tuples of HG002, DuckVEP and `vep-rs 1.1.0` agree on 34,146,592 (99.995%); on the 1,630 disagreements, executable VEP 116 sides with **DuckVEP on 1,628 vs `vep-rs 1.1.0` on 2** (0 neither). In a full-genome composition query joining DeepVariant HG002 rich+HGVS annotations against ClinVar, ClinvArbitration, AlphaMissense, gene constraint, and Ensembl regulation, DuckVEP writes **88.4M rows in 28.8 s** (5.3 GiB peak RSS). Snapshots are memory-mapped so processes share pages, and native memory is enforced against a configurable budget.

Receipts: [vep-rs benchmark & capability matrix](benchmarks/benchmark_duckvep_vep_rs.md), [annotation throughput & composition](benchmarks/duckvep_throughput.md), [haplotypes against csq](benchmarks/data/haplotype_scale/hg002_2417ac9/), [model load](benchmarks/data/duckvep_model_load.csv), [multi-job scale runs](docs/scale-runner.md).

## Where it differs from VEP

Differences are recorded with a witness and a verdict (a VEP convention DuckVEP follows, a gap in DuckVEP, or a likely upstream erratum) in the [errata](ERRATA.md). The main ones:

- **Executable VEP is the oracle, not Ensembl’s published release files.** In release 116, `X/Y:276322 G>A` is published as `intergenic_variant`, while executable VEP emits three `5_prime_UTR_variant` rows per chromosome; DuckVEP follows the executable.
- **Breakends are evaluated one event at a time.** VEP 116’s buffered breakend path can drop valid transcript pairs in multi-chromosome batches, so the oracle runs with `--buffer_size 1`.
- **Structural events** use their nominal span, with no `--max_sv_size` cutoff; `CIPOS`/`CIEND` stay on the row as metadata.
- **Circular regions** use lifted intervals, so origin-crossing transcripts and features keep their overlaps and HGVS. VEP cannot check these; they are tested by rotation and against a linearized model.
- **Unknown is a value.** When a result can’t be computed (no reference sequence, a reference mismatch, an unsupported symbolic allele) the row says so with a status and reason.

Untested species and releases, and genomic or structural HGVS beyond the [exact-span profile](docs/structural-identity-hgvs.md), are outside the claim.

## From R

`Rduckvep` runs the same builders on your DuckDB connection: builder functions return SQL, and `rduckvep_annotate()` runs it and returns a data frame. Queries can read anything on that connection, TEMP tables included.

``` r
con <- Rduckvep::rduckvep_connect()
# After loading the model "grch38" and creating "annotatable" as above:
results <- Rduckvep::rduckvep_annotate(con, "annotatable", "grch38", hgvs = TRUE)
DBI::dbDisconnect(con, shutdown = TRUE)
```

## With the rest of the stack

DuckVEP needs no other extension, but it is meant to share a query with them: [DuckHTS](https://github.com/RGenomicsETL/duckhts) reads the VCF and [DuckClinVarbitration](https://github.com/RGenomicsETL/DuckClinVarbitration) supplies arbitrated ClinVar decisions. This example is not evaluated: it reads a cohort file of your own and needs DuckClinVarbitration.

``` sql
-- The model's regions under the VCF's own contig names: DuckHTS reads the header, and
-- duckhts_contig_key maps each name (chr1, chrM) to Ensembl's (1, MT). Breakend mates
-- written in ALT (A[chr2:200[) resolve through the same rows.
CREATE VIEW cohort_regions AS
SELECT seq_region, seq_region_name FROM src.model_regions
UNION
SELECT r.seq_region, h.id FROM read_hts_header('cohort.vcf.gz') h
JOIN src.model_regions r ON r.seq_region_name = duckhts_contig_key(h.id)
WHERE h.record_type = 'contig';

-- One row per ALT allele, read as VEP reads it (DuckHTS reads the VCF)
CREATE VIEW cohort AS SELECT * FROM read_bcf('cohort.vcf.gz');
CREATE TABLE alleles AS
SELECT * FROM query(duckvep_vcf_events_sql('cohort', 'cohort_regions'));
CREATE VIEW annotatable AS SELECT * FROM alleles WHERE event_status = 'ok' ORDER BY event_index;

-- High-impact consequences next to their arbitrated ClinVar decision
SELECT r.seq_region_name AS contig, e.source_pos, e.source_ref, e.source_alt,
       a.consequence, a.protein_hgvs, d.policy_classification, d.gold_stars
FROM query(duckvep_annotate_sql('annotatable', 'grch38', struct_pack(rich := true, hgvs := true))) a
JOIN annotatable e USING (event_index)
JOIN src.model_regions r USING (seq_region)
LEFT JOIN clinvar_vcf v                              -- DuckClinVarbitration
  ON v.assembly = 'GRCh38' AND v.contig = r.seq_region_name AND v.position = e.source_pos
 AND v.reference = e.source_ref AND v.alternate = e.source_alt
LEFT JOIN clinvar_policy_allele_decisions d USING (allele_id)
WHERE a.impact = 'HIGH';
```

`event_reason` says why a record was left out, for example a gVCF `A,<NON_REF>` record that VEP skips, or a contig the model does not have. The structural preparation builders (breakend identity, confidence bounds, structural HGVS, ExpansionHunter repeats) read the same `read_bcf` rows, with their typed `INFO_*` columns, once each row has an `event_index`.

## Documentation

- **Reference:** [SQL functions](docs/functions.md) with signatures, options, columns and checked examples; [R package](https://rgenomicsetl.github.io/DuckVEP/Rduckvep/); [C API hosts](docs/v2-host.md)
- **Design:** [implementation](design/duckvep.md); [haplotype contract](design/duckvep_haplotype_contract.md); [structural identity and HGVS](docs/structural-identity-hgvs.md); [corpus workflow](design/duckvep_corpus_workflow.md)
- **Evidence:** [conformance](benchmarks/duckvep_conformance.md) and its [harness](test/duckvep/conformance/README.md); [errata](ERRATA.md); [haplotypes](benchmarks/duckvep_haplotypes.md)
- **Performance:** [throughput](benchmarks/duckvep_throughput.md), [vep-rs comparison](benchmarks/benchmark_duckvep_vep_rs.md), [scale runner](docs/scale-runner.md)
- **Publishing:** [manual Hugging Face publication](docs/publishing-hugging-face.md)

The [project site](https://rgenomicsetl.github.io/DuckVEP/) publishes these pages.

## Origins

> Variant annotation take time, too much time, variant_myth try to solve this problem using modern and parallel tools.
>
> — [variant_myth](https://github.com/natir/variant_myth)

DuckVEP started from that sentence and asks the same question inside the database; thank you to variant_myth’s author for asking it. Correctness rests on two other projects whose executables make a runnable oracle possible: [Ensembl VEP](https://github.com/Ensembl/ensembl-vep) and, for whole haplotypes, [`bcftools csq`](https://github.com/samtools/bcftools). DuckVEP was developed inside [DuckHTS](https://github.com/RGenomicsETL/duckhts) and extracted with its Git history.

## License

GPL-2.0-or-later; see [LICENSE](LICENSE). Vendored htslib and cgranges keep their own licences. Ensembl data and VEP are © EMBL-EBI under their own terms.
