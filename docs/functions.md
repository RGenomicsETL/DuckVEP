# Function reference

The public SQL API for **DuckVEP 2.0.0 on released DuckDB 2.0.x**, grouped by task. The stable C API v1 build is the default and the community-submission profile. The optional [v2 preview host](v2-host.md) has different model and haplotype staging workflows; its release/default-switch gate is separate.

Start with the question you want to ask:

- **What does each allele change?** Load a [transcript model](#model-build-and-load), then use the [annotation builders](#annotation-sql-builders). Filter and join their results as ordinary relations.
- **What do variants do together?** Use [haplotype replay](#duckvep_haplotypes) for observed phase, or [bounded arrangements](#duckvep_haplotype_arrangements) for explicitly labelled diploid hypotheses.
- **How much memory can this job use?** Set the [native budget and worker limits](#resource-control) before loading models and running queries.

`scripts/check-function-docs.py` (`make check-function-docs`) checks this catalogue against `duckdb_functions()` and executes its examples. Internal `_duckvep_` and `__duckvep_` helpers are not public interfaces.

The `sql` examples use the fixture in [`test/data/duckvep/readme.sql`](../test/data/duckvep/readme.sql), in page order: later examples use tables created by earlier ones. Blocks marked `sql no-run` are illustrative fragments or need external data.

## Conventions

**Builders return SQL text.** Most of the functions ending in `_sql` are scalar functions that return a SQL string, not rows. The string is executed in the caller's connection with `query()`, so the relations you name stay visible, including temporary tables and uncommitted rows:

```sql no-run
FROM query(duckvep_annotate_sql('demo_events', 'demo', {hgvs: true}))
```

**Relation names are strings.** The builders quote them: a name may be qualified with one schema (`schema.table`), and quotes inside a name are escaped. An empty name, a NULL name or an invalid qualified name is an error.

**Options go in a trailing STRUCT.** Optional settings are the fields of one final STRUCT argument (`{hgvs: true}` or `struct_pack(hgvs := true)`), never named function parameters: the stable DuckDB C API used by this extension has no named scalar arguments, so `hgvs := true` written as a bare argument does not bind. An unknown field, or a field with the wrong type, is an error that names the option. A field set to NULL keeps the default. A builder that takes no options rejects any field.

**Table functions take named parameters.** `duckvep_model_load` and `duckvep_haplotypes` use ordinary `name := value` parameters (`duckvep_coding_calls` takes two positional arguments). On v1, query-taking model and haplotype functions read through a private connection to the same database: their inputs must be committed permanent relations. Caller TEMP tables and uncommitted rows remain usable by the SQL builders executed in the caller's connection, but not by these private-query functions.

**Unknown is a value.** When a result cannot be computed (a missing reference sequence, a reference mismatch, an unsupported allele) the row carries a status and a reason instead of a guess.

**Positions** are one-based unless a column name ends in `0`, which marks a zero-based coordinate.

## Index

| Section | Function | Kind | Purpose |
| --- | --- | --- | --- |
| [Model: build and load](#model-build-and-load) | [`duckvep_vep_cache_transcripts`](#duckvep_vep_cache_transcripts) | table | Read the transcripts of a VEP cache directory, with exons, mapper pairs, attributes and edited sequences. |
| | [`duckvep_ensembl_regions_sql`](#duckvep_ensembl_regions_sql) | scalar | SQL that turns an Ensembl core schema and a tiled FASTA into the regions relation. |
| | [`duckvep_ensembl_transcripts_sql`](#duckvep_ensembl_transcripts_sql) | scalar | SQL that builds the transcripts relation, with CDS and flank sequence and exons. |
| | [`duckvep_ensembl_regulation_features_sql`](#duckvep_ensembl_regulation_features_sql) | scalar | SQL that builds regulatory and motif features from an Ensembl funcgen schema. |
| | [`duckvep_model_receipt_sql`](#duckvep_model_receipt_sql) | scalar | SQL that summarizes a prepared model with counts and content hashes. |
| | [`duckvep_model_load`](#duckvep_model_load) | table | Compile relations into a named, immutable, resident model. |
| | [`duckvep_model_drop`](#duckvep_model_drop) | scalar | Unload a model and return its memory. |
| | [`duckvep_model_save`](#duckvep_model_save) | scalar | Write a loaded model to a snapshot file. |
| | [`duckvep_model_restore`](#duckvep_model_restore) | scalar | Load a model by mapping a snapshot file. |
| [Annotation: SQL builders](#annotation-sql-builders) | [`duckvep_vcf_events_sql`](#duckvep_vcf_events_sql) | scalar | SQL that turns VCF records in `read_bcf` shape into the events relation, as VEP reads them. |
| | [`duckvep_annotate_sql`](#duckvep_annotate_sql) | scalar | SQL that annotates a relation of alleles with consequences, impact and HGVS. |
| | [`duckvep_annotate_projected_sql`](#duckvep_annotate_projected_sql) | scalar | SQL that annotates ordered small variants and returns projected-edit facts. |
| | [`duckvep_transcript_projection_sql`](#duckvep_transcript_projection_sql) | scalar | SQL that presents transcript positions, codons and peptides for annotated events. |
| [Loss of function](#loss-of-function) | [`duckvep_lof_sql`](#duckvep_lof_sql) | scalar | SQL that derives LOFTEE's HC/LC loss-of-function call, filters and flags from annotation rows. |
| [Structural and repeat preparation](#structural-and-repeat-preparation) | [`duckvep_prepare_sv_geometry_sql`](#duckvep_prepare_sv_geometry_sql) | scalar | SQL that normalizes VCF structural geometry and insertion provenance. |
| | [`duckvep_prepare_breakend_pairs_sql`](#duckvep_prepare_breakend_pairs_sql) | scalar | SQL that validates BND mate and event identity. |
| | [`duckvep_prepare_breakend_fusion_sql`](#duckvep_prepare_breakend_fusion_sql) | scalar | SQL that joins BND identity with endpoint genes. |
| | [`duckvep_prepare_structural_hgvs_sql`](#duckvep_prepare_structural_hgvs_sql) | scalar | SQL that describes exact-span DEL, DUP and INV alleles as genomic HGVS. |
| | [`duckvep_prepare_expansionhunter_sql`](#duckvep_prepare_expansionhunter_sql) | scalar | SQL that prepares ExpansionHunter v5 repeat alleles. |
| | [`duckvep_repeat_alleles`](#duckvep_repeat_alleles) | scalar | Expand ordered repeat units and counts into reference and alternate sequences. |
| [Haplotypes](#haplotypes) | [`duckvep_phase_call`](#duckvep_phase_call) | scalar | Assign genotype slots to haplotype lanes and phase sets. |
| | [`duckvep_coding_transcripts`](#duckvep_coding_transcripts) | scalar | List the transcripts whose coding sequence a VCF record overlaps. |
| | [`duckvep_coding_calls`](#duckvep_coding_calls) | table | Read a VCF or BCF into the calls of `duckvep_haplotypes`, decoding only records that touch coding sequence. |
| | [`duckvep_haplotypes`](#duckvep_haplotypes) | table | Replay phased calls into whole-haplotype CDS, protein and consequence rows. |
| | [`duckvep_haplotype_arrangements`](#duckvep_haplotype_arrangements) | table | Enumerate and replay bounded diploid phase hypotheses, retaining original call identity. |
| [Geometry and helpers](#geometry-and-helpers) | [`duckvep_allele_geometry`](#duckvep_allele_geometry) | scalar | Normalized coordinates of one small allele. |
| | [`duckvep_breakend_geometry`](#duckvep_breakend_geometry) | scalar | Parse a breakend ALT into its mate coordinate and replacement sequence. |
| [Resource control](#resource-control) | [`duckvep_native_budget`](#duckvep_native_budget) | table | Report native memory use per owner. |
| | [`duckvep_native_budget_set`](#duckvep_native_budget_set) | scalar | Set the process-wide native memory ceiling. |
| | [`duckvep_native_budget_reset_high_water`](#duckvep_native_budget_reset_high_water) | scalar | Restart the high-water marks. |
| | [`duckvep_worker_limits_set`](#duckvep_worker_limits_set) | scalar | Set the annotation worker count and per-worker byte limits. |
| [Vocabulary](#vocabulary) | [`duckvep_so_terms`](#duckvep_so_terms) | table | The Sequence Ontology terms, bit positions, impacts and ranks. |

---

## Model: build and load

An Ensembl release is compiled once into an immutable, resident transcript model that annotation functions then read by name. A model is loaded from ordinary relations: regions, transcripts (with their CDS and flanking sequence) and exons. In production the relations come from an Ensembl core database through the three `duckvep_ensembl_*_sql` builders; the examples here use the one-transcript fixture from `test/data/duckvep/readme.sql`.

Prebuilt human models are published in the [duckvep-models](https://huggingface.co/datasets/RgenomicsETL/duckvep-models) dataset on Hugging Face; its card gives the load queries for [`duckvep_model_load`](#duckvep_model_load).

A model can also be built from a VEP cache: [`duckvep_vep_cache_transcripts`](#duckvep_vep_cache_transcripts) reads the cache, `scripts/vep_cache_core_input.sql` presents it as the core schema that the builders read, and `scripts/build_cache_model.R` runs the build (`--transcripts ensembl`, `--transcripts refseq`, or `--transcripts merged` for a single Ensembl + RefSeq merged model carrying `transcript_source` in `transcript_metadata`).

<a id="duckvep_vep_cache_transcripts"></a>

### duckvep_vep_cache_transcripts

Reads the transcript region files of a VEP cache directory (`SPECIES/VERSION`, the directory that holds `info.txt` and one subdirectory per sequence region) and returns one row per transcript. Region files are the `<start>-<end>.gz` files of each region subdirectory; variant, regulation and other files are ignored. Each file is a gzip-compressed Perl Storable image in network order, as VEP writes it; a Sereal cache, a native byte order image or a Storable opcode that VEP does not write is an error. Files are read one at a time in region-name and window order, with the bundled HTSlib, and decoded into memory that is released before the next file. Every length and back-reference is checked against the image, so a malformed file ends the scan with an error that names the file and byte offset.

VEP stores a transcript in every window it overlaps. The scan returns the first copy and skips the later copies with the same region, dbID and `_source_cache`; a later copy with other coordinates is an error. Transcripts without a stable identifier are skipped, as VEP skips them.

Signature:

```text
duckvep_vep_cache_transcripts(directory VARCHAR, transcripts := 'ensembl') -> TABLE
```

Parameters:

| Parameter | Description |
| --- | --- |
| `directory` | The cache directory, for example `~/.vep/homo_sapiens_refseq/116_GRCh38`. |
| `transcripts` | `'ensembl'` (default) returns every transcript. `'refseq'` applies the selection of VEP `--refseq`: the stable identifier or the display xref label must look like a RefSeq accession (`^[A-Z]{2}_[0-9]`), and on `MT` a four-digit or `(rna-)?[A-Z0-9]{3,}` identifier is also kept. `'merged'` applies that test to the transcripts whose `source_cache` is `RefSeq`, as VEP `--merged` does. |

Returns: region columns `seq_region_name`, `region_file` (the file of the returned copy), `seq_region_length`, `circular`, `coord_system_name`, `coord_system_version`, `coord_system_rank`; transcript columns `transcript_id` (the source database dbID), `stable_id`, `version`, `transcript_start`, `transcript_end`, `strand`, `biotype`, `source`, `source_cache`, `is_canonical`, `gene_stable_id`, `gene_version`, `gene_symbol`, `ccds`; translation columns `translation_id`, `translation_stable_id`, `translation_version`, `translation_start`, `translation_end` (offsets in the start and end exon), `translation_start_exon`, `translation_end_exon` (exon ranks); the coding bounds in the cDNA VEP uses, `cdna_coding_start` and `cdna_coding_end`; `codon_table`; `bam_edit_status`; the sequences VEP serialised, `spliced_seq` (cDNA, with RNA edits applied), `translateable_seq` (CDS) and `peptide`; and four lists of structs: `exons` (`rank`, `stable_id`, `exon_start`, `exon_end`, `strand`, `phase`, `end_phase`), `mapper_pairs` (the cDNA to genome pairs of the transcript mapper: `cdna_start`, `cdna_end`, `genomic_start`, `genomic_end`, `ori`), `attributes` (`code`, `value`) and `translation_edits` (`code`, `edit_start`, `edit_end`, `alt_seq`). A value that the cache does not hold is NULL. The scan runs on one thread.

```sql
SELECT stable_id, len(exons) AS exons, cdna_coding_start, cdna_coding_end
FROM duckvep_vep_cache_transcripts('test/data/vep_cache/good/1_TEST', transcripts := 'refseq')
ORDER BY transcript_id;
```

<a id="duckvep_ensembl_regions_sql"></a>

### duckvep_ensembl_regions_sql

Builds the SQL that produces the region relation for an assembly from an Ensembl core schema and a table of reference sequence chunks.

Signatures:

```text
duckvep_ensembl_regions_sql(core_schema VARCHAR, reference_chunks_table VARCHAR, assembly VARCHAR) -> VARCHAR
duckvep_ensembl_regions_sql(core_schema VARCHAR, reference_chunks_table VARCHAR, assembly VARCHAR, options STRUCT) -> VARCHAR
```

Parameters:

| Parameter | Description |
| --- | --- |
| `core_schema` | Schema holding the Ensembl core tables. |
| `reference_chunks_table` | Relation with columns `chrom`, `start`, `end` and `seq`, for example from `fasta_nuc(..., include_seq := true)`. |
| `assembly` | Assembly name, for example `'GRCh38'`. |

Options: `species_id` (INTEGER, default 1) selects the species in a multi-species core schema.

Returns: a SQL string. The relation it produces has the columns `seq_region` UINTEGER (dense region ordinal), `seq_region_name` VARCHAR, `sequence_length` UBIGINT, `circular` BOOLEAN, `source_seq_region_id` BIGINT, `source_coord_system_id` BIGINT, `coord_system_name` VARCHAR and `coord_system_rank` BIGINT. The Ensembl compiler requires each region to match a reference region of the same name and length.

```sql
CREATE TABLE prepared_regions AS
SELECT * FROM query(duckvep_ensembl_regions_sql(
  'duckvep_core', 'duckvep_reference_chunks', 'GRCh38'));
```

<a id="duckvep_ensembl_transcripts_sql"></a>

### duckvep_ensembl_transcripts_sql

Builds the SQL that produces the transcript relation, including CDS, pre- and post-CDS transcript flank sequence and the exon list, from an Ensembl core schema and reference chunks.

Signatures:

```text
duckvep_ensembl_transcripts_sql(core_schema VARCHAR, reference_chunks_table VARCHAR, assembly VARCHAR) -> VARCHAR
duckvep_ensembl_transcripts_sql(core_schema VARCHAR, reference_chunks_table VARCHAR, assembly VARCHAR, options STRUCT) -> VARCHAR
```

Parameters are those of [`duckvep_ensembl_regions_sql`](#duckvep_ensembl_regions_sql). Options: `species_id` (INTEGER, default 1).

Returns: a SQL string. The relation it produces carries the model transcript columns (`transcript_index`, `seq_region`, `transcript_start`, `transcript_end`, `strand`, `gene_index`, `transcript_flags`, `cds_start`, `cds_end`, `cds_sequence`, `codon_table`, `pre_cds_sequence`, `post_cds_sequence`) followed by source identity and metadata columns (`seq_region_name`, `sequence_length`, `source_seq_region_id`, `source_transcript_id`, `transcript_stable_id`, `transcript_version`, `transcript_biotype`, `mane_select_refseq`, `mane_plus_clinical_refseq`, `source_gene_id`, `gene_stable_id`, `gene_version`, `gene_biotype`, `source_translation_id`, `translation_stable_id`, `translation_version`, `sequence_withheld_reason`), the list columns `exons`, `mature_mirna_regions` and `peptide_edits`, and `circular` and `origin_crossing` flags. Stable identifiers stay DuckDB columns; the resident model holds only numeric ordinals.

```sql
CREATE TABLE prepared_transcripts AS
SELECT * FROM query(duckvep_ensembl_transcripts_sql(
  'duckvep_core', 'duckvep_reference_chunks', 'GRCh38'));
```

<a id="duckvep_ensembl_rna_edits_sql"></a>

### duckvep_ensembl_rna_edits_sql

Builds a typed transcript SeqEdit query from an Ensembl core schema and a prepared transcripts relation, which must carry `transcript_index`, `source_transcript_id` and the spliced `cdna_sequence` the edits apply to. The original raw-cDNA coding start/end (`UBIGINT`) and explicit genetic code (`UTINYINT`) travel with each programme; the producer must supply all three together. Optional compatibility CDS/code columns may be NULL. SeqEdit coordinates refer to original cDNA, not edited CDS. The query's two source names must be nonempty; its optional options STRUCT is currently unsupported.

```sql
SELECT left(duckvep_ensembl_rna_edits_sql(
  'duckvep_core', 'prepared_transcripts'), 120) AS query_prefix;
```

<a id="duckvep_ensembl_regulation_features_sql"></a>

### duckvep_ensembl_regulation_features_sql

Builds the SQL that produces regulatory-feature and motif-feature rows from an Ensembl funcgen schema, aligned to a prepared regions relation. Epigenetically modified regions (EMAR) are removed, as VEP 116 does before it builds regulatory overlap objects.

Signatures:

```text
duckvep_ensembl_regulation_features_sql(funcgen_schema VARCHAR, regions_table VARCHAR) -> VARCHAR
duckvep_ensembl_regulation_features_sql(funcgen_schema VARCHAR, regions_table VARCHAR, options STRUCT) -> VARCHAR
```

Parameters: `funcgen_schema` is the Ensembl funcgen schema and `regions_table` the prepared regions relation. This builder accepts no options; a non-empty STRUCT is an error.

Returns: a SQL string. The relation it produces has the hot columns `regulation_feature_index` UINTEGER, `seq_region` UINTEGER, `feature_start` UINTEGER, `feature_end` UINTEGER, `strand` TINYINT and `feature_kind` UTINYINT (1 for a RegulatoryFeature, 2 for a MotifFeature), and metadata columns `feature_class`, `source_feature_table`, `source_feature_id`, `stable_id`, `source_feature_type_id`, `source_binding_matrix_id`, `source_regulatory_build_id`, `feature_name`, `feature_so_accession`, `feature_so_term`, `score`, `circular` and `origin_crossing`. Only the hot columns enter the resident model, through `interval_feature_query` of [`duckvep_model_load`](#duckvep_model_load).

```sql
CREATE TABLE prepared_regulation AS
SELECT * FROM query(duckvep_ensembl_regulation_features_sql(
  'duckvep_funcgen', 'prepared_regions'));
```

<a id="duckvep_model_receipt_sql"></a>

### duckvep_model_receipt_sql

Builds the SQL that summarizes a prepared model as one receipt row: source identity, counts and content hashes. A reused model can be checked by reproducing its stored receipt. `model_sha256` has a fixed definition over the declared model rows, so external relations keyed on it (such as MANE mapped to GRCh37) keep joining. `topology_sha256` hashes region topology and `rna_sha256` the transcripts' cDNA and original RNA coding authority (NULL when the model has neither). The receipt commits to supplied content, not independently verified biological correctness.

Signatures:

```text
duckvep_model_receipt_sql(regions_table, transcripts_table, source_name, source_version, assembly,
                          source_manifest_sha256, reference_sha256, transcript_filter) -> VARCHAR
duckvep_model_receipt_sql(regions_table, transcripts_table, source_name, source_version, assembly,
                          source_manifest_sha256, reference_sha256, transcript_filter, options STRUCT) -> VARCHAR
```

All eight required parameters are VARCHAR. `regions_table` and `transcripts_table` name the prepared relations. `source_name`, `source_version` and `assembly` identify the source (for example `'Ensembl'`, `'116'`, `'GRCh38'`). `source_manifest_sha256` and `reference_sha256` are digests supplied by the caller, and `transcript_filter` describes the transcript selection.

Options: `regulation_features_table` (VARCHAR) names a prepared regulation relation to include in the counts.

Returns: a SQL string. The relation it produces has one row with `source_name`, `source_version`, `assembly`, `source_manifest_sha256`, `reference_sha256`, `transcript_filter`, `model_sha256`, `region_count`, `reference_base_count`, `transcript_count`, `gene_count`, `coding_transcript_count`, `sequence_backed_transcript_count`, `sequence_withheld_transcript_count`, `exon_membership_count`, `cds_base_count`, `mature_mirna_transcript_count`, `mature_mirna_segment_count`, `peptide_edit_count`, `transcript_flank_base_count`, `regulation_feature_count`, `regulatory_region_count`, `motif_feature_count`, `circular_region_count`, `circular_regions`, `topology_sha256` and `rna_sha256`.

```sql
SELECT region_count, transcript_count, gene_count, model_sha256
FROM query(duckvep_model_receipt_sql(
  'prepared_regions', 'prepared_transcripts',
  'Ensembl', '116', 'GRCh38',
  repeat('a', 64), repeat('b', 64), 'fixture transcripts',
  {regulation_features_table: 'prepared_regulation'}));
```

<a id="duckvep_model_load"></a>

### duckvep_model_load

Reads relations through a private connection, validates and narrows every value, builds independent transcript and regulation/motif interval indexes, and only then publishes the named immutable model. A failed load publishes nothing. Several models can coexist in one database instance. Ordinals are meaningful only within their model.

Signature:

```text
duckvep_model_load(name VARCHAR, regions_query VARCHAR, transcripts_query VARCHAR, exons_query VARCHAR
                   [, transcript_coverage_complete := BOOLEAN]
                   [, interval_feature_query := VARCHAR]
                   [, peptide_edit_query := VARCHAR]
                   [, mature_mirna_query := VARCHAR]
                   [, rna_edit_query := VARCHAR]
                   [, reference_fasta := VARCHAR]) -> TABLE(loaded BOOLEAN)
```

Parameters (positional):

| Parameter | Description |
| --- | --- |
| `name` | Non-empty model name. Loading an existing name is an error. |
| `regions_query` | A SELECT returning `seq_region`, and optionally `sequence_length`, `seq_region_name` and `circular`. |
| `transcripts_query` | A SELECT returning the 11 CDS-only columns, the 13-column form ending in `pre_cds_sequence` and `post_cds_sequence`, or 14 columns with a final `cdna_sequence`. Complete flanks resolve length-changing edits that cross the CDS start or end; otherwise those return `missing_transcript_flank`. Complete exon-spliced cDNA supports bounded noncoding RNA replay. |
| `exons_query` | A SELECT returning `transcript_index`, `exon_start`, `exon_end`, `exon_cdna_start`, `exon_cdna_end`, `phase` and `end_phase`. |

Named parameters:

| Name | Type | Description |
| --- | --- | --- |
| `transcript_coverage_complete` | BOOLEAN | Default false. Only a model loaded with true reports `intergenic_variant` where no loaded transcript lies; a partial model returns an unresolved result there. NULL is an error. |
| `interval_feature_query` | VARCHAR | Regulatory and motif features: feature ordinal, region ordinal, inclusive start, inclusive end and kind (1 RegulatoryFeature, 2 MotifFeature), ordered by region, start and ordinal. |
| `peptide_edit_query` | VARCHAR | Curated peptide edits: transcript ordinal, one-based protein position and an uppercase replacement amino acid, unique and ordered by transcript and position. An optional fourth `edit_code` column carries `_selenocysteine`, `_stop_codon_rt`, `initial_met` or `amino_acid_sub` for conditional prediction. Three-column metadata remains reference-peptide compatible but does not qualify for conditional prediction. |
| `mature_mirna_query` | VARCHAR | Mature miRNA ranges: transcript ordinal, inclusive genomic start and end, ordered by transcript and start. |
| `rna_edit_query` | VARCHAR | Optional typed transcript SeqEdit records, including the original raw-cDNA coding start/end (`UBIGINT`) and explicit genetic code (`UTINYINT`). The three coding-authority fields are all present or all absent; checked narrowing stores coordinates in owned 32-bit arrays. Only fixed-map nonoverlapping equal-length programmes qualify for conditional peptide replay. |
| `reference_fasta` | VARCHAR | Path to an indexed reference FASTA. Needed to shift and render HGVS notation. Requires `seq_region`, `sequence_length` and `seq_region_name` in the region query. |

A NULL value for an optional query or the FASTA path is the same as omitting it. Without a reference FASTA, HGVS fields that need flanking sequence come back with a `missing_reference` reason (see [`duckvep_annotate_sql`](#duckvep_annotate_sql)).

Returns: one row, `loaded BOOLEAN`. A load that exceeds the native budget publishes nothing and leaves every loaded model usable.

```sql
SELECT loaded FROM duckvep_model_load('demo',
  'SELECT * FROM readme_regions ORDER BY seq_region',
  'SELECT * FROM readme_transcripts ORDER BY seq_region, transcript_start',
  'SELECT * FROM readme_exons ORDER BY transcript_index, exon_start');
```

<a id="duckvep_model_drop"></a>

### duckvep_model_drop

Unloads a named model and returns its model and index bytes to the native budget.

Signature:

```text
duckvep_model_drop(name VARCHAR) -> BOOLEAN
```

Returns true when the model was dropped. Returns false when the model is absent or a table function or annotation chunk is using it. An empty name is an error.

Annotation builders capture the model's generation once per query and check it when each chunk acquires the model. A drop or reload before a later chunk fails with `the model was dropped or reloaded while the query ran`. The query cannot mix rows from different model generations. Changes after the final annotation chunk do not invalidate results already computed.

```sql
SELECT loaded FROM duckvep_model_load('scratch',
  'SELECT * FROM readme_regions ORDER BY seq_region',
  'SELECT * FROM readme_transcripts ORDER BY seq_region, transcript_start',
  'SELECT * FROM readme_exons ORDER BY transcript_index, exon_start');
SELECT duckvep_model_drop('scratch') AS dropped,
       duckvep_model_drop('scratch') AS dropped_again;
```

<a id="duckvep_model_save"></a>

### duckvep_model_save

Writes a loaded model to a snapshot file: the model's native arrays as they are in memory, with a header and a checksum. A snapshot is the fast way to load the same model again, in this process or another one (see [`duckvep_model_restore`](#duckvep_model_restore)).

Signature:

```text
duckvep_model_save(name VARCHAR, path VARCHAR) -> BOOLEAN
```

Returns true. The file is written beside its target and renamed, so a reader never sees a partial snapshot. An unknown model name, an empty name or path, and a file that cannot be written are errors. A snapshot records the path of the model's reference FASTA, not its bytes. It is tied to the DuckVEP build that wrote it: a build with a different model layout refuses it, and the model is then loaded from its relations again.

```sql
SELECT duckvep_model_save('demo', 'demo.dvsnap') AS saved;
```

<a id="duckvep_model_restore"></a>

### duckvep_model_restore

Loads a model from a snapshot written by [`duckvep_model_save`](#duckvep_model_save). The file is mapped read-only instead of copied, so restoring costs only the validation passes ([measured times](../benchmarks/data/duckvep_model_load.csv)), and every process that restores the same file shares one copy of it in memory.

Signature:

```text
duckvep_model_restore(name VARCHAR, path VARCHAR) -> BOOLEAN
```

Returns true once the model is published under `name`. A snapshot is not trusted: the header, the section bounds and a checksum of every byte are verified, the region and coordinate rules of the relation load are checked again, the kernel validates the model as it does for a relation load, and the reference FASTA named by the snapshot is opened and checked against the regions. A file that fails any of these publishes nothing and is an error, as are a name that is already loaded and a snapshot that does not fit the native budget. The mapped bytes are charged to the `model` owner of the budget. The snapshot file must stay unchanged while a model restored from it is loaded.

```sql
SELECT duckvep_model_restore('demo_restored', 'demo.dvsnap') AS restored;
SELECT duckvep_model_drop('demo_restored') AS dropped;
```

---

## Annotation: SQL builders

Annotation runs as SQL emitted by a builder and executed with `query()`. The event relation stays in the caller's transaction. [`duckvep_vcf_events_sql`](#duckvep_vcf_events_sql) builds that relation from VCF records; the three annotation builders after it read it.

**Events relation.** One row per ALT allele, already in global coordinate order (the builder never hides an `ORDER BY`; input that is out of order is rejected by the native sorted-stream checks) with the columns:

| Column | Description |
| --- | --- |
| `event_index` | Unsigned identity, used to join results back to the source rows. |
| `seq_region` | Model-local region ordinal. |
| `position` | One-based position: VCF `POS` for a small variant or a breakend; for a symbolic structural event, the first base of VEP's feature, `POS + 1`. |
| `reference`, `alternate` | Literal REF and ALT alleles. |
| `end_position`, `structural_type`, `copy_change` | Nullable single-locus structural span, type and copy direction. An `INS` row with `end_position = position` is the interbase site after that base, unless `structural_geometry` is `POINT`. An `INS` row with a wider interval is the VEP insertion span. |
| `structural_geometry` | Optional. `POINT` represents a one-base `INS` feature at `position`. The end must equal the position. A NULL or absent value uses the interbase or span geometry above. |
| `mate_seq_region`, `mate_position` | Nullable mate coordinates for a paired breakend. |

The relation is classified as a small variant, an exact structural event or a paired breakend, and dispatched to the matching native lane. Wide provenance (genotypes, raw ALT, confidence intervals) stays in the caller's table and is joined back by `event_index`.

The examples use seven variants across the fixture transcript, from the 5' UTR to the intron:

```sql
CREATE TABLE demo_events AS
SELECT row_number() OVER (ORDER BY position, alternate)::UBIGINT AS event_index,
       1::UINTEGER AS seq_region, position::UBIGINT AS position, reference, alternate,
       NULL::UBIGINT AS end_position, NULL::VARCHAR AS structural_type,
       NULL::VARCHAR AS copy_change, NULL::UINTEGER AS mate_seq_region,
       NULL::UBIGINT AS mate_position
FROM (VALUES (110, 'C', 'T'), (124, 'T', 'C'), (125, 'A', 'G'), (130, 'C', 'CA'),
             (134, 'C', 'A'), (151, 'G', 'A'), (175, 'A', 'G')) v(position, reference, alternate);
```

<a id="duckvep_vcf_events_sql"></a>

### duckvep_vcf_events_sql

Builds the SQL that turns VCF records into the events relation, one row per ALT allele, sorted and numbered for the annotation builders. It reads the records as VEP 116 does (`Parser::VCF` and ensembl-io `BaseVCF4`), so a symbolic structural record starts at `POS + 1`.

Signatures:

```text
duckvep_vcf_events_sql(records VARCHAR, regions VARCHAR) -> VARCHAR
duckvep_vcf_events_sql(records VARCHAR, regions VARCHAR, options STRUCT) -> VARCHAR
```

Parameters: `records` names a relation with the columns of DuckHTS `read_bcf`: `CHROM`, `POS`, `REF` and `ALT` (`VARCHAR[]`), and optionally `ID`, `INFO_END`, `INFO_SVTYPE` and `INFO_SVLEN`. Column names match in any letter case; other columns are not read. `read_bcf` exposes only INFO keys that the header declares. `regions` names a relation with `seq_region` and `seq_region_name`; contig names match exactly, extra rows are aliases, and a name with two regions is ambiguous. The options STRUCT takes no fields. A NULL or invalid name is an error.

Rules:

- A record is structural when its alleles are not all `A`, `C`, `G` and `T` and it has `INFO/SVTYPE` or an ALT such as `<...>` or a breakend (`<*>` alone is not one). Other records are small variants: each ALT, including `*` and `<*>`, keeps `POS`, `REF` and its ALT.
- A single-ALT symbolic record of type DEL, DUP, `DUP:TANDEM` (TDUP), INV, INS or CNV starts at `POS + 1`. Its end is `POS + |SVLEN|`, `INFO/END`, or its start, in that order. INS includes subtypes such as `<INS:ME:ALU>`. A one-base INS feature has `structural_geometry = 'POINT'`. An INS that ends at `POS` is the interbase site after `POS`. `copy_change` is LOSS for DEL, GAIN for DUP and TDUP, NEUTRAL for INV and UNKNOWN otherwise.
- A single-ALT paired breakend keeps `POS`; the mate comes from the ALT through [`duckvep_breakend_geometry`](#duckvep_breakend_geometry).

Returns: the events columns, then `event_kind` (`small_variant`, `structural_variant` or `breakend`), `event_status` (`ok` or `unsupported`), `event_reason`, and the source `source_chrom`, `source_pos`, `source_id`, `source_ref`, `source_alt` and one-based `alt_index`. Rows are in `event_index` order: `ok` rows by `seq_region` and `position`, then the others.

An `unsupported` row keeps its source columns and has NULL event columns, so passing it to an annotation builder is an error. `event_reason` is one of `contig_not_in_model`, `ambiguous_contig`, `invalid_position`, `no_alternate_allele`, `missing_reference`, `multiallelic_structural_record` (VEP makes one feature for the record; a gVCF `A,<NON_REF>` record is one, and VEP skips it), `single_breakend`, `mate_contig_not_in_model`, `malformed_breakend`, `literal_alleles_with_svtype`, `unsupported_symbolic_allele` (for example `<DEL:ME:ALU>` or `<CN0>`), `unsupported_structural_type`, `invalid_end`, `invalid_svlen`, `incomplete_deletion` (VEP skips it), `empty_span` and `invalid_span`.

Annotate the `ok` rows:

```sql
CREATE TABLE vcf_regions AS SELECT 1::UINTEGER AS seq_region, 'chrDuck' AS seq_region_name;
CREATE TABLE vcf_records AS SELECT * FROM (VALUES
  ('chrDuck', 124::BIGINT, 'snv', 'T', ['C', '*'], NULL::INTEGER, NULL::VARCHAR, NULL::INTEGER[]),
  ('chrDuck', 139, 'del', 'A', ['<DEL>'], 160, 'DEL', NULL),
  ('chrDuck', 180, 'cnv', 'G', ['<DEL>', '<DUP>'], 190, 'CNV', NULL),
  ('chr9', 5, 'elsewhere', 'A', ['G'], NULL, NULL, NULL)
) t("CHROM", "POS", "ID", "REF", "ALT", "INFO_END", "INFO_SVTYPE", "INFO_SVLEN");
CREATE TABLE vcf_events AS SELECT * FROM query(duckvep_vcf_events_sql('vcf_records', 'vcf_regions'));
SELECT event_index, source_id, source_alt, position, end_position, event_status, event_reason
FROM vcf_events ORDER BY event_index;
```

```sql
CREATE VIEW vcf_events_ok AS SELECT * FROM vcf_events WHERE event_status = 'ok' ORDER BY event_index;
SELECT e.source_id, e.source_alt, a.consequence
FROM query(duckvep_annotate_sql('vcf_events_ok', 'readme', {rich: true})) a
JOIN vcf_events_ok e USING (event_index)
ORDER BY e.event_index;
```

With DuckHTS loaded, the records relation can be `read_bcf` itself:

```sql no-run
CREATE VIEW cohort AS SELECT * FROM read_bcf('cohort.vcf.gz');
CREATE TABLE cohort_events AS SELECT * FROM query(duckvep_vcf_events_sql('cohort', 'grch38_regions'));
```

<a id="duckvep_annotate_sql"></a>

### duckvep_annotate_sql

Builds the SQL that annotates every allele of an events relation against a loaded model, one row per allele and overlapping transcript or feature. The result is typed columns, not text: Sequence Ontology consequences, impact, cDNA/CDS/protein positions, amino acids, nonsense-mediated decay (NMD) prediction and, on request, HGVS.

Signatures:

```text
duckvep_annotate_sql(events_table VARCHAR, model_name VARCHAR) -> VARCHAR
duckvep_annotate_sql(events_table VARCHAR, model_name VARCHAR, options STRUCT) -> VARCHAR
```

Parameters: `events_table` names the events relation and `model_name` a loaded model. A NULL argument is an error.

Options:

| Option | Type | Default | Description |
| --- | --- | --- | --- |
| `hgvs` | BOOLEAN | false | Also compute transcript and protein HGVS. |
| `rich` | BOOLEAN | false | Fill the decoded text columns (`consequence`, `impact`, `region`, amino acids, `nmd_prediction`, `overlap_object`, `duckvep_status`, `duckvep_reason`). The compact form leaves them NULL and reports numeric codes only. |
| `upstream_distance` | INTEGER | 5000 | Bases upstream of a transcript in which it is still a candidate. 0 disables the direction. |
| `downstream_distance` | INTEGER | 5000 | The same, downstream. |

The distances extend candidate admission beyond transcript endpoints. They do not cap an allele span or clip an event that overlaps a transcript.

Returns: the same fixed columns for all three event families.

| Columns | Description |
| --- | --- |
| `event_index` UBIGINT, `duckvep_event_kind` VARCHAR | Event identity and event family (`small_variant` for literal small alleles). |
| `transcript_index` UINTEGER, `gene_index` UINTEGER | Overlapped transcript and gene ordinals. |
| `consequence_mask` UBIGINT, `region_mask` UINTEGER, `impact_code` UTINYINT, `status_code` UTINYINT, `reason_code` UTINYINT | Numeric results. Decode `consequence_mask` with [`duckvep_so_terms`](#duckvep_so_terms). |
| `cdna_position`, `cds_position`, `protein_position` UINTEGER | Projected positions. |
| `reference_amino_acid_code`, `alternate_amino_acid_code` UTINYINT | Numeric amino acids. |
| `nmd_prediction_code` UTINYINT, `nmd_escape_reasons` UTINYINT | Numeric NMD result and escape reasons. |
| `regulation_feature_index` UINTEGER, `overlap_object_code` UTINYINT | Overlapped regulation or motif feature, when the model has one. |
| `transcript_hgvs`, `protein_hgvs` VARCHAR, `hgvs_shift` UINTEGER | HGVS text and shift, when `hgvs` is true. |
| `transcript_hgvs_status`, `transcript_hgvs_reason`, `protein_hgvs_status`, `protein_hgvs_reason` VARCHAR | Status and reason of each HGVS string. |
| `consequence`, `impact`, `region`, `reference_amino_acid`, `alternate_amino_acid`, `nmd_prediction` VARCHAR | Decoded text (with `rich`). |
| `nmd_escape_intronless`, `nmd_escape_early_cds`, `nmd_escape_last_exon`, `nmd_escape_penultimate_exon_end` BOOLEAN | Each NMD escape reason as a boolean. |
| `overlap_object` VARCHAR | Decoded overlap object (with `rich`). |
| `duckvep_status`, `duckvep_reason` VARCHAR | Whether the result was computed and why not (with `rich`). |

Join results to the source table by `event_index`. An HGVS string that could not be rendered is NULL and its status and reason say why, for example `unresolved` with `missing_reference` when the model was loaded without a reference FASTA.

```sql
SELECT e.position, e.reference || '>' || e.alternate AS change,
       a.consequence, a.impact, a.transcript_hgvs, a.protein_hgvs, a.nmd_prediction
FROM query(duckvep_annotate_sql('demo_events', 'demo', {rich: true, hgvs: true})) a
JOIN demo_events e USING (event_index)
ORDER BY e.position;
```

The compact form reports masks; `duckvep_so_terms()` decodes them:

```sql
SELECT a.event_index, list(s.consequence ORDER BY s.severity_rank) AS consequences
FROM query(duckvep_annotate_sql('demo_events', 'demo')) a
JOIN duckvep_so_terms() s ON (a.consequence_mask & s.consequence_mask) <> 0
GROUP BY a.event_index
ORDER BY a.event_index;
```

Without a reference FASTA the HGVS fields say why they are empty:

```sql
SELECT e.position, a.transcript_hgvs_status, a.transcript_hgvs_reason
FROM query(duckvep_annotate_sql('demo_events', 'demo', {hgvs: true})) a
JOIN demo_events e USING (event_index)
WHERE a.transcript_hgvs IS NULL
ORDER BY e.position;
```

An illustrative production query, with a VCF read by DuckHTS, needs external data and is not run:

```sql no-run
CREATE TABLE alleles AS
SELECT row_number() OVER (ORDER BY r.seq_region, v.POS, alt_allele)::UBIGINT AS event_index,
       r.seq_region, v.POS::UBIGINT AS position, v.REF AS reference, alt_allele AS alternate,
       NULL::UBIGINT AS end_position, NULL::VARCHAR AS structural_type,
       NULL::VARCHAR AS copy_change, NULL::UINTEGER AS mate_seq_region,
       NULL::UBIGINT AS mate_position
FROM read_bcf('cohort.vcf.gz') v CROSS JOIN unnest(v.ALT) AS t(alt_allele)
JOIN grch38_regions r   -- Ensembl names contigs 1..22, X, Y, MT; UCSC-style VCFs say chr1, chrM
  ON r.seq_region_name = CASE WHEN v.CHROM IN ('chrM', 'M') THEN 'MT'
                              ELSE regexp_replace(v.CHROM, '^chr', '') END;

SELECT * FROM query(duckvep_annotate_sql('alleles', 'human_116_grch38', {rich: true, hgvs: true}));
```

<a id="duckvep_annotate_projected_sql"></a>

### duckvep_annotate_projected_sql

Builds the SQL for a dedicated presentation contract: ordered, literal small-variant events are annotated once and returned together with their source columns, the normalized allele geometry and the projected-edit facts, in one relation. It keeps the projected presentation separate from the compact and rich relations of [`duckvep_annotate_sql`](#duckvep_annotate_sql) without a second projection pass.

Signatures:

```text
duckvep_annotate_projected_sql(events_table VARCHAR, model_name VARCHAR) -> VARCHAR
duckvep_annotate_projected_sql(events_table VARCHAR, model_name VARCHAR, options STRUCT) -> VARCHAR
```

Parameters: as for `duckvep_annotate_sql`. The model name must be non-empty. Options: `upstream_distance` and `downstream_distance` (INTEGER, default 5000). Any other field, including `hgvs`, is an error.

Returns: the events columns, `geometry` (the STRUCT of [`duckvep_allele_geometry`](#duckvep_allele_geometry)), `transcript_index`, `gene_index`, the decoded text columns `consequence`, `impact`, `region`, `status`, `reason`, `reference_amino_acid`, `alternate_amino_acid`, `nmd_prediction`, `overlap_object`, the four `nmd_escape_*` booleans, `cdna_position`, `cds_position`, `protein_position`, `regulation_feature_index`, the numeric codes of `duckvep_annotate_sql`, and the projected-edit columns `output_allele`, `interbase`, `cdna_start`, `cdna_end`, `cds_start`, `cds_end`, `protein_start`, `protein_end`, `exon_first`, `exon_last`, `exon_total`, `intron_first`, `intron_last`, `intron_total`, `transcript_distance`, `cds_start_nf`, `cds_end_nf`, `reference_amino_acids`, `alternate_amino_acids`, `reference_codons` and `alternate_codons`.

```sql
SELECT event_index, consequence, impact, status, output_allele, cds_start
FROM query(duckvep_annotate_projected_sql('demo_events', 'demo', {upstream_distance: 0}))
ORDER BY event_index;
```

<a id="duckvep_transcript_projection_sql"></a>

### duckvep_transcript_projection_sql

Builds the SQL that presents, for events already annotated, the transcript-level coordinates, amino acids and codons as separate typed columns, from the events, their annotation relation and a transcript relation. This is the independent reference presentation for the fields that `duckvep_annotate_sql` reports as numeric codes.

Signatures:

```text
duckvep_transcript_projection_sql(events_table VARCHAR, annotations_table VARCHAR, transcripts_table VARCHAR) -> VARCHAR
duckvep_transcript_projection_sql(events_table VARCHAR, annotations_table VARCHAR, transcripts_table VARCHAR, options STRUCT) -> VARCHAR
```

Parameters: `events_table` is the events relation, `annotations_table` a materialized `duckvep_annotate_sql` result (it needs `event_index`, `transcript_index` and `consequence_mask`), and `transcripts_table` a transcript relation with the model transcript columns plus the list columns `exons` and `peptide_edits`, as [`duckvep_ensembl_transcripts_sql`](#duckvep_ensembl_transcripts_sql) produces. Names must be non-empty. The builder accepts no options.

Returns: `event_index`, `transcript_index`, `output_allele`, `interbase`, `cdna_start`, `cdna_end`, `cds_start`, `cds_end`, `protein_start`, `protein_end`, `exon_first`, `exon_last`, `exon_total`, `intron_first`, `intron_last`, `intron_total`, `transcript_distance`, `cds_start_nf`, `cds_end_nf`, `reference_amino_acids`, `alternate_amino_acids`, `reference_codons` and `alternate_codons`. Codon and peptide fields are strings; an insertion or deletion can give empty or partial values, and events outside the coding sequence give NULL.

```sql
CREATE TABLE readme_projection_transcripts AS
SELECT t.*,
       (SELECT list(struct_pack(exon_start := e.exon_start, exon_end := e.exon_end,
                                exon_cdna_start := e.exon_cdna_start, exon_cdna_end := e.exon_cdna_end,
                                phase := e.phase, end_phase := e.end_phase) ORDER BY e.exon_start)
        FROM readme_exons e WHERE e.transcript_index = t.transcript_index) AS exons,
       []::STRUCT(protein_position UINTEGER, alternate_amino_acid VARCHAR, edit_code VARCHAR)[] AS peptide_edits
FROM readme_transcripts t;

CREATE TABLE demo_annotations AS
SELECT * FROM query(duckvep_annotate_sql('demo_events', 'demo'));

SELECT event_index, reference_amino_acids, alternate_amino_acids, reference_codons, alternate_codons
FROM query(duckvep_transcript_projection_sql(
  'demo_events', 'demo_annotations', 'readme_projection_transcripts'))
ORDER BY event_index;
```

---

## Loss of function

LOFTEE's loss-of-function (LoF) call is a predicate over facts DuckVEP already produces: consequence, transcript, exon and intron rank and count, CDS position, strand and transcript flags, plus exon geometry and reference bases. The builder below states those predicates as joins and a `CASE`. It follows konradjk/loftee at commit `a46b502` and is checked against the plugin itself in `benchmarks/duckvep_lof.md`.

<a id="duckvep_lof_sql"></a>

### duckvep_lof_sql

Builds the SQL that classifies annotation rows as high-confidence (HC) or low-confidence (LC) loss of function, one row per variant and transcript, with LOFTEE's filter, flag and info strings.

Signatures:

```text
duckvep_lof_sql(annotations_table VARCHAR, transcripts_table VARCHAR, reference_table VARCHAR) -> VARCHAR
duckvep_lof_sql(annotations_table VARCHAR, transcripts_table VARCHAR, reference_table VARCHAR, options STRUCT) -> VARCHAR
```

Parameters:

| Parameter | Description |
| --- | --- |
| `annotations_table` | The output of [`duckvep_annotate_projected_sql`](#duckvep_annotate_projected_sql), materialized or as a view. `duckvep_annotate_sql` does not carry the exon, intron and geometry columns, so the projected relation is the input. The builder reads `event_index`, `transcript_index`, `consequence`, `reference`, `alternate`, `geometry`, `exon_first`, `exon_last`, `exon_total`, `intron_first`, `intron_total`, `cds_start`, `cds_end`, `interbase`, `cds_start_nf` and `cds_end_nf`. |
| `transcripts_table` | The transcript relation of the model, as [`duckvep_ensembl_transcripts_sql`](#duckvep_ensembl_transcripts_sql) produces it: `transcript_index`, `seq_region_name`, `strand`, `cds_start`, `cds_end` (genomic), `transcript_biotype` and the list column `exons` of structs with `exon_start` and `exon_end`. With the `phylocsf` option it also needs `transcript_stable_id`. |
| `reference_table` | Reference sequence as chunks, the relation of [`duckvep_ensembl_regions_sql`](#duckvep_ensembl_regions_sql): `chrom`, `start` (zero-based), `end` (exclusive) and `seq`. A chrom name must equal `seq_region_name`. Chunks may split a window; it is stitched. |

Options:

| Option | Type | Default | Description |
| --- | --- | --- | --- |
| `gerp` | VARCHAR | none | Relation of GERP scores: `chrom`, `start` (zero-based), `end` (exclusive) and `score`. Turns on the GERP-weighted END_TRUNC rule. |
| `ancestor` | VARCHAR | none | Relation of human ancestor bases in the shape of `reference_table`. Turns on ANC_ALLELE. |
| `phylocsf` | VARCHAR | none | Relation with `transcript` (stable ID), `exon`, `corresponding_orf_score` and `max_score`, LOFTEE's `phylocsf_summary`. Turns on the PhyloCSF flags. |
| `min_intron_size` | INTEGER | 15 | SMALL_INTRON when the intron is shorter than this. |
| `gerp_end_trunc_cutoff` | numeric | -58 | END_TRUNC needs a GERP-weighted distance at or below this when `gerp` is given. |
| `check_complete_cds` | BOOLEAN | false | Also filter INCOMPLETE_CDS (`cds_start_nf` or `cds_end_nf`). |

Returns: `event_index`, `transcript_index`, `lof`, `lof_filter`, `lof_flags`, `lof_info` and `lof_unchecked`, one row per annotation row that has a transcript. `lof` is `HC` or `LC` for protein-coding transcripts whose consequences include `stop_gained`, `frameshift_variant`, `splice_acceptor_variant` or `splice_donor_variant`, and NULL for every other row, like LOFTEE's empty result. A filter makes a call LC; a flag does not. The three strings are comma-joined in LOFTEE's order and are NULL when empty. `lof_unchecked` lists the checks that could not run for the row, so a missing resource or missing geometry is unknown and never a guess: `GERP_END_TRUNC` (only the unweighted rule ran), `PHYLOCSF`, `ANC_ALLELE` (no `ancestor` relation, or no base at the position), `NON_CAN_SPLICE`, `NAGNAG_SITE` and `GC_TO_GT_DONOR` (reference bases missing), and `END_TRUNC` and `SMALL_INTRON` (the transcript has no exon list).

Rules, each with LOFTEE's own convention:

| Name | Kind | Rule |
| --- | --- | --- |
| END_TRUNC | filter | Stop or frameshift in an exon. The distance from the variant to the stop codon, summed as `end - start` per exon (one less than the exon length, and counting exons after the stop exon), minus the coding length of the stop exon measured the same way, is at most 50. With `gerp`, the GERP-weighted distance must also be at most `gerp_end_trunc_cutoff`. |
| NO_EXON_NUMBER | flag | Stop or frameshift with a CDS position and no exon number. |
| SINGLE_EXON | flag | Stop or frameshift in a one-exon transcript. |
| EXON_INTRON_UNDEF | filter | An exon or intron rank without its count. LOFTEE's own test cannot fail; here it guards malformed input. |
| INCOMPLETE_CDS | filter | With `check_complete_cds`, a non-single-exon stop or frameshift in a transcript flagged `cds_start_NF` or `cds_end_NF`. |
| SMALL_INTRON | filter | The intron holding the variant is shorter than `min_intron_size`. |
| GC_TO_GT_DONOR | filter | Splice donor, intron starting `GC`, reference `C` to alternate `T` on the transcript strand. |
| 5UTR_SPLICE, 3UTR_SPLICE | filter | Splice donor or acceptor variant entirely before the CDS start or after the CDS end. |
| ANC_ALLELE | filter | With `ancestor`, an SNV whose alternate allele is the ancestral base. |
| NON_CAN_SPLICE | flag | Splice donor or acceptor variant in an intron that is not `GT`...`AG` on the transcript strand. |
| NAGNAG_SITE | flag | Splice acceptor variant whose 9-base reference window (4 bases either side, transcript strand) contains `AG.AG`; only for a one-base variant. |
| PHYLOCSF_WEAK, PHYLOCSF_UNLIKELY_ORF | flag | With `phylocsf`, the exon's corresponding ORF score is negative; UNLIKELY_ORF when the maximum score is positive. |

`lof_info` holds `PERCENTILE`, `GERP_DIST` (with `gerp`), `BP_DIST`, `DIST_FROM_LAST_EXON`, `50_BP_RULE`, `ANN_ORF` and `MAX_ORF` or `PHYLOCSF_TOO_SHORT`, and `INTRON_SIZE`, as LOFTEE prints them. The MaxEntScan splice-prediction extensions, which LOFTEE leaves off by default, are not implemented.

```sql
CREATE TABLE demo_lof_annotations AS
SELECT * FROM query(duckvep_annotate_projected_sql('demo_events', 'demo'));

CREATE TABLE demo_lof_transcripts AS
SELECT t.transcript_index, '1' AS seq_region_name, t.strand, t.cds_start, t.cds_end,
       'protein_coding' AS transcript_biotype,
       (SELECT list(struct_pack(exon_start := e.exon_start, exon_end := e.exon_end) ORDER BY e.exon_start)
        FROM readme_exons e WHERE e.transcript_index = t.transcript_index) AS exons
FROM readme_transcripts t;

CREATE TABLE demo_lof_reference AS
SELECT '1' AS chrom, 0 AS "start", 300 AS "end",
       repeat('A', 150) || 'GT' || repeat('T', 45) || 'AG' || repeat('A', 101) AS seq;

SELECT event_index, consequence, lof, lof_filter, lof_flags, lof_info
FROM query(duckvep_lof_sql('demo_lof_annotations', 'demo_lof_transcripts', 'demo_lof_reference'))
JOIN demo_lof_annotations USING (event_index, transcript_index)
WHERE lof IS NOT NULL
ORDER BY event_index;
```

---

## Structural and repeat preparation

These builders normalize raw VCF records into typed preparation rows, one row per input record, with a status and a stable reason. They return SQL text and take a trailing options STRUCT like every builder. Only `duckvep_prepare_structural_hgvs_sql` has an option; the others take no options. `docs/structural-identity-hgvs.md` explains the identity and HGVS rules and the VEP 116 evidence behind them.

<a id="duckvep_product_scenario"></a>

### duckvep_product_scenario

Experimental, explicitly supplied joint DNA/product scenario, not observed phase or an inferred splice or alternative-start product. The STRUCT supplies a reference interval (`start1`, `dna`, `strand`), variable-length exon and coding-block interval lists, sources (`source_id`, `start1`, `reference`, `alternate`) and a named programme (`id`, `evidence_id`, `assumption_id`, `expected_reference_rna`, `annotated_start1`, `alternative_start1`, `alternative_trigger_id`, `genetic_code`). Genomic coordinates and source IDs are full `UBIGINT` values, including zero-valued IDs. It validates disjoint fixed-length substitutions against the supplied product, returns explicit source operands and per-source effects, and labels the evidence `hypothetical_assignment`/`supplied_programme`. Each peptide begins with methionine at its declared valid initiator and ends at its first reached stop; the RNA fields retain the complete mapped sequence. Conditional NMD is unknown. The R boundary is `rduckvep_product_scenario`.

```sql
SELECT s.programme_id, s.allele_evidence, s.product_evidence, s.conditional_nmd
FROM (SELECT duckvep_product_scenario(STRUCT_PACK(
  reference := STRUCT_PACK(start1 := 1::UBIGINT, dna := 'ATGAAATAA', strand := 1::TINYINT),
  exons := [STRUCT_PACK(start1 := 1::UBIGINT, end1 := 9::UBIGINT)],
  blocks := [STRUCT_PACK(start1 := 1::UBIGINT, end1 := 9::UBIGINT)],
  sources := [STRUCT_PACK(source_id := 0::UBIGINT, start1 := 4::UBIGINT,
                          reference := 'A', alternate := 'G')],
  programme := STRUCT_PACK(id := 'annotated', evidence_id := 'supplied',
    assumption_id := 'joint_assignment', expected_reference_rna := 'ATGAAATAA',
    annotated_start1 := 1::UINTEGER, alternative_start1 := 0::UINTEGER,
    alternative_trigger_id := '', genetic_code := 1::UTINYINT))) AS s);
```

<a id="duckvep_prepare_sv_geometry_sql"></a>

### duckvep_prepare_sv_geometry_sql

Builds the SQL that prepares structural geometry and insertion provenance from raw records. Symbolic alleles keep their breakpoint confidence bounds separately from the nominal coordinates. Literal anchored insertions carry their inserted bases; a symbolic `INFO/SEQ` is source provenance, not a literal insertion.

Signatures:

```text
duckvep_prepare_sv_geometry_sql(input_table VARCHAR) -> VARCHAR
duckvep_prepare_sv_geometry_sql(input_table VARCHAR, options STRUCT) -> VARCHAR
```

Parameters: `input_table` names a relation shaped like DuckHTS `read_bcf` output, one row per event: `event_index`, `POS`, `REF`, `ALT` (a list, with the 1-based `alt_index` choosing the allele and 1 by default, or one allele), and optionally `INFO_END`, `INFO_SVLEN`, `INFO_CIPOS`, `INFO_CIEND` and `INFO_SEQ`. Column names match in any letter case, so `read_bcf` output can be passed as it is. An INFO column may be a scalar, a list or text, as the VCF header's `Number` and `Type` make it, and a missing optional column reads as NULL. `read_bcf` exposes only the INFO keys the header declares, so an undeclared key reads as absent.

Returns: one row per input event with `event_index`, `status`, `mode`, `nominal_start`, `nominal_end`, `outer_start`, `inner_start`, `inner_end`, `outer_end`, `inserted_sequence` and `source_sequence`. `status` is `ok`, or `unsupported_geometry` for missing, inconsistent or extreme coordinates; such a row does not fail the batch. `mode` is `structural`, `literal_insertion` or `unsupported`. A symbolic allele starts at `POS + 1` and ends at `POS + |SVLEN|`, else at `END`, as VEP reads it and as [`duckvep_vcf_events_sql`](#duckvep_vcf_events_sql) places it; a symbolic allele with neither is `unsupported_geometry`. Only whole-number values count: an `END` of `20.5` is refused, not rounded.

```sql
CREATE TABLE sv_records AS SELECT * FROM (VALUES
  (0::BIGINT, 13546123::BIGINT, 'G', ['<INS>'], 13546123, NULL::INTEGER[], [-2, 0], [0, 2], 'ATG'),
  (1, 100, 'A', ['<DEL>'], 220, NULL, [-5, 5], NULL, NULL),
  (2, 500, 'G', ['GATG'], NULL, NULL, NULL, NULL, NULL),
  (3, 100, 'A', ['<DEL>'], 220, [-5], NULL, NULL, NULL)
) t(event_index, "POS", "REF", "ALT", "INFO_END", "INFO_SVLEN", "INFO_CIPOS", "INFO_CIEND", "INFO_SEQ");

SELECT * FROM query(duckvep_prepare_sv_geometry_sql('sv_records')) ORDER BY event_index;
```

<a id="duckvep_prepare_breakend_pairs_sql"></a>

### duckvep_prepare_breakend_pairs_sql

Builds the SQL that validates breakend (BND) mate and event identity across raw records. It returns one row per physical VCF record and never merges a record with its mate. ALT syntax alone never proves a fusion, a phase or inserted-only sequence.

Signatures:

```text
duckvep_prepare_breakend_pairs_sql(events_table VARCHAR) -> VARCHAR
duckvep_prepare_breakend_pairs_sql(events_table VARCHAR, options STRUCT) -> VARCHAR
```

Parameters: `events_table` names a relation shaped like `read_bcf` output, one row per physical record: `event_index`, `CHROM`, `POS`, `ID`, `ALT` (a list, with the 1-based `alt_index` choosing the allele and 1 by default, or one allele), and optionally `INFO_MATEID` and `INFO_EVENT`, each read as a list of values. Column names match in any letter case, so `read_bcf` output can be passed as it is. An INFO column may be a scalar, a list or text, as the VCF header's `Number` and `Type` make it, and a missing optional column reads as NULL. `read_bcf` exposes only the INFO keys the header declares, so an undeclared key reads as absent.

Returns: `event_index`, `id`, `chrom`, `pos`, `record_kind`, `status`, `reason`, `mate_id`, `event_id`, `mate_event_index`, `declared_mate_chrom`, `declared_mate_position`, `id_reciprocal`, `coordinate_reciprocal`, `orientation_reciprocal`, `insert_agree`, `event_agree`, `event_record_count`, `inserted_length`, `inserted_sequence`, `pair_key`, `phase_status` and `fusion_status`. `record_kind` is `paired_breakend`, `single_breakend`, `malformed_alt` or `not_breakend`. `status` is `reciprocal`, `unproven`, `conflict`, `invalid` or `not_applicable`, and `reason` is a stable identifier. `fusion_status` is always `not_asserted` and `phase_status` always `not_evaluated`. The evidence columns stay separate so partial agreement is visible.

```sql
CREATE TABLE bnd_records AS SELECT * FROM (VALUES
  (0::INTEGER, '1', 100::BIGINT, 'a1', ['ATT[2:200['], ['a2'], 'e1'),
  (1, '2', 200, 'a2', [']1:100]AAC'], ['a1'], 'e1'),
  (2, '3', 10, 's1', ['.G'], NULL, NULL)
) t(event_index, "CHROM", "POS", "ID", "ALT", "INFO_MATEID", "INFO_EVENT");

SELECT event_index, record_kind, status, reason, mate_event_index, pair_key
FROM query(duckvep_prepare_breakend_pairs_sql('bnd_records'))
ORDER BY event_index;
```

<a id="duckvep_prepare_breakend_fusion_sql"></a>

### duckvep_prepare_breakend_fusion_sql

Builds the SQL that joins breakend identity with caller-supplied endpoint genes and reports partner-gene evidence per physical record. It never asserts a fusion, a reading frame or a phase.

Signatures:

```text
duckvep_prepare_breakend_fusion_sql(pairs_table VARCHAR, genes_table VARCHAR) -> VARCHAR
duckvep_prepare_breakend_fusion_sql(pairs_table VARCHAR, genes_table VARCHAR, options STRUCT) -> VARCHAR
```

Parameters: `pairs_table` holds a materialized result of `duckvep_prepare_breakend_pairs_sql`, and `genes_table` has `event_index` and `gene_id`, one row per gene overlapped by that physical endpoint.

Returns: `event_index`, `mate_event_index`, `pair_key`, `status`, `reason`, `endpoint_genes` VARCHAR[], `mate_endpoint_genes` VARCHAR[], `fusion_asserted` and `phase_status`. `status` is `identity_unproven` (with the identity reason), `endpoint_without_gene`, `shared_gene_endpoints`, `candidate_orientation_conflict` or `candidate_partner_genes`. `fusion_asserted` is always false.

```sql
CREATE TABLE bnd_pairs AS SELECT * FROM query(duckvep_prepare_breakend_pairs_sql('bnd_records'));
CREATE TABLE bnd_genes AS SELECT * FROM (VALUES (0, 'G1'), (1, 'G2')) t(event_index, gene_id);

SELECT event_index, mate_event_index, status, endpoint_genes, mate_endpoint_genes, fusion_asserted
FROM query(duckvep_prepare_breakend_fusion_sql('bnd_pairs', 'bnd_genes'))
ORDER BY event_index;
```

<a id="duckvep_prepare_structural_hgvs_sql"></a>

### duckvep_prepare_structural_hgvs_sql

Builds the SQL that describes exact-span symbolic DEL, DUP, DUP:TANDEM and INV alleles as unshifted genomic HGVS, with an equivalent literal edit that the small-variant path can turn into transcript HGVS. Every other allele is `unavailable` or `unsupported` with a stable reason. VEP 116 itself emits no HGVS for symbolic structural alleles or breakends.

Signatures:

```text
duckvep_prepare_structural_hgvs_sql(events_table VARCHAR, reference_table VARCHAR) -> VARCHAR
duckvep_prepare_structural_hgvs_sql(events_table VARCHAR, reference_table VARCHAR, options STRUCT) -> VARCHAR
```

Parameters: `events_table` is shaped like `read_bcf` output: `event_index`, `CHROM`, `POS`, `REF`, `ALT` (a list, with the 1-based `alt_index` choosing the allele and 1 by default, or one allele), and optionally `INFO_END`, `INFO_SVLEN`, `INFO_CIPOS`, `INFO_CIEND` and `INFO_IMPRECISE`. Column names match in any letter case, so `read_bcf` output can be passed as it is. An INFO column may be a scalar, a list or text, as the VCF header's `Number` and `Type` make it, and a missing optional column reads as NULL. `read_bcf` exposes only the INFO keys the header declares, so an undeclared key reads as absent. `reference_table` has `event_index` and `reference_sequence`, the reference from `POS` through the end. The end is `POS + |SVLEN|`, else `END`, as VEP reads it; an `END` and `SVLEN` that disagree are `unavailable` with reason `inconsistent_end`, and a record with `CIPOS`, `CIEND` or `IMPRECISE` is `unsupported` with reason `imprecise`.

Options: `max_span` (INTEGER, default 5000, range 1 to 60000) bounds the described span; a longer span is `unsupported` with reason `span_capacity`.

Returns: `event_index`, `hgvs_status` (`supported`, `unsupported` or `unavailable`), `hgvs_reason`, `edit`, `hgvs_g`, `normalization` (`none`: no 3' shifting), `transcript_hgvs_route` (`literal_equivalent` when supported), `literal_position`, `literal_reference` and `literal_alternate`.

```sql
CREATE TABLE shgvs_events AS SELECT * FROM (VALUES
  (0::INTEGER, '21', 7467462::BIGINT, 'T', ['<DEL>'], 7467465),
  (1, '21', 7467462, 'T', ['N[21:7467900['], NULL)
) t(event_index, "CHROM", "POS", "REF", "ALT", "INFO_END");
CREATE TABLE shgvs_reference AS SELECT 0::INTEGER AS event_index, 'TCAG' AS reference_sequence;

SELECT event_index, hgvs_status, hgvs_reason, hgvs_g, literal_reference, literal_alternate
FROM query(duckvep_prepare_structural_hgvs_sql('shgvs_events', 'shgvs_reference', {max_span: 100}))
ORDER BY event_index;
```

<a id="duckvep_prepare_expansionhunter_sql"></a>

### duckvep_prepare_expansionhunter_sql

Builds the SQL that prepares ExpansionHunter v5 repeat alleles. Each input event keeps its source fields, a preparation reason and an exactness decision, so a summary is never promoted to an exact sequence.

Signatures:

```text
duckvep_prepare_expansionhunter_sql(input_table VARCHAR, reference_table VARCHAR) -> VARCHAR
duckvep_prepare_expansionhunter_sql(input_table VARCHAR, reference_table VARCHAR, options STRUCT) -> VARCHAR
```

Parameters: `input_table` has one row per event and sample, as `read_bcf(..., tidy_format := true)` gives them: `event_index`, `REF`, `ALT` (a list or one comma-separated text) and the one-based `alt_index`, and optionally `INFO_END`, `INFO_REF`, `INFO_RL`, `INFO_RU`, `FORMAT_GT`, `FORMAT_SO`, and either `FORMAT_REPCN` with `FORMAT_REPCI` or `FORMAT_CN` with `FORMAT_CI`. Column names match in any letter case, so `read_bcf` output can be passed as it is. An INFO column may be a scalar, a list or text, as the VCF header's `Number` and `Type` make it, and a missing optional column reads as NULL. `read_bcf` exposes only the INFO keys the header declares, so an undeclared key reads as absent. The `/`-separated values inside the FORMAT fields are ExpansionHunter's own notation and are read by the builder. `reference_table` has `event_index` and the literal `reference_sequence` from POS+1 through END.

Returns: `event_index`, `status`, `reason`, `source` (a STRUCT of the values read: `ref`, `alts`, `alt_index`, `end`, `reference_copies`, `reference_length`, `repeat_unit`, `genotype`, `read_support`, `copy_numbers`, `copy_number_intervals` and `reference_sequence`), `reference_components` and `alternate_components` (each a STRUCT of `unit` and `count`) and `sequence_exact`. `status` values include `ok`, `summary_only`, `incomplete` and `invalid`. Duplicate reference rows never duplicate output rows: the event is `invalid` with reason `ambiguous_reference_sequence`.

```sql
CREATE TABLE eh_records AS SELECT * FROM (VALUES
  (0::INTEGER, 'C', ['<STR2>', '<STR10>'], 1, 2008, 1, 3, 'CAG', '1/2', 'SPANNING/SPANNING', '2/10', '2-2/10-10'),
  (1, 'C', ['<STR2>', '<STR10>'], 2, 2008, 1, 3, 'CAG', '1/2', 'SPANNING/SPANNING', '2/10', '2-2/10-10')
) t(event_index, "REF", "ALT", alt_index, "INFO_END", "INFO_REF", "INFO_RL", "INFO_RU",
    "FORMAT_GT", "FORMAT_SO", "FORMAT_REPCN", "FORMAT_REPCI");
CREATE TABLE eh_reference AS SELECT event_index, 'CAG' AS reference_sequence FROM eh_records;

SELECT event_index, status, reason, reference_components, alternate_components, sequence_exact
FROM query(duckvep_prepare_expansionhunter_sql('eh_records', 'eh_reference'))
ORDER BY event_index;
```

<a id="duckvep_repeat_alleles"></a>

### duckvep_repeat_alleles

Expands reference and alternate repeat descriptions, each an ordered list of `(unit, count)`, into literal sequences as one event fact. It is a scalar function evaluated per row. A required `sequence_exact` assertion separates exact descriptions from summaries. The result is not a copy-number inference.

Signatures:

```text
duckvep_repeat_alleles(reference_components, alternate_components, sequence_exact BOOLEAN) -> STRUCT
duckvep_repeat_alleles(reference_components, alternate_components, sequence_exact BOOLEAN, options STRUCT) -> STRUCT
```

Parameters:

| Parameter | Description |
| --- | --- |
| `reference_components`, `alternate_components` | A list of STRUCT(`unit` VARCHAR, `count`), any numeric count type. Units are non-empty IUPAC DNA and their case is preserved. An empty list is an empty allele. A NULL list, or a NULL element or field, means the sequence is unavailable. |
| `sequence_exact` | Must not be NULL. False makes the result `summary_only`. |

Options: `max_allele_bases` (integer from 0 to 2147483647, default 5000). Each complete allele must fit, or the call is an error naming the required length; the limit belongs to this call.

Returns: `STRUCT(reference VARCHAR, alternate VARCHAR, reference_length UBIGINT, alternate_length UBIGINT, length_change BIGINT, length_direction VARCHAR, status VARCHAR)`. `status` is `ok`, `summary_only`, `incomplete_input` or `nonintegral_count`. Unless it is `ok`, every other field is NULL. `length_direction` is `GAIN`, `LOSS` or `NEUTRAL`, by base length.

```sql
SELECT duckvep_repeat_alleles(
  [{unit: 'CAG', count: 10}], [{unit: 'CAG', count: 14}], true) AS exact,
  duckvep_repeat_alleles(
  [{unit: 'CAG', count: 10}], [{unit: 'CAG', count: 14}], false) AS summary;
```

---

## Haplotypes

Phased genotypes become whole-haplotype consequences: one row per occupied shared path, with the edited CDS and protein, the carriers and every contributing event. The v1 contract covers coding sequence, and the supported domain of its predictions is documented in `design/duckvep.md`.

<a id="duckvep_phase_call"></a>

### duckvep_phase_call

Assigns each slot of one genotype to a haplotype lane and phase scope, as explicit typed genotype preparation.

Signatures:

```text
duckvep_phase_call(alleles, phase_before) -> STRUCT[]
duckvep_phase_call(alleles, phase_before, options STRUCT) -> STRUCT[]
```

Parameters: `alleles` is a list of integer allele indices (NULL for a missing call) and `phase_before` a list of booleans of the same length: a slot is true when it is phased to the slot before it. Either argument may be NULL: a NULL `alleles` gives a NULL result, and under the strict policy a NULL `phase_before` leaves every slot unphased. Lists of different lengths, an empty genotype or a ploidy above 65,535 are errors.

Options: `phase_set` (INTEGER, the record's phase-set label; without it phased slots carry no label) and `phase_policy` (VARCHAR, `'strict'` by default, or `'vep_compat'` for the called-slot order of the pinned executable VEP release).

Returns: one element per genotype slot, `STRUCT(input_slot USMALLINT, allele_index INTEGER, haplotype_lane USMALLINT, ploidy USMALLINT, phase_set BIGINT, phase_scope VARCHAR, status VARCHAR)[]`. `status` is `called`, `unphased` or `missing`; `phase_scope` is `phase_set`, `all_phase_sets`, `allele_slot` or `unresolved`. A slot with no lane has a NULL `haplotype_lane`.

```sql
SELECT a.input_slot, a.allele_index, a.haplotype_lane, a.phase_set, a.phase_scope, a.status
FROM (SELECT unnest(duckvep_phase_call([0, 1], [false, true], {phase_set: 7})) AS a)
ORDER BY a.input_slot;
```

<a id="duckvep_coding_transcripts"></a>

### duckvep_coding_transcripts

The discovery step for haplotypes: one lookup in the resident transcript interval index returns the transcripts whose coding sequence a VCF event touches, so a whole-genome VCF reduces to its coding records before any per-record work. The event is normalized exactly as the annotation builder normalizes it: a shared anchor base creates no overlap, an insertion is an interbase point, and an intron of at most 13 bases inside the CDS counts as coding. The pairs are exactly those to which `duckvep_annotate_sql` assigns the CDS region bit.

Signature:

```text
duckvep_coding_transcripts(model VARCHAR, seq_region, position, reference VARCHAR, alternate VARCHAR) -> UINTEGER[]
```

Parameters: `model` is a loaded model name. `seq_region` and `position` are integers of any width and signedness (one-based position). `reference` and `alternate` are one VCF record and one ALT allele with its shared anchor base.

Returns: the ascending model transcript ordinals, as `UINTEGER[]`. The list is empty for a record in an intron, UTR, flank or intergenic sequence, for alleles that are not literal bases and for events without a difference. Models with wrapped circular objects are refused, as for `duckvep_haplotypes`.

```sql
SELECT event_index, unnest(duckvep_coding_transcripts('demo', seq_region, position, reference, alternate)) AS transcript_index
FROM demo_events
ORDER BY event_index;
```

<a id="duckvep_coding_calls"></a>

### duckvep_coding_calls

The fused reader for haplotypes: one pass over a (bgzipped) VCF or BCF that discards every record outside coding sequence before decoding genotypes, and returns the calls relation that `duckvep_haplotypes` consumes. The file is read with the bundled HTSlib (zlib). Each record's CHROM is mapped to the model's `seq_region` by `seq_region_name`, each ALT allele goes through the discovery of `duckvep_coding_transcripts` (the same code, so the same normalization and the same pairs), and only when an allele touches a coding sequence does the reader parse FORMAT and decode GT and PS. The other records, about 99% of a genome, cost one line read and a few interval lookups. `SELECT * FROM duckvep_coding_calls(...)` gives byte-identical `duckvep_haplotypes` output to building the calls with `read_csv`, `duckvep_coding_transcripts` and SQL genotype parsing.

Signature:

```text
duckvep_coding_calls(model VARCHAR, path VARCHAR) -> TABLE
```

Parameters: `model` is a loaded model name without wrapped circular objects, loaded with `seq_region_name` in its regions query (the names are how CHROM is matched, exactly). `path` is a VCF, bgzipped VCF or BCF file.

Returns one row per ALT allele, transcript and sample:

| Column | Type | Description |
| --- | --- | --- |
| `event_index` | BIGINT | `(record ordinal << 6) \| (ALT ordinal - 1)`. The ordinal is 1-based and counts every data record of the file, including records the model does not know. |
| `seq_region` | INTEGER | The model region of the record's CHROM. |
| `position` | BIGINT | One-based POS. |
| `reference`, `alternate` | VARCHAR | REF and this ALT allele, as written, with the anchor base. |
| `alt_index` | INTEGER | The ALT allele's one-based position in the ALT list. |
| `transcript_index` | INTEGER | Model transcript ordinal whose CDS the normalized event touches. |
| `sample_index` | INTEGER | The sample column, from 0. |
| `alleles` | INTEGER[] | The GT allele numbers, NULL for a missing allele. |
| `phase_before` | BOOLEAN[] | A leading `false`, then for each further lane whether the separator before it is `\|`. |
| `phase_set` | BIGINT | The sample's `PS` when it is an integer; labels such as `PATMAT`, `.` and an absent `PS` are NULL. |

Records on contigs the model does not know, records with no ALT and symbolic, breakend, missing or REF-identical alleles produce no rows, but every data record is counted in `event_index`. Unsupported input is an error, never a silent skip: a file that is not a VCF or BCF, a file without samples, a header that declares no `FORMAT/GT`, a record that touches coding sequence and has no GT, more than 64 ALT alleles in such a record, an invalid POS or a model loaded without region names. Allocation goes through the native budget (a fixed reservation stands in for HTSlib's own buffers). Rows come in file order; `duckvep_haplotypes` sorts its input.

```sql
SELECT loaded FROM duckvep_model_load('demo_named',
  'SELECT seq_region, 300::UBIGINT AS sequence_length, ''chr'' || seq_region AS seq_region_name FROM readme_regions ORDER BY seq_region',
  'SELECT * FROM readme_transcripts ORDER BY seq_region, transcript_start',
  'SELECT * FROM readme_exons ORDER BY transcript_index, exon_start');

SELECT event_index, position, reference, alternate, transcript_index, alleles, phase_before, phase_set
FROM duckvep_coding_calls('demo_named', 'test/data/coding_calls/demo.vcf')
ORDER BY event_index;

SELECT carrier_count, prediction_status, haplotype_consequences
FROM duckvep_haplotypes('SELECT * FROM duckvep_coding_calls(''demo_named'', ''test/data/coding_calls/demo.vcf'')', 'demo_named');
```

<a id="duckvep_haplotypes"></a>

### duckvep_haplotypes

Replays phased calls through the loaded model and returns one row per occupied shared path. Paths share storage only when their event evidence and accumulated phase completeness match, so a phase-split sample cannot censor a complete sample. DuckDB derives complete phase-set domains and sorts the calls; the function consumes the flat calls relation as a query. Incomplete calls and projection or edit failures keep their provenance without inventing sequence. Candidate selection is explicit in the input: `duckvep_coding_transcripts` supplies the `transcript_index` column.

Signature:

```text
duckvep_haplotypes(calls_query VARCHAR, model_name VARCHAR
                   [, phase_policy := VARCHAR] [, input_mode := VARCHAR] [, hgvs := BOOLEAN]
                   [, capacity limits...]) -> TABLE
```

Parameters (positional): `calls_query` is one non-empty SELECT and `model_name` a loaded model without wrapped circular objects.

Input in the default `alt_events` mode is one row per `event_index`, `transcript_index` and `sample_index`, with the columns `seq_region`, `position`, `reference`, `alternate`, `alt_index`, `alleles`, `phase_before` and a nullable `phase_set`. `event_index` identifies an individual ALT event. In `source_records` mode the columns are `event_index` (the whole source record), `seq_region`, `position`, `reference`, `alternates` (the complete source ALT list), `transcript_index`, `sample_index` and `gt` (the original VCF text).

Named parameters:

| Name | Type | Default | Description |
| --- | --- | --- | --- |
| `phase_policy` | VARCHAR | `'strict'` | `'strict'` interprets GT and PS strictly; `'vep_compat'` follows the called-slot order of the pinned executable VEP release, whose haplotype mode reads every genotype as phased; decoded calls are then classified like strict ones. |
| `input_mode` | VARCHAR | `'alt_events'` | `'alt_events'` for decoded per-ALT calls, or `'source_records'` for raw GT text, which requires `phase_policy := 'vep_compat'`. |
| `hgvs` | BOOLEAN | false | Request bounded DNA and protein HGVS for supported completed paths (`hgvsc`, `hgvsc_status`, `hgvsp`, `hgvsp_status`). |

Capacity limits are positive integers. Streaming pool and workspace exhaustion raise errors rather than truncate results. RNA sequence replay that exceeds its bounded scratch returns `unsupported_context` / `sequence_capacity` without a prediction. Defaults: `max_active_events` 16384, `max_active_transcripts` 4096, `max_active_carriers` 65536, `max_active_prefixes` 262144, `max_active_projections` 262144, `max_allele_bytes` 8388608, `max_leaf_events` 4096, `max_leaf_edits` 65536, `max_sequence_bases` 1048576, `max_ploidy` 64 (at most 65535), `max_phase_sets` 1024, `max_alignment_cells` 16777216, `max_leaf_differences` 65536, `max_hgvs_operations` 65536, `max_hgvs_bytes` 1048576, `max_hgvs_reference_bytes` 262144 and `workspace_limit` 268435456 bytes.

Returns:

| Column | Type | Description |
| --- | --- | --- |
| `transcript_index` | UINTEGER | Model transcript ordinal. |
| `cds`, `protein` | VARCHAR | The edited coding sequence and its translation. When the stop is lost, the protein continues through the transcript's stored 3' flank to the next stop (it then ends in `*`) or to the end of the flank. |
| `sequence_flags`, `evidence_flags` | UINTEGER, UTINYINT | Sequence and evidence bit flags. In `sequence_flags`: 1 indel, 2 frameshift, 4 resolved frameshift, 8 truncated at a stop, 16 protein continued past the CDS after a lost stop. |
| `projection_status`, `sequence_status` | VARCHAR | Whether the edits projected and whether the sequence was rebuilt (`ok`, or an explicit reason). |
| `edit_count`, `carrier_count` | UBIGINT, UINTEGER | Edits in the path and carriers of it. |
| `carriers` | STRUCT[] | `sample_index`, `phase_set`, `haplotype_lane`, `ploidy`. |
| `contributors`, `contributor_provenance` | STRUCT[] | Every source event of the path with its raw alleles, evidence, projection status and, in the provenance list, `alt_index`, `role` and edit count. |
| `coding_blocks`, `normalized_edits` | STRUCT[] | Physical edits grouped by shared codon or displaced frame, and source edit islands. On compatible-overlap paths, each source occurs once per affected block in `coding_blocks.event_indices`; this many-to-many relation is authoritative and excludes unchanged padding. Each `normalized_edits.block_index` identifies that edit island's own block, including when its source contributes to several blocks. |
| `cds_differences`, `protein_differences` | STRUCT[] | Aligned differing runs (`ref_start0`, `alt_start0`, `reference`, `alternate`, `alignment_start0`). |
| `stop_in_displaced_frame` | BOOLEAN | Whether the first stop codon overlaps a frame-displaced span. |
| `hgvsc`, `hgvsc_status` | VARCHAR | Compound DNA HGVS for supported literal edits, including compatible substitutions, with strict observed-cis evidence; comparison is case-insensitive. Other paths retain a refusal reason. |
| `hgvsp`, `hgvsp_status` | VARCHAR | Protein HGVS and its status (`not_requested` when `hgvs` is false). Translation follows the transcript genetic code, including mitochondrial terminal stops, without rewriting raw compatibility peptides. Conditional curated predictions are explicitly labelled. |
| `prediction_policy`, `prediction_status`, `prediction_reason` | VARCHAR | The versioned contract (`duckvep-coding`) and whether a path is in its supported domain: strict observed phase evidence, literal alleles of any length, CDSs in any supported genetic code (including unannotated starts or ends), and the bounded final-RNA profile below. |
| `carrier_predictions` | STRUCT[] | The per-carrier keyed result, with impact, consequences and NMD. |
| `haplotype_consequences`, `haplotype_impact` | VARCHAR[], VARCHAR | The whole-protein Sequence Ontology set and IMPACT of the edited sequence, NULL unless `prediction_status` is `predicted`. With reason `per_record_terms` (no whole product could be rebuilt) it is the union of the records' per-variant terms on the transcript. |
| `nmd_rule`, `nmd_prediction`, `nmd_stop_position`, `nmd_junction_position`, `nmd_contributors` | VARCHAR, VARCHAR, UBIGINT, UBIGINT, UBIGINT[] | The whole-haplotype NMD prediction under rule `ejc50` and its evidence. Restored RNA is `not_applicable` only when exon geometry also matches; unavailable or curated geometry is `unknown` with reason `nmd_geometry_unavailable`. |
| `nmd_exceptions` | VARCHAR | Exceptions to the junction rule that apply to a premature stop, reported beside the prediction without changing it: `start_proximal` (the stop codon lies within the first 100 coding bases) and `long_exon` (the stop lies in an exon of the edited transcript longer than 407 bases), comma-separated; NULL when none applies. |
| `prediction_reference_protein`, `prediction_protein` | VARCHAR | The reference and alternate peptides through a curated or RNA-editing programme, to the first stop; NULL on transcripts without one. `cds` and `protein` always hold the raw replay. |
| `nominal_length_diff` | BIGINT | Final column of the 36-column relation: signed projected CDS ALT-minus-REF delta; shared indels count once in a composed path. UTR-only paths report 0, fully noncoding paths NULL; raw source replay retains its compatibility accounting. |

The rules (phase, composition of overlapping records, the product, classification, per-record terms, NMD and compound HGVS) are stated once, with their evidence, in the [haplotype contract](../design/duckvep_haplotype_contract.md). In short: records apply at their own coordinates and contradictory ones are `edit_conflict`; the edited transcript is translated with curated and RNA-editing programmes as part of the reference and classified as a whole; paths with no rebuildable product carry each record's per-variant terms (`per_record_terms`). Every row keeps all contributors with their original operands, carriers and phase evidence; `normalized_edits` lists each record's edit islands with the `block_index` of the island's own block, and `coding_blocks.event_indices` lists every record in each block.

For `source_records` with `vep_compat`, a path is predicted when every original call is complete diploid with at most one heterozygous record (multiallelic `0/2` and `1/2` count as one), so that each retained allele slot maps to a real copy; proven and unproven carriers are emitted in separate rows. Raw CDS, protein and HGVS keep VEP's replay semantics there.

Workspace admission charges the joint edit array at `max_leaf_edits` and the joint sequence arrays and RNA replay scratch at `max_sequence_bases`; too little space is `unsupported_context` with reason `sequence_capacity`, never a truncated row.

`nmd_prediction` is an EJC-distance heuristic on the whole haplotype, not a union of single-allele results and not the VEP NMD plugin.

```sql
CREATE TABLE demo_calls AS
SELECT event_index, seq_region, position, reference, alternate,
       1::UINTEGER alt_index, 0::UINTEGER transcript_index, 0::UBIGINT sample_index,
       [1, 0]::INTEGER[] alleles, [false, true]::BOOLEAN[] phase_before, NULL::BIGINT phase_set
FROM demo_events WHERE position IN (124, 125);

SELECT transcript_index, carrier_count, sequence_status, length(contributors) AS contributors,
       protein_differences
FROM duckvep_haplotypes('SELECT * FROM demo_calls', 'demo', hgvs := true);
```

<a id="duckvep_haplotype_arrangements"></a>

### duckvep_haplotype_arrangements

Enumerates bounded biallelic heterozygous diploid phase hypotheses and replays each through the loaded model. Observed phase blocks constrain the alternatives; swapping both lanes globally does not create a second hypothesis. Original calls, GT and PS remain separate from the hypothetical assignment. This sibling relation does not change strict observed-cis admission in `duckvep_haplotypes`.

```text
duckvep_haplotype_arrangements(calls_query VARCHAR, model_name VARCHAR
  [, max_sites := UBIGINT] [, max_calls := UBIGINT]
  [, max_arrangements := UBIGINT] [, max_replays := UBIGINT]) -> TABLE
```

Input is the `alt_events` query shape above. Positive limits default to 16 sites, 64 calls, 128 arrangements and 256 replays. All inputs, capacities and replays are checked before publishing rows. Empty lanes replay the cached reference, not an invented REF=ALT source event.

The 26 columns contain hypothesis identity and lane, original event/alleles/phase fields, the assigned allele and `contributes`, replayed `cds` and `protein`, `nominal_length_diff`, native `prediction_status`, `consequence_mask` and `prediction_semantics` (`hypothetical_assignment` or `reference_replay`). Curated conditional peptides are not exposed by this relation; that interaction reports unsupported. See the [haplotype contract](../design/duckvep_haplotype_contract.md) for field semantics and the [v2 host guide](v2-host.md) for its caller-executed staging workflow.

```sql
SELECT hypothesis_id, hypothesis_lane, event_index, original_allele0,
       original_allele1, contributes, protein, prediction_semantics
FROM duckvep_haplotype_arrangements(
  'SELECT * REPLACE ([0,1]::INTEGER[] AS alleles,
                    NULL::BOOLEAN[] AS phase_before) FROM demo_calls', 'demo');
```

---

## Geometry and helpers

<a id="duckvep_allele_geometry"></a>

### duckvep_allele_geometry

Returns the normalized geometry of one small allele: the uploaded, VEP-feature and minimized-edit coordinates, kept apart. All intervals are zero-based and half-open; an insertion is an explicit interbase site rather than a fake base.

Signature:

```text
duckvep_allele_geometry(position UBIGINT, reference VARCHAR, alternate VARCHAR) -> STRUCT
```

Parameters: a one-based position that fits UINTEGER, and distinct, non-empty REF and ALT alleles of at most 65,535 bases in `A`, `C`, `G`, `T` and `N` (either case). Any NULL argument gives a NULL result. Other input, or identical alleles, is an error.

Returns: `STRUCT(kind_code UTINYINT, interbase BOOLEAN, anchor_side_code UTINYINT, raw_start0 UBIGINT, raw_end0 UBIGINT, feature_start0 UBIGINT, feature_end0 UBIGINT, edit_start0 UBIGINT, edit_end0 UBIGINT, insertion_boundary0 UBIGINT, reference_difference_offset USMALLINT, reference_difference_length USMALLINT, alternate_difference_offset USMALLINT, alternate_difference_length USMALLINT)`. `kind_code` and `anchor_side_code` are numeric codes. `insertion_boundary0` is NULL unless `interbase`. The two difference offsets and lengths locate the differing region inside REF and ALT.

```sql
SELECT duckvep_allele_geometry(100, 'AAC', 'ATC') AS substitution,
       duckvep_allele_geometry(100, 'A', 'ATG') AS insertion;
```

<a id="duckvep_breakend_geometry"></a>

### duckvep_breakend_geometry

Parses a VCF breakend ALT into the mate coordinate, orientation and replacement sequence.

Signature:

```text
duckvep_breakend_geometry(alt VARCHAR) -> STRUCT
```

Parameter: the ALT text. A NULL or non-breakend ALT (a plain allele, `<DEL>`) gives a NULL STRUCT whose children are NULL, so `TRY` and projections are safe. A malformed breakend (unmatched brackets, an empty replacement, a mate position above UBIGINT) is an error; wrap it in `TRY` to turn that into NULL.

Returns: `STRUCT(mate_chrom VARCHAR, mate_position UBIGINT, local_join_after BOOLEAN, mate_extends_right BOOLEAN, replacement_sequence VARCHAR)`. A single breakend (a leading or trailing dot) has no mate, so `mate_chrom`, `mate_position` and `mate_extends_right` are NULL.

```sql
SELECT alt, TRY(duckvep_breakend_geometry(alt)) AS geometry
FROM (VALUES ('A[chr2:321682['), ('.A'), ('<DEL>'), ('N[1:5')) t(alt);
```

---

## File access and DuckDB VFS

DuckVEP reads external files through HTSlib or POSIX by default (`duckvep_file_system = 'htslib'`), or through DuckDB's virtual file system (`duckvep_file_system = 'duckdb'`, matching DuckHTS 2.1.0). Routing through DuckDB's VFS enables `httpfs`, `s3://`, `hf://`, `https://`, and DuckDB secrets for reference FASTA files (`.fa` / `.fa.fai` / `.fa.gzi`), VCF/BCF inputs in [`duckvep_coding_calls`](#duckvep_coding_calls), model snapshots in [`duckvep_model_restore`](#duckvep_model_restore), and VEP cache region files in [`duckvep_vep_cache_transcripts`](#duckvep_vep_cache_transcripts).

| Setting | Default | Values | Effect |
| --- | --- | --- | --- |
| `duckvep_file_system` | `'htslib'` | `'htslib'`, `'duckdb'` | Selects whether HTSlib/local I/O or DuckDB's VFS reads FASTA, VCF/BCF, snapshot, and cache shard files. A model loaded with `duckvep_file_system = 'duckdb'` requires `'duckdb'` during HGVS reads. |
| `duckvep_remote_block_size` | `0` | `0` or `131072..268435456` | Optional HTSlib stream block size in bytes for `duckvep_coding_calls` (`0` uses the automatic default). |

All file-reading and snapshot-writing surfaces honor DuckDB's `enable_external_access` configuration: setting `SET enable_external_access = false` refuses `duckvep_model_save`, `duckvep_model_restore`, `duckvep_coding_calls`, `duckvep_vep_cache_transcripts`, and `duckvep_model_load(..., reference_fasta := ...)` under both `'htslib'` and `'duckdb'`.

```sql
SELECT current_setting('duckvep_file_system') AS fs,
       current_setting('duckvep_remote_block_size') AS block_size;
```

---

## Resource control

Every native owner (model arrays, interval indexes, reference readers, workspaces, per-worker result and text arenas, SQL builders) allocates through one process-wide atomic budget, 4 GiB by default. A refusal is an explicit `capacity error: ... budget exceeded` naming the requested bytes, the bytes in use and the limit; nothing is truncated. A model load that exceeds the budget publishes nothing. Annotation admits at most 6 concurrent workers by default, each holding a 128 MiB native scratch lease and a 256 MiB emitted-output allowance, and an idle worker keeps at most 64 MiB. htslib's own buffers are not routed through the budget; a fixed reservation stands in for each open FASTA index.

<a id="duckvep_native_budget"></a>

### duckvep_native_budget

Reports native memory use for every owner and in total.

Signature:

```text
duckvep_native_budget() -> TABLE
```

Returns: one row per owner (`model`, `index`, `reference`, `workspace`, `scratch`, `emit`, `control`) and a `total` row, with `owner` VARCHAR and `current_bytes`, `high_water_bytes`, `limit_bytes`, `charges` and `refusals` (all UBIGINT). `charges` and `refusals` are process-wide counters reported on the `total` row and zero elsewhere.

```sql
SELECT owner, current_bytes, high_water_bytes, limit_bytes
FROM duckvep_native_budget()
ORDER BY owner;
```

<a id="duckvep_native_budget_set"></a>

### duckvep_native_budget_set

Sets the process-wide ceiling in bytes.

Signature:

```text
duckvep_native_budget_set(bytes BIGINT) -> BIGINT
```

Returns the new ceiling. A non-positive or NULL value is an error, and so is a value below the bytes already charged.

```sql
SELECT duckvep_native_budget_set(4294967296) AS limit_bytes;
```

<a id="duckvep_native_budget_reset_high_water"></a>

### duckvep_native_budget_reset_high_water

Restarts the high-water marks reported by `duckvep_native_budget()`.

Signature:

```text
duckvep_native_budget_reset_high_water() -> BOOLEAN
```

Always returns true.

```sql
SELECT duckvep_native_budget_reset_high_water() AS reset;
```

<a id="duckvep_worker_limits_set"></a>

### duckvep_worker_limits_set

Sets the annotation worker limits.

Signature:

```text
duckvep_worker_limits_set(workers BIGINT, scratch_bytes BIGINT, emit_bytes BIGINT, idle_bytes BIGINT) -> BOOLEAN
```

Parameters: `workers` is the maximum number of concurrent annotation workers (1 to 1024). `scratch_bytes` is the native scratch each worker holds, `emit_bytes` its emitted-output allowance and `idle_bytes` how much an idle worker keeps; each is non-negative. An allele or vector over its lease is a capacity error. Anything out of range, or NULL, is an error. Returns true.

```sql
SELECT duckvep_worker_limits_set(6, 134217728, 268435456, 67108864) AS applied;
```

---

## Vocabulary

<a id="duckvep_so_terms"></a>

### duckvep_so_terms

Lists the Sequence Ontology consequence terms DuckVEP can report. `consequence_mask` in the annotation results is a bit set over these terms.

Signature:

```text
duckvep_so_terms() -> TABLE
```

Returns one row per term with `bit_index` UTINYINT, `consequence_mask` UBIGINT (the single bit for the term), `consequence` VARCHAR, `impact_code` UTINYINT, `impact` VARCHAR (`MODIFIER`, `LOW`, `MODERATE` or `HIGH`), `severity_rank` UTINYINT and `evaluator_tier` UTINYINT.

```sql
SELECT bit_index, consequence, impact, severity_rank
FROM duckvep_so_terms()
ORDER BY severity_rank
LIMIT 5;
```
