-- Load the RefSeq cache RNA edits into an otherfeatures snapshot as
-- refseq_cache.rna_edits, where scripts/refseq_core_input.sql reads them. The
-- variable names a Parquet file with the columns of
-- scripts/extract_refseq_rna_edits.pl, such as the tracked
-- benchmarks/data/human_refseq_grch38_rna_edits.parquet:
--   duckdb -bail otherfeatures.duckdb \
--     -c "SET VARIABLE refseq_rna_edits = 'benchmarks/data/human_refseq_grch38_rna_edits.parquet'" \
--     -f scripts/stage_refseq_rna_edits.sql
-- The extractor's TSV becomes that Parquet file with
--   COPY (FROM read_csv('refseq_rna_edits.tsv', delim = '\t', header = true,
--                       quote = '', escape = '', all_varchar = true) ORDER BY ALL)
--   TO 'refseq_rna_edits.parquet' (COMPRESSION zstd, COMPRESSION_LEVEL 19);
CREATE SCHEMA refseq_cache;
CREATE TABLE refseq_cache.rna_edits AS
SELECT seq_region_name::VARCHAR AS seq_region_name, stable_id::VARCHAR AS stable_id,
       bam_edit_status::VARCHAR AS bam_edit_status, rna_edit::VARCHAR AS rna_edit
FROM read_parquet(getvariable('refseq_rna_edits'));
CHECKPOINT;
