-- Snapshot of the Ensembl 116 GRCh38 otherfeatures schema, which holds the RefSeq
-- transcripts of the VEP RefSeq cache. Run against an empty DuckDB file:
--   duckdb -bail otherfeatures.duckdb -f scripts/stage_human_otherfeatures.sql
-- The DuckDB 1.5.1 mysql extension stages it; with DuckDB 2.0.0 the ATTACH
-- stalls against ensembldb.ensembl.org. DuckDB 2.0 reads the 1.5 file.
-- analysis and xref carry the RefSeq selection inputs (logic name, display
-- accession) that scripts/refseq_core_input.sql reads.
INSTALL mysql;
LOAD mysql;
SET mysql_enable_transactions=false;
SET threads=2;
ATTACH 'host=ensembldb.ensembl.org port=3306 user=anonymous database=homo_sapiens_otherfeatures_116_38' AS public_core (TYPE mysql, READ_ONLY);
CREATE SCHEMA source_core;
CREATE TABLE source_core.meta AS FROM public_core.meta;
CREATE TABLE source_core.analysis AS FROM public_core.analysis;
CREATE TABLE source_core.attrib_type AS FROM public_core.attrib_type;
CREATE TABLE source_core.coord_system AS FROM public_core.coord_system;
CREATE TABLE source_core.seq_region AS FROM public_core.seq_region;
CREATE TABLE source_core.seq_region_attrib AS FROM public_core.seq_region_attrib;
CREATE TABLE source_core.gene AS FROM public_core.gene;
CREATE TABLE source_core.transcript AS FROM public_core.transcript;
CREATE TABLE source_core.transcript_attrib AS FROM public_core.transcript_attrib;
CREATE TABLE source_core.translation AS FROM public_core.translation;
CREATE TABLE source_core.translation_attrib AS FROM public_core.translation_attrib;
CREATE TABLE source_core.exon AS FROM public_core.exon;
CREATE TABLE source_core.exon_transcript AS FROM public_core.exon_transcript;
CREATE TABLE source_core.xref AS FROM public_core.xref;
CREATE TABLE source_core.external_db AS FROM public_core.external_db;
CHECKPOINT;
