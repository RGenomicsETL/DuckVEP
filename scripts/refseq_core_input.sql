-- The RefSeq transcripts of a VEP 116 GRCh38 RefSeq cache, presented as the core
-- schema that scripts/build_species_model.R reads (its CORE_INPUT_SQL argument).
-- CORE_DB is an otherfeatures snapshot from scripts/stage_human_otherfeatures.sql
-- with refseq_cache.rna_edits from scripts/stage_refseq_rna_edits.sql.
--
-- Transcript selection follows VEP 116 without --all_refseq:
--   Bio::EnsEMBL::VEP::AnnotationSource::Database::Transcript,
--   get_features_by_regions_uncached, lines 235-263: skip LRG_ regions, analysis
--   estgene and refseq_<species>_import; the display xref label replaces the
--   stable identifier. Its lines 266-270 (biotype artifact, readthrough_tra) are
--   applied by the model builder.
--   Bio::EnsEMBL::VEP::AnnotationType::Transcript::filter_transcript, lines
--   215-250, evaluated on the stable identifier before that replacement: a
--   stable identifier is required, and it, or the display xref label, must look
--   like a RefSeq accession; MT transcripts may also carry a gene-symbol
--   identifier.
CREATE SCHEMA core_input;
CREATE VIEW core_input.attrib_type AS FROM core_snapshot.source_core.attrib_type;
CREATE VIEW core_input.coord_system AS FROM core_snapshot.source_core.coord_system;
CREATE VIEW core_input.seq_region AS FROM core_snapshot.source_core.seq_region;
CREATE VIEW core_input.seq_region_attrib AS FROM core_snapshot.source_core.seq_region_attrib;
CREATE VIEW core_input.gene AS FROM core_snapshot.source_core.gene;
CREATE VIEW core_input.translation AS FROM core_snapshot.source_core.translation;
CREATE VIEW core_input.translation_attrib AS FROM core_snapshot.source_core.translation_attrib;
CREATE VIEW core_input.exon AS FROM core_snapshot.source_core.exon;
CREATE VIEW core_input.exon_transcript AS FROM core_snapshot.source_core.exon_transcript;
CREATE VIEW core_input.transcript AS
SELECT t.* REPLACE (coalesce(x.display_label, t.stable_id) AS stable_id)
FROM core_snapshot.source_core.transcript t
JOIN core_snapshot.source_core.seq_region s USING (seq_region_id)
LEFT JOIN core_snapshot.source_core.analysis a USING (analysis_id)
LEFT JOIN core_snapshot.source_core.xref x ON x.xref_id = t.display_xref_id
WHERE t.stable_id IS NOT NULL
  AND NOT regexp_matches(s.name, '^LRG_[0-9]+')
  AND coalesce(a.logic_name, '') <> 'estgene'
  AND NOT regexp_matches(coalesce(a.logic_name, ''), '^refseq_[a-z]+_import$')
  AND (regexp_matches(t.stable_id, '^[A-Z]{2}_[0-9]+')
       OR (s.name = 'MT' AND regexp_matches(t.stable_id, '^[0-9]{4}$|^(rna-)?[A-Z0-9]{3,}$'))
       OR regexp_matches(coalesce(x.display_label, ''), '^[A-Z]{2}_[0-9]+|^[0-9]{4}$'));
-- VEP annotates from the cache, whose transcripts carry the _rna_edit attributes
-- Ensembl derived from the NCBI transcript alignments in addition to those of the
-- otherfeatures schema. The cache table is therefore the only source of
-- _rna_edit: a selected transcript takes the rows that match its region and
-- accession, and has no edits when none match.
CREATE VIEW core_input.transcript_attrib AS
WITH rna_edit AS (
  SELECT attrib_type_id FROM core_snapshot.source_core.attrib_type WHERE code = '_rna_edit'
)
SELECT ta.*
FROM core_snapshot.source_core.transcript_attrib ta
WHERE ta.attrib_type_id <> (FROM rna_edit)
UNION ALL
SELECT DISTINCT t.transcript_id, (FROM rna_edit), e.rna_edit
FROM core_input.transcript t
JOIN core_snapshot.source_core.seq_region s USING (seq_region_id)
JOIN core_snapshot.refseq_cache.rna_edits e
  ON e.seq_region_name = s.name AND e.stable_id = t.stable_id;
