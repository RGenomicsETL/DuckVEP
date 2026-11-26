-- The transcripts of a VEP cache, presented as the Ensembl core schema that
-- duckvep_ensembl_regions_sql, duckvep_ensembl_transcripts_sql and
-- duckvep_ensembl_rna_edits_sql read. scripts/build_cache_model.R runs it after
-- it has created
--   vep_cache         FROM duckvep_vep_cache_transcripts(CACHE_DIR, transcripts := ...)
--   reference_chunks  the staged FASTA (chrom, start, end, seq)
--   cache_assembly    one row, one column: the assembly name
--
-- The cache keeps the transcript and translation dbIDs of the source database;
-- they become transcript_id and translation_id. It keeps no seq_region, gene or
-- exon dbIDs: seq_region_id numbers the FASTA contigs by name, gene_id numbers
-- the (region, gene stable identifier) pairs, exon_id numbers the exons of each
-- transcript in rank order. A FASTA contig without cache transcripts has no
-- known coordinate system; it gets a coordinate system without name or rank.
-- The cache keeps no gene biotype and no upstream_ATG attribute. It keeps the
-- CCDS identifier as a transcript field ('-' for none), which becomes the
-- ccds_transcript attribute.
--
-- The cache keeps no _transl_start or _transl_end attribute: it keeps the
-- coding bounds in the edited cDNA that Bio::EnsEMBL::Transcript computed,
-- cdna_coding_start and cdna_coding_end. Without those attributes the API
-- derives a bound from the translation and shifts it by every _rna_edit
-- before it (a start by the edits that start before it, an end by the edits
-- that start at or before the base after it, in descending edit order). A
-- cached bound that differs from that derivation was set by the attribute;
-- it becomes the attribute again.
CREATE SCHEMA core_input;

CREATE TABLE core_input.attrib_type AS
SELECT CAST(row_number() OVER (ORDER BY code) AS BIGINT) AS attrib_type_id, code
FROM (
    SELECT DISTINCT a.code FROM vep_cache, unnest(attributes) u(a) WHERE a.code IS NOT NULL
    UNION SELECT DISTINCT q.code FROM vep_cache, unnest(translation_edits) u(q) WHERE q.code IS NOT NULL
    UNION SELECT 'ccds_transcript'
    UNION SELECT '_transl_start'
    UNION SELECT '_transl_end'
    UNION SELECT 'circular_seq'
    UNION SELECT 'codon_table'
);

CREATE TABLE core_input.coord_system AS
WITH named AS (
    SELECT DISTINCT coord_system_name AS name, coord_system_version AS version, coord_system_rank AS rank
    FROM vep_cache
)
SELECT CAST(row_number() OVER (ORDER BY rank, name, version) AS BIGINT) AS coord_system_id,
       CAST(1 AS BIGINT) AS species_id, name, version, rank
FROM named
UNION ALL
SELECT 0, 1, NULL, (SELECT assembly FROM cache_assembly), NULL;

CREATE TABLE cache_regions AS
SELECT seq_region_name,
       min(seq_region_length) AS seq_region_length,
       count(DISTINCT seq_region_length) AS length_count,
       bool_or(coalesce(circular, false)) AS circular,
       count(DISTINCT coalesce(circular, false)) AS circular_count,
       min(coord_system_name) AS coord_system_name,
       min(coord_system_version) AS coord_system_version,
       min(coord_system_rank) AS coord_system_rank,
       count(DISTINCT (coord_system_name, coord_system_version, coord_system_rank)) AS coord_system_count,
       list(DISTINCT coalesce(codon_table, 1)) AS codon_tables
FROM vep_cache GROUP BY seq_region_name;

SELECT CASE WHEN EXISTS (SELECT 1 FROM cache_regions
                         WHERE length_count > 1 OR circular_count > 1 OR coord_system_count > 1)
            THEN error('vep_cache_core_input: transcripts of one region disagree on its length, circularity or coordinate system')
            WHEN (SELECT count(*) FROM vep_cache) != (SELECT count(DISTINCT transcript_id) FROM vep_cache)
            THEN error('vep_cache_core_input: transcript dbIDs are not unique')
            WHEN EXISTS (SELECT 1 FROM vep_cache WHERE translation_id IS NOT NULL AND
                         (translation_start_exon IS NULL OR translation_end_exon IS NULL))
            THEN error('vep_cache_core_input: a translation lacks its start or end exon')
            ELSE true END AS valid;

CREATE TABLE core_input.seq_region AS
WITH fasta AS (SELECT chrom AS name, max("end") AS length FROM reference_chunks GROUP BY chrom)
SELECT CAST(row_number() OVER (ORDER BY f.name) AS BIGINT) AS seq_region_id, f.name,
       coalesce(c.seq_region_length, f.length) AS length,
       coalesce(cs.coord_system_id, 0) AS coord_system_id
FROM fasta f
LEFT JOIN cache_regions c ON c.seq_region_name = f.name
LEFT JOIN core_input.coord_system cs
  ON cs.name IS NOT DISTINCT FROM c.coord_system_name AND cs.version IS NOT DISTINCT FROM c.coord_system_version
 AND cs.rank IS NOT DISTINCT FROM c.coord_system_rank AND c.seq_region_name IS NOT NULL;

CREATE TABLE core_input.seq_region_attrib AS
SELECT sr.seq_region_id, aty.attrib_type_id, '1' AS value
FROM cache_regions c JOIN core_input.seq_region sr ON sr.name = c.seq_region_name
JOIN core_input.attrib_type aty ON aty.code = 'circular_seq'
WHERE c.circular
UNION ALL
SELECT sr.seq_region_id, aty.attrib_type_id, CAST(t.codon_table AS VARCHAR)
FROM cache_regions c JOIN core_input.seq_region sr ON sr.name = c.seq_region_name
JOIN core_input.attrib_type aty ON aty.code = 'codon_table',
unnest(c.codon_tables) t(codon_table)
WHERE c.codon_tables != [1];

CREATE TABLE core_input.gene AS
SELECT CAST(row_number() OVER (ORDER BY seq_region_name, gene_stable_id) AS BIGINT) AS gene_id,
       seq_region_name, gene_stable_id AS stable_id, CAST(min(gene_version) AS BIGINT) AS version,
       CAST(NULL AS VARCHAR) AS biotype
FROM vep_cache GROUP BY seq_region_name, gene_stable_id;

CREATE TABLE core_input.transcript AS
SELECT c.transcript_id, g.gene_id, sr.seq_region_id,
       c.transcript_start AS seq_region_start, c.transcript_end AS seq_region_end,
       c.strand AS seq_region_strand, c.biotype, c.stable_id, c.version, 1 AS is_current
FROM vep_cache c
JOIN core_input.seq_region sr ON sr.name = c.seq_region_name
JOIN core_input.gene g ON g.seq_region_name = c.seq_region_name
                      AND g.stable_id IS NOT DISTINCT FROM c.gene_stable_id;

CREATE TABLE cache_coding_bounds AS
WITH translated AS (
    SELECT c.transcript_id, c.cdna_coding_start, c.cdna_coding_end,
           list_sum(list_transform(list_filter(c.exons, lambda e: e.rank < c.translation_start_exon),
                                   lambda e: e.exon_end - e.exon_start + 1)) AS before_start,
           list_sum(list_transform(list_filter(c.exons, lambda e: e.rank < c.translation_end_exon),
                                   lambda e: e.exon_end - e.exon_start + 1)) AS before_end,
           c.translation_start, c.translation_end,
           list_sort(list_transform(
               list_filter(c.attributes, lambda a: a.code = '_rna_edit'),
               lambda a: struct_pack(
                   s := CAST(split_part(a.value, ' ', 1) AS BIGINT),
                   d := length(split_part(a.value, ' ', 3))
                        - (CAST(split_part(a.value, ' ', 2) AS BIGINT) - CAST(split_part(a.value, ' ', 1) AS BIGINT) + 1))),
               'DESC') AS edits
    FROM vep_cache c
    WHERE c.translation_id IS NOT NULL
      AND list_contains(list_transform(c.attributes, lambda a: a.code), '_rna_edit')
),
derived AS (
    SELECT transcript_id, cdna_coding_start, cdna_coding_end,
           list_reduce(edits, lambda p, x: CASE WHEN x.s < p THEN p + x.d ELSE p END,
                       coalesce(before_start, 0) + translation_start) AS start_derived,
           list_reduce(edits, lambda p, x: CASE WHEN x.s <= p + 1 THEN p + x.d ELSE p END,
                       coalesce(before_end, 0) + translation_end) AS end_derived
    FROM translated
)
SELECT transcript_id, '_transl_start' AS code, cdna_coding_start AS cached, start_derived AS derived FROM derived
UNION ALL
SELECT transcript_id, '_transl_end', cdna_coding_end, end_derived FROM derived;

CREATE TABLE core_input.transcript_attrib AS
SELECT c.transcript_id, aty.attrib_type_id, a.value
FROM vep_cache c, unnest(c.attributes) u(a)
JOIN core_input.attrib_type aty ON aty.code = a.code
UNION ALL
SELECT c.transcript_id, aty.attrib_type_id, c.ccds
FROM vep_cache c JOIN core_input.attrib_type aty ON aty.code = 'ccds_transcript'
WHERE c.ccds IS NOT NULL AND c.ccds != '-'
UNION ALL
SELECT b.transcript_id, aty.attrib_type_id, CAST(b.cached AS VARCHAR)
FROM cache_coding_bounds b JOIN core_input.attrib_type aty ON aty.code = b.code
WHERE b.cached IS DISTINCT FROM b.derived;

CREATE TABLE core_input.exon AS
SELECT CAST(row_number() OVER (ORDER BY c.transcript_id, e.rank) AS BIGINT) AS exon_id,
       c.transcript_id, e.rank, sr.seq_region_id,
       e.exon_start AS seq_region_start, e.exon_end AS seq_region_end, e.strand AS seq_region_strand,
       e.phase, e.end_phase, e.stable_id
FROM vep_cache c, unnest(c.exons) u(e)
JOIN core_input.seq_region sr ON sr.name = c.seq_region_name;

CREATE TABLE core_input.exon_transcript AS
SELECT exon_id, transcript_id, rank FROM core_input.exon;

CREATE TABLE core_input.translation AS
SELECT c.translation_id, c.transcript_id,
       c.translation_start AS seq_start, se.exon_id AS start_exon_id,
       c.translation_end AS seq_end, ee.exon_id AS end_exon_id,
       c.translation_stable_id AS stable_id, c.translation_version AS version
FROM vep_cache c
JOIN core_input.exon se ON se.transcript_id = c.transcript_id AND se.rank = c.translation_start_exon
JOIN core_input.exon ee ON ee.transcript_id = c.transcript_id AND ee.rank = c.translation_end_exon
WHERE c.translation_id IS NOT NULL;

CREATE TABLE core_input.translation_attrib AS
SELECT c.translation_id, aty.attrib_type_id,
       concat_ws(' ', CAST(q.edit_start AS VARCHAR), CAST(q.edit_end AS VARCHAR), q.alt_seq) AS value
FROM vep_cache c, unnest(c.translation_edits) u(q)
JOIN core_input.attrib_type aty ON aty.code = q.code
WHERE c.translation_id IS NOT NULL;
