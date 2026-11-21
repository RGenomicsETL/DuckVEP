-- Census of the RefSeq cache RNA edits, as tabulated in
-- benchmarks/data/human_refseq_grch38_sources.md. Run against an otherfeatures
-- snapshot holding refseq_cache.rna_edits:
--   duckdb -readonly otherfeatures.duckdb -f scripts/refseq_rna_edit_census.sql
-- An edit "S E SEQ" replaces cDNA positions S..E with SEQ; E = S - 1 inserts.
-- L is the summed exon length of the otherfeatures transcript.
CREATE TEMP TABLE edit AS
SELECT *, split_part(rna_edit, ' ', 1)::BIGINT AS s,
       split_part(rna_edit, ' ', 2)::BIGINT AS e,
       split_part(rna_edit, ' ', 3) AS seq
FROM refseq_cache.rna_edits;

CREATE TEMP TABLE cdna_length AS
SELECT s.name AS seq_region_name, coalesce(x.display_label, t.stable_id) AS stable_id,
       list(DISTINCT l.len) AS lens
FROM (SELECT et.transcript_id, sum(x.seq_region_end - x.seq_region_start + 1) AS len
      FROM source_core.exon_transcript et JOIN source_core.exon x USING (exon_id)
      GROUP BY ALL) l
JOIN source_core.transcript t USING (transcript_id)
JOIN source_core.seq_region s USING (seq_region_id)
JOIN source_core.analysis a USING (analysis_id)
LEFT JOIN source_core.xref x ON x.xref_id = t.display_xref_id
WHERE a.logic_name = 'refseq_import'
GROUP BY ALL;

CREATE TEMP TABLE classified AS
SELECT edit.*, cdna_length.lens, (seq_region_name IN ('1','2','3','4','5','6','7','8','9','10','11',
  '12','13','14','15','16','17','18','19','20','21','22','X','Y','MT')) AS primary_assembly,
  CASE
    WHEN e = s - 1 AND s = 1 THEN '5'' insertion'
    WHEN e = s - 1 AND list_contains(lens, s - 1) THEN '3'' append'
    WHEN e = s - 1 THEN 'internal insertion'
    WHEN seq = '' THEN 'deletion'
    WHEN e - s + 1 = length(seq) AND length(seq) = 1 THEN 'single-base substitution'
    WHEN e - s + 1 = length(seq) THEN 'multi-base substitution'
    ELSE 'length-changing replacement'
  END AS class
FROM edit LEFT JOIN cdna_length USING (seq_region_name, stable_id);

SELECT count(*) AS edits, count(DISTINCT (seq_region_name, stable_id)) AS transcripts,
       count(DISTINCT stable_id) AS accessions,
       count(*) FILTER (WHERE lens IS NULL) AS without_otherfeatures_transcript,
       count(*) FILTER (WHERE len(lens) > 1) AS ambiguous_length,
       count(*) FILTER (WHERE list_max(lens) + 1 < s OR list_max(lens) < e) AS beyond_cdna
FROM classified;

SELECT class, count(*) AS edits, count(DISTINCT (seq_region_name, stable_id)) AS transcripts,
       count(*) FILTER (WHERE regexp_full_match(seq, 'A+')) AS poly_a
FROM classified GROUP BY ALL ORDER BY edits DESC;

SELECT coalesce(bam_edit_status, '(unset)') AS status, primary_assembly,
       count(DISTINCT (seq_region_name, stable_id)) AS transcripts, count(*) AS edits,
       count(DISTINCT (seq_region_name, stable_id)) FILTER (WHERE e - s + 1 <> length(seq)) AS with_length_change
FROM classified GROUP BY ALL ORDER BY ALL;

SELECT coalesce(bam_edit_status, '(unset)') AS status, class, count(*) AS edits
FROM classified WHERE coalesce(bam_edit_status, '') <> 'ok' GROUP BY ALL ORDER BY ALL;

SELECT primary_assembly, max(n) AS max_edits_per_transcript
FROM (SELECT seq_region_name, stable_id, primary_assembly, count(*) AS n
      FROM classified GROUP BY ALL)
GROUP BY ALL ORDER BY ALL;

SELECT count(*) AS accessions_with_region_specific_edits
FROM (SELECT stable_id
      FROM (SELECT stable_id, seq_region_name, string_agg(rna_edit, ';' ORDER BY rna_edit) AS edits
            FROM edit GROUP BY ALL)
      GROUP BY stable_id HAVING count(DISTINCT edits) > 1);
