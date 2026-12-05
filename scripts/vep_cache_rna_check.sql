-- The modelled RNA-edited transcripts against the edited sequences and coding
-- bounds that VEP serialised in the cache. scripts/build_cache_model.R runs it
-- on model_transcripts, model_rna_edits and vep_cache and stops on a row of
-- vep_cache_rna_check with cdna_eq, cds_eq or bounds_eq false, except for the
-- class start_in_insertion: the cache's coding start lies in bases that an RNA
-- insertion adds before the first genomic base of the cDNA, which the model's
-- raw-cDNA coding authority cannot express. scripts/build_cache_model.R
-- withholds those transcripts' coding sequences (sequence_withheld_reason =
-- 'rna_edit') and lists them.
--
-- The model holds the unedited cDNA and the edit list; the edited cDNA is the
-- unedited one with each edit [cdna_start, cdna_end] replaced by its
-- alternate sequence. A raw coding start p maps to p plus the length change of
-- the edits that end before p; a raw coding end maps to p plus the change of
-- the edits that end at or before p. A transcript whose edits leave the CDS
-- unchanged has no raw coding authority (rna_cds_cdna_start NULL); only its
-- CDS sequence is compared. The cache does not hold spliced_seq for every
-- transcript; cdna_eq is NULL then.
CREATE OR REPLACE TEMP TABLE vep_cache_rna_check AS
WITH edits AS (
    SELECT transcript_index, CAST(cdna_start AS BIGINT) AS s, CAST(cdna_end AS BIGINT) AS e,
           coalesce(alternate_sequence, '') AS alt,
           row_number() OVER (PARTITION BY transcript_index ORDER BY cdna_start, cdna_end) AS k
    FROM model_rna_edits
),
pieces AS (
    SELECT transcript_index, k, s, e, alt,
           coalesce(lag(e) OVER (PARTITION BY transcript_index ORDER BY k), 0) AS prev_end
    FROM edits
),
edited AS (
    SELECT p.transcript_index,
           string_agg(substr(CAST(t.cdna_sequence AS VARCHAR), p.prev_end + 1, p.s - 1 - p.prev_end) || p.alt, ''
                      ORDER BY p.k)
             || substr(CAST(t.cdna_sequence AS VARCHAR), max(p.e) + 1) AS cdna,
           list(struct_pack(s := p.s, e := p.e, d := length(p.alt) - (p.e - p.s + 1))) AS shifts
    FROM pieces p JOIN model_transcripts t USING (transcript_index)
    GROUP BY p.transcript_index, t.cdna_sequence
),
leading_insertions AS (
    SELECT transcript_index, coalesce(sum(length(alt)) FILTER (WHERE s = 1 AND e = 0), 0) AS inserted
    FROM edits GROUP BY transcript_index
)
SELECT t.transcript_index, t.transcript_stable_id, t.sequence_withheld_reason,
       t.cds_start IS NOT NULL AS coding,
       CASE WHEN c.spliced_seq IS NOT NULL THEN e.cdna = c.spliced_seq END AS cdna_eq,
       t.cds_start IS NULL OR t.sequence_withheld_reason IS NOT NULL
         OR CAST(t.cds_sequence AS VARCHAR) IS NOT DISTINCT FROM c.translateable_seq AS cds_eq,
       t.cds_start IS NULL OR t.sequence_withheld_reason IS NOT NULL
         OR t.rna_cds_cdna_start IS NULL
         OR (t.rna_cds_cdna_start
               + coalesce(list_sum(list_transform(list_filter(e.shifts, lambda x: x.e < t.rna_cds_cdna_start),
                                                  lambda x: x.d)), 0) = c.cdna_coding_start
             AND t.rna_cds_cdna_end
               + coalesce(list_sum(list_transform(list_filter(e.shifts, lambda x: x.e <= t.rna_cds_cdna_end),
                                                  lambda x: x.d)), 0) = c.cdna_coding_end) AS bounds_eq,
       t.cds_start IS NOT NULL AND c.cdna_coding_start IS NOT NULL AND c.cdna_coding_start <= l.inserted
         AS start_in_insertion,
       t.rna_cds_cdna_start, t.rna_cds_cdna_end, c.cdna_coding_start, c.cdna_coding_end, l.inserted,
       length(CAST(t.cds_sequence AS VARCHAR)) AS model_cds_length, length(c.translateable_seq) AS cache_cds_length
FROM model_transcripts t
JOIN cache_transcripts c ON c.model_tx_id = t.source_transcript_id
LEFT JOIN edited e USING (transcript_index)
LEFT JOIN leading_insertions l USING (transcript_index)
WHERE (t.transcript_flags & 256) != 0;
