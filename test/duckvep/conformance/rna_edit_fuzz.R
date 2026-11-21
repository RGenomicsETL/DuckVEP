#!/usr/bin/env Rscript
# Write a VCF that saturates the neighbourhood of every RNA edit in a model.
#
# Three strata of genomic positions are covered, each with every variant shape:
#   edit      every base within `edit_flank` of an edit's genomic anchor
#   boundary  every base within `boundary_flank` of the CDS ends of an edited
#             coding transcript
#   random    `random_positions` seeded draws from the exons of edited
#             transcripts, widened by `random_flank` into the introns
#
# The VCF depends only on model_transcripts, model_regions and model_rna_edits
# of MODEL, the reference chunks, SEED, and the DuckDB version: sampling and
# hash() are DuckDB's, so a byte-identical VCF needs the same DuckDB release.
# A census of positions and variants per stratum is written to stdout.
#
# usage: rna_edit_fuzz.R MODEL.duckdb REFERENCE.parquet OUT.vcf [SEED]
#   MODEL.duckdb       DuckVEP model with model_rna_edits
#   REFERENCE.parquet  reference chunks (chrom, start, end, seq) of the model
#   SEED               integer, default 20261121

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 3:4) {
  stop("usage: rna_edit_fuzz.R MODEL.duckdb REFERENCE.parquet OUT.vcf [SEED]")
}
model <- normalizePath(args[[1]], mustWork = TRUE)
reference <- normalizePath(args[[2]], mustWork = TRUE)
out <- args[[3]]
seed <- if (length(args) == 4L) as.integer(args[[4]]) else 20261121L
stopifnot(!is.na(seed))

edit_flank <- 40L
boundary_flank <- 12L
random_flank <- 8L
random_positions <- 3000L
deletion_lengths <- c(1L, 2L, 3L, 4L, 8L, 9L, 10L)
insertion_lengths <- c(1L, 2L, 3L, 9L)
substitution_lengths <- c(2L, 3L)
longest <- max(deletion_lengths, substitution_lengths)

con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
run <- function(sql) invisible(DBI::dbExecute(con, sql))
quote_sql <- function(x) as.character(DBI::dbQuoteString(con, x))
int_list <- function(x) paste0("[", paste(x, collapse = ", "), "]")

run(paste0("ATTACH ", quote_sql(model), " AS model (READ_ONLY)"))

# One row per exon of every transcript that carries an RNA edit.
run("
CREATE TEMP TABLE edited_exons AS
SELECT t.transcript_index, r.seq_region_name AS chrom, t.strand,
       t.cds_start::BIGINT AS cds_start, t.cds_end::BIGINT AS cds_end,
       e.exon_start::BIGINT AS exon_start, e.exon_end::BIGINT AS exon_end,
       e.exon_cdna_start::BIGINT AS exon_cdna_start,
       e.exon_cdna_end::BIGINT AS exon_cdna_end
FROM model.model_transcripts t
JOIN model.model_regions r USING (seq_region), UNNEST(t.exons) AS x(e)
WHERE t.transcript_index IN (SELECT transcript_index FROM model.model_rna_edits)")

# An edit is anchored on the unedited bases that flank or carry it.
run("
CREATE TEMP TABLE edit_anchors AS
WITH lengths AS (
  SELECT transcript_index, max(exon_cdna_end) AS cdna_length
  FROM edited_exons GROUP BY transcript_index
), anchors AS (
  SELECT e.transcript_index,
         unnest([greatest(least(e.cdna_start::BIGINT, l.cdna_length), 1),
                 greatest(least(e.cdna_end::BIGINT, l.cdna_length), 1)]) AS cdna
  FROM model.model_rna_edits e JOIN lengths l USING (transcript_index)
)
SELECT DISTINCT x.chrom,
       CASE WHEN x.strand > 0 THEN x.exon_start + (a.cdna - x.exon_cdna_start)
            ELSE x.exon_end - (a.cdna - x.exon_cdna_start) END AS position
FROM anchors a JOIN edited_exons x
  ON x.transcript_index = a.transcript_index
 AND a.cdna BETWEEN x.exon_cdna_start AND x.exon_cdna_end")

run(sprintf("SELECT setseed(%.10f)", (seed %% 1000000L) / 1000000))
run(sprintf("
CREATE TEMP TABLE sites AS
WITH edit AS (
  SELECT chrom, unnest(range(position - %1$d, position + %1$d + 1)) AS position,
         'edit' AS stratum
  FROM edit_anchors
), boundary AS (
  SELECT chrom, unnest(range(b - %2$d, b + %2$d + 1)) AS position,
         'boundary' AS stratum
  FROM (SELECT DISTINCT chrom, unnest([cds_start, cds_end]) AS b
        FROM edited_exons WHERE cds_start IS NOT NULL)
), exonic AS (
  SELECT DISTINCT chrom,
         unnest(range(exon_start - %3$d, exon_end + %3$d + 1)) AS position
  FROM edited_exons
), random AS (
  SELECT chrom, position, 'random' AS stratum
  FROM (SELECT * FROM exonic ORDER BY chrom, position)
  USING SAMPLE reservoir(%4$d ROWS) REPEATABLE (%5$d)
)
SELECT chrom, position, min(stratum) AS stratum
FROM (FROM edit UNION ALL FROM boundary UNION ALL FROM random)
WHERE position > 1
GROUP BY chrom, position",
  edit_flank, boundary_flank, random_flank, random_positions, seed))

# Reference bases for each site and the `longest` bases that follow it.
run(sprintf("
CREATE TEMP TABLE bases AS
WITH needed AS (
  SELECT DISTINCT chrom, unnest(range(position, position + %d + 1)) AS position
  FROM sites
)
SELECT n.chrom, n.position,
       upper(substr(r.seq, n.position - r.\"start\", 1)) AS base
FROM needed n JOIN read_parquet(%s) r
  ON r.chrom = n.chrom AND n.position > r.\"start\" AND n.position <= r.\"end\"",
  longest, quote_sql(reference)))

run(sprintf("
CREATE TEMP TABLE spans AS
SELECT s.chrom, s.position, s.stratum,
       string_agg(b.base, '' ORDER BY b.position) AS bases
FROM sites s JOIN bases b
  ON b.chrom = s.chrom AND b.position BETWEEN s.position AND s.position + %1$d
GROUP BY ALL
HAVING length(bases) = %1$d + 1 AND regexp_full_match(bases, '[ACGT]+')",
  longest))

# Inserted and substituted bases are a pure function of seed, site and offset.
# The draw hashes one string: hash() over several arguments combines them so
# that the low bits of position and offset cancel, which leaves four sequences.
run(sprintf("
CREATE TEMP MACRO draw(position, salt, i) AS
  hash(concat_ws(':', %d, position, salt, i)) >> 17", seed))
run("
CREATE TEMP MACRO drawn_base(position, salt, i) AS
  substr('ACGT', 1 + (draw(position, salt, i) % 4)::INT, 1)")
run("
CREATE TEMP MACRO rotated(base, steps) AS
  substr('ACGT', 1 + (instr('ACGT', base) - 1 + steps) % 4, 1)")

run(sprintf("
CREATE TEMP TABLE variants AS
WITH snv AS (
  SELECT chrom, position, stratum, bases[1] AS ref, rotated(bases[1], k) AS alt
  FROM spans, unnest([1, 2, 3]) AS u(k)
), deletion AS (
  SELECT chrom, position, stratum, bases[1:k + 1] AS ref, bases[1] AS alt
  FROM spans, unnest(%1$s) AS u(k)
), insertion AS (
  SELECT chrom, position, stratum, bases[1] AS ref,
         bases[1] || list_aggregate(
           list_transform(range(k), lambda i: drawn_base(position, k, i)),
           'string_agg', '') AS alt
  FROM spans, unnest(%2$s) AS u(k)
), substitution AS (
  SELECT chrom, position, stratum, bases[1:k] AS ref,
         list_aggregate(
           list_transform(range(1, k + 1), lambda i:
             rotated(bases[i], 1 + (draw(position, -k, i) %% 3)::INT)),
           'string_agg', '') AS alt
  FROM spans, unnest(%3$s) AS u(k)
)
SELECT chrom, position, ref, alt, min(stratum) AS stratum
FROM (FROM snv UNION ALL FROM deletion UNION ALL FROM insertion
      UNION ALL FROM substitution)
GROUP BY ALL",
  int_list(deletion_lengths), int_list(insertion_lengths),
  int_list(substitution_lengths)))

lines <- DBI::dbGetQuery(con, "
SELECT concat_ws(chr(9), chrom, position,
                 concat_ws(':', 'duckvep', chrom, position, ref, alt),
                 ref, alt, '.', 'PASS', '.') AS line
FROM variants
ORDER BY chrom, position, ref, alt")$line
writeLines(
  c("##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", lines),
  out
)

census <- DBI::dbGetQuery(con, "
SELECT stratum, count(DISTINCT position) AS positions, count(*) AS variants
FROM variants GROUP BY stratum ORDER BY stratum")
write.table(census, stdout(), sep = "\t", quote = FALSE, row.names = FALSE)
