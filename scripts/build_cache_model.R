#!/usr/bin/env Rscript
# Build a DuckVEP model from a VEP cache directory (SPECIES/VERSION, Storable).
#
#   build_cache_model.R CACHE_DIR SELECTION REFERENCE_PARQUET FASTA MODEL_DB ASSEMBLY SOURCE_VERSION EXTENSION
#
# SELECTION is the transcripts argument of duckvep_vep_cache_transcripts:
# ensembl, refseq (VEP --refseq) or merged (VEP --merged). Transcripts on
# contigs outside the staged FASTA (REFERENCE_PARQUET) are not modelled.
# scripts/vep_cache_core_input.sql presents the cache as the core schema that
# the duckvep_ensembl_*_sql builders read. For a transcript with RNA edits the
# cache holds the edited cDNA, CDS and coding bounds that VEP uses; the
# builder checks the model against them and stops on a difference. A transcript
# whose CDS starts in bases a 5' RNA insertion adds has its coding sequence
# withheld (sequence_withheld_reason = 'rna_edit') and is listed by the build.
# The receipt's source SHA-256 is the SHA-256 of the manifest of region files
# (relative path and SHA-256, one per line, sorted by path).
suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
  library(digest)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 8L) {
  stop("usage: build_cache_model.R CACHE_DIR SELECTION REFERENCE_PARQUET FASTA MODEL_DB ASSEMBLY SOURCE_VERSION EXTENSION",
       call. = FALSE)
}
cache_dir <- normalizePath(args[[1L]], mustWork = TRUE)
selection <- args[[2L]]
stopifnot(selection %in% c("ensembl", "refseq", "merged"),
          all(file.exists(args[c(3L, 4L, 8L)])), !file.exists(args[[5L]]))
script_dir <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])))

region_files <- sort(list.files(cache_dir, pattern = "^[0-9]+-[0-9]+\\.gz$",
                                recursive = TRUE))
manifest <- paste0(region_files, "\t",
  vapply(file.path(cache_dir, region_files), digest, "", algo = "sha256", file = TRUE),
  collapse = "\n")
source_sha <- digest(manifest, algo = "sha256", serialize = FALSE)
reference_sha <- digest(file = args[[4L]], algo = "sha256")

con <- dbConnect(duckdb(shared_home = FALSE,
                        config = list(allow_unsigned_extensions = "true")),
                 dbdir = args[[5L]])
on.exit(dbDisconnect(con, shutdown = TRUE))
q <- function(x) as.character(dbQuoteString(con, x))
run <- function(...) invisible(dbExecute(con, paste0(...)))
run("SET threads=2")
run("LOAD ", q(normalizePath(args[[8L]])))
run("CREATE TABLE reference_chunks AS FROM read_parquet(", q(normalizePath(args[[3L]])), ")")
run("CREATE TABLE cache_assembly AS SELECT ", q(args[[6L]]), " AS assembly")
# Sequences are kept for the RNA-edited transcripts only: the model takes the
# others from the FASTA.
run("CREATE TABLE vep_cache AS SELECT * EXCLUDE (spliced_seq, translateable_seq, peptide), ",
    "CASE WHEN list_contains(list_transform(attributes, lambda a: a.code), '_rna_edit') ",
    "THEN spliced_seq END AS spliced_seq, ",
    "CASE WHEN list_contains(list_transform(attributes, lambda a: a.code), '_rna_edit') ",
    "THEN translateable_seq END AS translateable_seq ",
    "FROM duckvep_vep_cache_transcripts(", q(cache_dir), ", transcripts := ", q(selection), ") ",
    "WHERE seq_region_name IN (SELECT DISTINCT chrom FROM reference_chunks)")
run(paste(readLines(file.path(script_dir, "vep_cache_core_input.sql"), warn = FALSE), collapse = "\n"))

run("CREATE TABLE model_regions AS FROM query(duckvep_ensembl_regions_sql(",
    "'core_input', 'reference_chunks', ", q(args[[6L]]), "))")
run("CREATE TABLE model_transcripts AS FROM query(duckvep_ensembl_transcripts_sql(",
    "'core_input', 'reference_chunks', ", q(args[[6L]]), "))")
# Record the transcript source ('Ensembl' or 'RefSeq') on model_transcripts so
# queries joining model_transcripts retain provenance on merged models.
default_source <- if (selection == "ensembl") "'Ensembl'" else if (selection == "refseq") "'RefSeq'" else "NULL::VARCHAR"
run("ALTER TABLE model_transcripts ADD COLUMN transcript_source VARCHAR")
run("UPDATE model_transcripts t ",
    "SET transcript_source = coalesce(c.source_cache, ", default_source, ") ",
    "FROM cache_transcripts c WHERE c.model_tx_id = t.source_transcript_id")
# The edit programme of the transcripts flagged DUCKVEP_TX_RNA_EDIT (bit 8),
# applied by the loader to their unedited cDNA.
edited <- dbGetQuery(con, "SELECT count(*) AS n FROM model_transcripts WHERE (transcript_flags & 256) != 0")$n
if (edited > 0) {
  run("CREATE TABLE model_rna_edits AS FROM query(duckvep_ensembl_rna_edits_sql(",
      "'core_input', 'model_transcripts'))")
  # An RNA-edited transcript whose cache entry holds no spliced_seq (BAM edit
  # failed, or never attempted) gets the unedited Transcript::spliced_seq at
  # run time: DUCKVEP_TX_RNA_EDIT_UNEDITED_SPLICED_SEQ (bit 19).
  run("UPDATE model_transcripts SET transcript_flags = transcript_flags | 524288 ",
      "WHERE (transcript_flags & 256) != 0 AND source_transcript_id IN ",
      "(SELECT model_tx_id FROM cache_transcripts WHERE spliced_seq IS NULL)")
}
# The edited cDNA, CDS and coding bounds of every modelled RNA-edited
# transcript must be the ones VEP serialised; see vep_cache_rna_check.sql.
# Transcripts whose cached CDS starts inside a 5' RNA insertion cannot be
# expressed under the raw-cDNA coding authority, so their coding sequences are
# withheld before the model receipt is recorded.
if (edited > 0) {
  run(paste(readLines(file.path(script_dir, "vep_cache_rna_check.sql"), warn = FALSE), collapse = "\n"))
  rna_check <- dbGetQuery(con, "FROM vep_cache_rna_check")
  bad <- rna_check[!rna_check$start_in_insertion &
                   (rna_check$cdna_eq %in% FALSE | !rna_check$cds_eq | !rna_check$bounds_eq), ]
  if (nrow(bad)) {
    print(utils::head(bad, 20L))
    stop(nrow(bad), " RNA-edited transcripts differ from the cache", call. = FALSE)
  }
  withheld <- rna_check[rna_check$start_in_insertion, ]
  if (nrow(withheld)) {
    run("UPDATE model_transcripts ",
        "SET cds_sequence = NULL, codon_table = NULL, ",
        "pre_cds_sequence = NULL, post_cds_sequence = NULL, ",
        "rna_cds_cdna_start = NULL, rna_cds_cdna_end = NULL, ",
        "rna_codon_table = NULL, ",
        "peptide_edits = []::STRUCT(protein_position UINTEGER, alternate_amino_acid VARCHAR, edit_code VARCHAR)[], ",
        "sequence_withheld_reason = coalesce(sequence_withheld_reason, 'rna_edit') ",
        "WHERE transcript_index IN (SELECT transcript_index FROM vep_cache_rna_check WHERE start_in_insertion)")
  }
  cat(nrow(rna_check) - nrow(withheld), "RNA-edited transcripts match the cache;", nrow(withheld),
      "start their cache CDS in a 5' RNA insertion and have their coding sequence withheld:\n")
  if (nrow(withheld)) {
    print(withheld[, c("transcript_stable_id", "cdna_coding_start", "cdna_coding_end", "inserted",
                       "model_cds_length", "cache_cds_length")], row.names = FALSE)
  }
}
filter <- paste0("VEP cache ", basename(cache_dir), " transcripts=", selection,
                 "; stable_id present; FASTA regions")
run("CREATE TABLE model_receipt AS FROM query(duckvep_model_receipt_sql(",
    "'model_regions', 'model_transcripts', 'vep_cache', ", q(args[[7L]]), ", ",
    q(args[[6L]]), ", ", q(source_sha), ", ", q(reference_sha), ", ", q(filter), "))")
run("DROP TABLE reference_chunks")
run("DROP TABLE cache_assembly")
run("DROP TABLE cache_regions")
run("DROP TABLE cache_transcripts")
run("DROP TABLE cache_coding_bounds")
run("DROP TABLE vep_cache")
run("DROP SCHEMA core_input CASCADE")
run("CHECKPOINT")
print(dbGetQuery(con, "SELECT * FROM model_receipt"))
