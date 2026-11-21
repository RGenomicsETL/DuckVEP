# Homo sapiens GRCh38 RefSeq source pins (Ensembl 116)

| Resource | Source | SHA-256 |
| --- | --- | --- |
| Public otherfeatures | `mysql://anonymous@ensembldb.ensembl.org:3306/homo_sapiens_otherfeatures_116_38` | Pinned by table row counts below |
| RefSeq VEP cache | `https://ftp.ensembl.org/pub/release-116/variation/indexed_vep_cache/homo_sapiens_refseq_vep_116_GRCh38.tar.gz` | `0427dd48d05d15be2486ceffff047be8153ea5e7b65391918d25efcb054f7f77` |
| Cache RNA edits | `scripts/extract_refseq_rna_edits.pl` on the unpacked cache | `3fdde9e9f6bd4236d3d78d2ac8a30599b3e2f9a9dfec75b65a13271d8fa25196` (`refseq_rna_edits.tsv`, 34,085 rows) |
| | tracked `benchmarks/data/human_refseq_grch38_rna_edits.parquet`, the same rows | `6fdaa8924e740aaef5e917ef795b6d20ee28a5106a17ec68f8dea3f95b7937e5` (326 kB) |
| VEP selection code | ensembl-vep 116.0 `modules/Bio/EnsEMBL/VEP/AnnotationSource/Database/Transcript.pm` | `f1e0bc5c17c464e734544a805fa0378442fcfebc43b845540c75fbdc3332328d` |
| | ensembl-vep 116.0 `modules/Bio/EnsEMBL/VEP/AnnotationType/Transcript.pm` | `803062b33299d63225966c22cf27460b5926ba3a68df18449f7e2404b8069504` |

The cache `info.txt` names its sources: `GCF_000001405.40-RS_2025_08` annotation,
`GCF_000001405.40_GRCh38.p14_knownrefseq_alns.bam` alignments, and assembly
GRCh38.p14.

The public MySQL server asserts no digest, and a DuckDB file is not byte-stable
across stagings, so the snapshot is pinned by the row counts of the tables
`scripts/stage_human_otherfeatures.sql` copies: meta 201, analysis 19,
attrib_type 380, coord_system 9, seq_region 268,640, seq_region_attrib 8,944,
gene 364,419, transcript 549,339, transcript_attrib 227,951, translation
247,907, translation_attrib 20,785, exon 2,584,174, exon_transcript 4,527,798,
xref 643,472, external_db 501.

## Build

The model needs the otherfeatures snapshot and the tracked RNA-edit table; the
RefSeq cache is not a build input.

```sh
W=/tmp/duckvep-refseq
mkdir -p "$W"
duckdb-1.5.1 -bail "$W/otherfeatures.duckdb" -f scripts/stage_human_otherfeatures.sql
duckdb -bail "$W/otherfeatures.duckdb" \
  -c "SET VARIABLE refseq_rna_edits = 'benchmarks/data/human_refseq_grch38_rna_edits.parquet'" \
  -f scripts/stage_refseq_rna_edits.sql
Rscript scripts/stage_species_reference.R GRCh38.fa "$W/reference.duckdb" "$W/reference_chunks.parquet"
Rscript scripts/build_species_model.R "$W/otherfeatures.duckdb" "$W/reference_chunks.parquet" \
  GRCh38.fa "$W/refseq.duckdb" GRCh38 116 build/release/duckvep.duckdb_extension \
  scripts/refseq_core_input.sql
```

The FASTA bounds the model regions: a single-chromosome FASTA gives a
single-chromosome model. The snapshot is staged with DuckDB 1.5.1, whose mysql
extension reads the public server; the later steps run on DuckDB 2.0, and the
models they write need a DuckDB 2.0 client.

The RNA-edit table is regenerated from the unpacked cache with the perl of a VEP
install, then converted to Parquet with the `COPY` in
`scripts/stage_refseq_rna_edits.sql`:

```sh
perl scripts/extract_refseq_rna_edits.pl \
  "$W/cache/homo_sapiens_refseq/116_GRCh38" "$W/refseq_rna_edits.tsv" 8
```

## Transcript selection

`scripts/refseq_core_input.sql` presents the otherfeatures schema as a core schema
and keeps the transcripts VEP 116 keeps when it builds a RefSeq cache without
`--all_refseq`:

| Rule | VEP source |
| --- | --- |
| Skip sequence regions named `LRG_<digits>…` | `AnnotationSource/Database/Transcript.pm` line 235 |
| A stable identifier is required | `AnnotationType/Transcript.pm` `filter_transcript`, line 220 |
| The stable identifier matches `^[A-Z]{2}_\d+`, or on MT matches `^\d{4}$\|^(rna-)?[A-Z0-9]{3,}$`, or the display xref label matches `^[A-Z]{2}_\d+\|^\d{4}$` | `filter_transcript`, lines 236-247 |
| Skip analysis `estgene` | `AnnotationSource/Database/Transcript.pm` line 252 |
| Skip analysis `refseq_<species>_import` (non-GRCh37) | line 255 |
| The display xref label replaces the stable identifier | lines 262-263 |
| Skip biotype `artifact` and `readthrough_tra` transcripts | lines 266-270; applied by the model builder |

The stable-identifier rules see the otherfeatures identifier (`rna-NM_…`), so in
practice the display xref label (`NM_…`) admits the transcript. On this snapshot
every admitted transcript has analysis `refseq_import`, none is `artifact` or
`readthrough_tra`, and the 197,211 (region, accession) pairs equal, in both
directions, the cached transcripts whose identifier passes `filter_transcript`.
The cache files also hold 258,221 other transcripts (203,755 `compmerge.*`,
35,587 CCDS, and records named by gene symbol) that VEP drops at run time.

## RNA edits

VEP 116 annotates from the cache, whose transcripts carry the `_rna_edit`
attributes Ensembl derived from the NCBI transcript alignments
(`_bam_edit_status`). The otherfeatures schema does not hold them. The core-input
view takes `_rna_edit` from `refseq_cache.rna_edits` only; a transcript without
rows there has no edits. Rows are keyed by region and accession because 823
accessions carry different edit sets on different regions (primary assembly,
alternative haplotypes, patches).

Census of the RNA-edit table from `scripts/refseq_rna_edit_census.sql`. Every
row matches one `refseq_import` transcript of the otherfeatures snapshot by region
and accession. An edit `S E SEQ` replaces cDNA positions `S..E` of the
genome-derived cDNA with `SEQ`; *L* is the summed exon length of the otherfeatures
transcript.

| Class | Definition | Edits | Transcripts | Poly-A `SEQ` |
| --- | --- | ---: | ---: | ---: |
| Single-base substitution | `E = S`, one base | 23,554 | 5,084 | 5,572 |
| Multi-base substitution | `E - S + 1 = len(SEQ) > 1` | 1,285 | 576 | 124 |
| 3′ append | insertion (`E = S - 1`) with `S = L + 1` | 5,620 | 5,620 | 5,164 |
| 5′ insertion | insertion with `S = 1` | 614 | 614 | 2 |
| Internal insertion | other insertions | 1,447 | 785 | 227 |
| Deletion | `SEQ` empty, `E ≥ S` | 1,556 | 1,156 | 0 |
| Length-changing replacement | `E ≥ S`, `SEQ` non-empty, `len(SEQ) ≠ E - S + 1` | 9 | 9 | 3 |
| All | | 34,085 | 10,717 | |

Transcript counts are distinct (region, accession) pairs; a transcript can be in
several classes. 7,393 distinct accessions are edited. By `_bam_edit_status`:

| Status | Placement | Transcripts | Edits | Transcripts with a length change |
| --- | --- | ---: | ---: | ---: |
| `ok` | primary assembly (1-22, X, Y, MT) | 4,814 | 6,443 | 4,682 |
| `ok` | alternative haplotypes and patches | 5,887 | 27,626 | 2,852 |
| `failed` | primary assembly | 10 | 10 | 10 |
| unset | primary assembly | 6 | 6 | 6 |

Outside `ok` there are 7 deletions (`failed`) and all 9 length-changing
replacements (3 `failed`, 6 unset). No edit lies beyond position *L* + 1.
Edits per transcript reach 169 on the primary assembly and 124 elsewhere.
