# Homo sapiens GRCh38 RefSeq source pins (Ensembl 116)

| Resource | Source | SHA-256 |
| --- | --- | --- |
| RefSeq VEP cache | `https://ftp.ensembl.org/pub/release-116/variation/indexed_vep_cache/homo_sapiens_refseq_vep_116_GRCh38.tar.gz` | `0427dd48d05d15be2486ceffff047be8153ea5e7b65391918d25efcb054f7f77` |
| VEP selection code | ensembl-vep 116.0 `modules/Bio/EnsEMBL/VEP/AnnotationSource/Database/Transcript.pm` | `f1e0bc5c17c464e734544a805fa0378442fcfebc43b845540c75fbdc3332328d` |
| | ensembl-vep 116.0 `modules/Bio/EnsEMBL/VEP/AnnotationType/Transcript.pm` | `803062b33299d63225966c22cf27460b5926ba3a68df18449f7e2404b8069504` |

The cache `info.txt` names its sources: `GCF_000001405.40-RS_2025_08` annotation,
`GCF_000001405.40_GRCh38.p14_knownrefseq_alns.bam` alignments, and assembly
GRCh38.p14. The model receipt records the SHA-256 of the manifest of region files
(relative path, tab, SHA-256, one line per `<digits>-<digits>.gz` region file, sorted by path) and the SHA-256 of the
FASTA.

## Build

The model is built from the unpacked cache and a GRCh38 FASTA with
`scripts/build_cache_model.R`. `DUCKVEP_EXT` is the path of the built
`duckvep.duckdb_extension`.

```sh
W=/tmp/duckvep-refseq
CACHE="$W/cache/homo_sapiens_refseq/116_GRCh38"
mkdir -p "$W/cache"
tar -xzf homo_sapiens_refseq_vep_116_GRCh38.tar.gz -C "$W/cache"
Rscript scripts/stage_species_reference.R GRCh38.fa "$W/reference.duckdb" "$W/reference_chunks.parquet"
Rscript scripts/build_cache_model.R "$CACHE" refseq "$W/reference_chunks.parquet" \
  GRCh38.fa "$W/refseq.duckdb" GRCh38 116 "$DUCKVEP_EXT"
```

The FASTA bounds the model regions: a single-chromosome FASTA gives a
single-chromosome model. Cache transcripts on contigs outside the FASTA are not
modelled. The second argument of `build_cache_model.R` is the `transcripts`
argument of `duckvep_vep_cache_transcripts`: `refseq` for this cache, `merged`
for a merged cache, `ensembl` for an Ensembl cache.

`scripts/vep_cache_core_input.sql` presents the cache as the core schema that the
`duckvep_ensembl_*_sql` builders read. For every modelled RNA-edited transcript the
builder compares the cached edited cDNA, CDS and coding bounds with the model
(`scripts/vep_cache_rna_check.sql`) and stops on a difference. A transcript whose
cached CDS starts in bases that a 5′ RNA insertion adds has its coding sequence
withheld (`sequence_withheld_reason = 'rna_edit'`) and is listed in the build
output.

## Transcript selection

`duckvep_vep_cache_transcripts(dir, transcripts := 'refseq')` keeps the
transcripts that VEP 116 keeps for `--refseq`:

| Rule | VEP source |
| --- | --- |
| A stable identifier is required | `AnnotationType/Transcript.pm` `filter_transcript`, line 220 |
| The stable identifier matches `^[A-Z]{2}_\d+` | `filter_transcript`, lines 236-247 |
| On `MT`, the stable identifier matches `^\d{4}$\|^(rna-)?[A-Z0-9]{3,}$` | `filter_transcript`, lines 236-247 |
| The display xref label matches `^[A-Z]{2}_\d+\|^\d{4}$` | `filter_transcript`, lines 236-247 |

The model builder (`duckvep_ensembl_transcripts_sql`) then drops transcripts of biotype
`artifact` and transcripts with the `readthrough_tra` attribute, as VEP does
(`AnnotationSource/Database/Transcript.pm`, lines 266-270).

The reader returns a transcript stored in several windows once, keyed by region,
database identifier and source cache.

The census below is computed from the cache. The cache holds 481,308
transcripts with a stable identifier (`transcripts := 'ensembl'`), of which
229,630 are named `compmerge.*` and 35,587 `CCDS*`. The `refseq` selection
returns 197,211 transcripts, each a distinct (region, accession) pair, and 185,940
distinct accessions.

## RNA edits

The cache transcripts carry the `_rna_edit` attributes Ensembl derived from the
NCBI transcript alignments, and `_bam_edit_status`. The model takes its RNA edits
from the cache. Edits are keyed by region and accession: 823 accessions carry
different edit sets on different regions (primary assembly, alternative
haplotypes, patches).

Census of the `refseq` selection. An edit `S E SEQ` replaces cDNA positions
`S..E` of the genome-derived cDNA with `SEQ`; *L* is the summed exon length of
the transcript. Classes are tested in the order of the table. A poly-A `SEQ` is
non-empty and made of `A` only.

| Class | Definition | Edits | Transcripts | Poly-A `SEQ` |
| --- | --- | ---: | ---: | ---: |
| 3′ append | insertion (`E = S - 1`) with `S = L + 1` | 5,620 | 5,620 | 5,164 |
| 5′ insertion | insertion with `S = 1` | 614 | 614 | 2 |
| Internal insertion | other insertions | 1,447 | 785 | 227 |
| Deletion | `SEQ` empty, `E ≥ S` | 1,556 | 1,156 | 0 |
| Single-base substitution | `E = S`, `len(SEQ) = 1` | 23,554 | 5,084 | 5,572 |
| Multi-base substitution | `E - S + 1 = len(SEQ) > 1` | 1,285 | 576 | 124 |
| Length-changing replacement | `E ≥ S`, `SEQ` non-empty, `len(SEQ) ≠ E - S + 1` | 9 | 9 | 3 |
| All | | 34,085 | 10,717 | |

Transcript counts are distinct (region, accession) pairs; a transcript can be in
several classes. 7,393 distinct accessions are edited. No edit lies beyond
position *L* + 1. By `_bam_edit_status`, with the primary assembly being
regions 1-22, X, Y and MT:

| Status | Placement | Transcripts | Edits | Transcripts with a length change | Most edits on one transcript |
| --- | --- | ---: | ---: | ---: | ---: |
| `ok` | primary assembly | 4,814 | 6,443 | 4,682 | 169 |
| `ok` | alternative haplotypes and patches | 5,887 | 27,626 | 2,852 | 124 |
| `failed` | primary assembly | 10 | 10 | 10 | 1 |
| unset | primary assembly | 6 | 6 | 6 | 1 |

A transcript has a length change when one of its edits has `len(SEQ) ≠ E - S + 1`.
The status `failed` has 7 deletions and 3 length-changing replacements; the
status unset has 6 length-changing replacements.

The census query reads `stable_id`, `seq_region_name`, `bam_edit_status`, the
summed `exons` length and the `_rna_edit` values of `attributes` from
`duckvep_vep_cache_transcripts`.
