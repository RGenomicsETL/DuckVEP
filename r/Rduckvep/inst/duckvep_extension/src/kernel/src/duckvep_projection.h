/*
 * duckvep_projection.h — genomic -> cDNA -> CDS -> peptide coordinate
 * projection (INTERNAL).
 *
 * Pure coordinate arithmetic over the borrowed transcript/exon SoA model: no
 * DuckDB, htslib, sequence access, or allocation. This is the bridge between
 * structural classification ("this candidate is in CDS") and codon-level
 * consequence classification ("which codon/protein residue is affected?").
 *
 * Implements the coordinate convention audited from Ensembl/VEP's
 * TranscriptMapper path (`BaseTranscriptVariation.pm`) and VEP's GFF/GTF loader
 * (`BaseGXF.pm`). This unit is still a structural arithmetic kernel, not proof
 * of full VEP differential conformance. Physical CDS coordinates include the
 * first coding exon's positive phase, matching translateable-sequence padding.
 * VEP's feature/peptide mapper instead uses the first transcript exon's phase;
 * these differ when a noncoding exon precedes a positive-phase CDS start.
 * Keep the physical view for genomic REF validation and semantic CDS edits.
 *
 * Exons are expected in TRANSCRIPT ORDER in the model slice, with cDNA starts
 * and ends precomputed by the adapter. For '-' transcripts this means genomic
 * high-to-low order, while exon start1/end1 remain normal genomic coordinates.
 */
#ifndef DUCKVEP_PROJECTION_H
#define DUCKVEP_PROJECTION_H

#include "duckvep_kernel.h"
#include "duckvep_event.h"

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct duckvep_coding_projection {
    uint32_t cdna_pos;        /* 1-based cDNA coordinate */
    uint32_t cds_pos;         /* 1-based CDS coordinate, phase-adjusted */
    uint32_t protein_pos;     /* 1-based peptide coordinate */
    uint32_t codon_start_cds; /* 1-based CDS coordinate of codon start */
    uint32_t exon_idx;        /* absolute exon index in duckvep_exon_model_t */
    uint8_t  codon_offset;    /* 0,1,2 within codon using phase-adjusted CDS */
    uint8_t  phase_offset;    /* positive phase selected by the producing projector */
} duckvep_coding_projection_t;

/* Edited-axis primitives over the transcript's cdna_edit_* relation (see
 * duckvep_transcript_model_t). Raw positions are the exon cdna_start1/cdna_end1
 * axis; edited positions are the cDNA every projector below reports. On a
 * transcript without edits both maps are the identity. A raw base removed by
 * an edit, or an edited base inserted by one, has no counterpart: the map
 * returns 0. */
int duckvep_transcript_has_cdna_edits(const duckvep_transcript_model_t *transcripts,
                                      size_t tx_idx);
int duckvep_project_raw_to_edited_cdna(const duckvep_transcript_model_t *transcripts,
                                       size_t tx_idx,
                                       uint32_t raw_pos,
                                       uint32_t *edited_pos_out);
int duckvep_project_edited_to_raw_cdna(const duckvep_transcript_model_t *transcripts,
                                       size_t tx_idx,
                                       uint32_t edited_pos,
                                       uint32_t *raw_pos_out);
/* TranscriptVariation::_get_ref_allele under --use_transcript_ref (VEP 116
 * compat flag HGVS_RNA_EDIT_TRANSCRIPT_REF): a non-insertion feature whose
 * genomic2cdna result has at most two pairs and starts and ends on cDNA reads
 * its reference allele from the edited spliced_seq, cdna_start..cdna_end,
 * transcript oriented. Within one exon the result has two pairs exactly when
 * the span crosses one RNA insertion edit, whose bases then belong to the
 * allele; an RNA deletion edit inside the span leaves a gap and the genomic
 * allele stands. Returns 1 and borrows the bases from `sequences` when the
 * edited allele applies, 0 otherwise. */
int duckvep_project_transcript_ref(const duckvep_transcript_model_t *transcripts,
                                   const duckvep_exon_model_t *exons,
                                   const duckvep_sequence_pool_t *sequences,
                                   size_t tx_idx,
                                   uint32_t feature_start1,
                                   uint32_t feature_end1,
                                   const uint8_t **ref_out,
                                   uint16_t *ref_length_out);
/* Transcript-local view of one uploaded small variant under the same
 * --use_transcript_ref rule (HGVS_RNA_EDIT_TRANSCRIPT_REF): the edited
 * transcript is the reference authority. VEP replaces the feature reference
 * allele with the edited spliced_seq and applies the uploaded ALT to it
 * (TranscriptVariation::_get_ref_allele, VariationFeatureOverlap::new), so
 * coding consequences never test the uploaded REF against an RNA-edited base.
 * Every REF byte whose genomic base maps one-to-one onto a cDNA base takes
 * that base, genome oriented; bases outside the exons, and bases an edit
 * removes, keep the uploaded byte. Bases inside the `event` feature span
 * read VEP's spliced_seq (the feature reference allele); anchor bases
 * outside it read the edited cDNA, the sequence the stored CDS is cut from,
 * so they match the codon context. When spliced_seq is the unedited cDNA the
 * feature bases can differ from the stored CDS, and
 * duckvep_project_transcript_cds supplies the matching reference CDS.
 * `batch` is a one-variant batch (variant index 0) over `bytes` (REF then
 * ALT) and the scalar fields. */
/* The anchor base of an uploaded variant under the same rule: a genomic base
 * outside the feature span that maps one-to-one onto a cDNA base of an
 * RNA-edited transcript reads the edited cDNA, genome oriented. Replaces
 * `*base` and returns 1 when the edited base differs from it. */
int duckvep_project_transcript_anchor_base(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    const duckvep_sequence_pool_t    *sequences,
    size_t                            tx_idx,
    uint32_t                          genomic_pos1,
    uint8_t                          *base);
typedef struct duckvep_transcript_allele_view {
    duckvep_variant_batch_t batch;
    uint16_t chrom_id;
    uint16_t mate_chrom_id;
    uint32_t pos1;
    uint32_t end1;
    uint32_t mate_pos1;
    uint32_t ref_offset;
    uint32_t alt_offset;
    uint16_t ref_length;
    uint16_t alt_length;
    uint8_t  variant_kind;
    uint8_t  sv_type;
    uint8_t  copy_change;
    /* Bit i set: REF byte i was read from VEP's spliced_seq (i < 512). */
    uint64_t spliced_mask[8];
} duckvep_transcript_allele_view_t;

/* Builds `view` over caller-owned `bytes` (`bytes_cap` at least REF plus ALT
 * length) when the rule applies, leaving `view->batch.count` 1; otherwise
 * the count is 0 (no RNA edit, structural or unspecified ALT). Returns 1
 * when at least one REF byte differs from the uploaded allele. */
int duckvep_project_transcript_alleles(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    const duckvep_sequence_pool_t    *sequences,
    size_t                            tx_idx,
    const duckvep_event_t            *event,
    const duckvep_variant_batch_t    *variants,
    size_t                            variant_idx,
    uint8_t                          *bytes,
    size_t                            bytes_cap,
    duckvep_transcript_allele_view_t *view);
/* VEP builds the reference codon of an RNA-edited transcript from
 * translateable_seq with the feature span replaced by the reference feature
 * allele (TranscriptVariationAllele::codon, VEP 116 lines 870-874), and the
 * alternate CDS from translateable_seq and the uploaded ALT
 * (_get_alternate_cds). With an unedited spliced_seq that reference codon is
 * not the stored CDS. This writes `pool_out`, a copy of `sequences` whose CDS
 * of transcript `tx_idx` is the stored CDS with every coding base of the
 * view's REF read from VEP's spliced_seq replaced (an insertion has none), into `cds` (`cds_cap` bytes). `cds_offset` and
 * `cds_length` are writable [transcript_count] arrays holding zero; entry
 * `tx_idx` is set and must be reset to zero after use. The derived
 * first-stop cache is dropped. Returns 1 when the CDS changed, 0 otherwise
 * (`pool_out` is then untouched). */
int duckvep_project_transcript_cds(
    const duckvep_transcript_model_t       *transcripts,
    const duckvep_exon_model_t             *exons,
    const duckvep_sequence_pool_t          *sequences,
    size_t                                  tx_idx,
    const duckvep_event_t                  *event,
    const duckvep_transcript_allele_view_t *view,
    uint8_t                                *cds,
    size_t                                  cds_cap,
    uint64_t                               *cds_offset,
    uint32_t                               *cds_length,
    duckvep_sequence_pool_t                *pool_out);
/* Edited spliced cDNA length, and the unedited length (sum of exon lengths,
 * Ensembl Transcript::length). Both are 0 for an invalid transcript. */
uint32_t duckvep_project_transcript_cdna_length(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx);
uint32_t duckvep_project_unedited_cdna_length(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx);
/* Copy of `transcripts` without the edit relation: projection through it
 * walks the raw exon axis (Ensembl Exon::cdna_start on a transcript whose
 * mapper ignores edits) while keeping the prepared edited CDS origin. */
duckvep_transcript_model_t duckvep_project_unedited_view(
    const duckvep_transcript_model_t *transcripts);

/* Ensembl within_cdna for one genomic base: it maps to cDNA at a position not
 * beyond the transcript length. Under DUCKVEP_COMPAT_RNA_EDIT_UNEDITED_WITHIN_CDNA
 * that length is the unedited one, as in VariationEffect::within_cdna. */
int duckvep_project_genomic_within_cdna(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          genomic_pos);
/* Mapper facts for the genomic span [start1, end1]: within_cdna as above for
 * any base of the span, and within_cds when any CDS base maps to cDNA. */
void duckvep_project_span_cdna_facts(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          start1,
    uint32_t                          end1,
    uint8_t                          *within_cdna_out,
    uint8_t                          *within_cds_out);

/* 1 when an exonic genomic base maps to no cDNA because an RNA edit removed
 * it (a TranscriptMapper Gap inside an exon). */
int duckvep_project_genomic_in_cdna_gap(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          genomic_pos);

/* TranscriptVariationAllele::get_misalignment_offset for one unshifted
 * feature: the summed misalignment terms of the transcript's length-changing
 * RNA edits whose raw start is not after the feature's edited
 * TranscriptVariation::cdna_start (0 when its first mapper item is a Gap).
 * Ensembl adds it only to NM_/XM_ transcripts (DUCKVEP_TX_HGVS_RNA_MISALIGNMENT);
 * every other transcript returns 0. */
int32_t duckvep_project_hgvs_misalignment(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event);

/* Map a genomic base to cDNA. Returns 1 if the position is exonic for tx_idx
 * and maps to cDNA, else 0. `exon_idx_out` is optional. */
int duckvep_project_genomic_to_cdna(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          genomic_pos,
    uint32_t                         *cdna_pos_out,
    uint32_t                         *exon_idx_out);

/* Inverse of genomic_to_cdna for exonic positions. Returns 1 if `cdna_pos` is
 * inside an exon for tx_idx, else 0. */
int duckvep_project_cdna_to_genomic(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          cdna_pos,
    uint32_t                         *genomic_pos_out,
    uint32_t                         *exon_idx_out);

/* Resolve the spliced-transcript cDNA coordinates of the first and last CDS
 * bases. Prepared models provide these values directly; borrowed-view callers
 * may omit the cache and use the same exon projection fallback. The optional
 * exon/phase outputs identify the translation-start exon and its positive
 * Ensembl phase padding. This is the shared coordinate authority for coding
 * projection, HGVS c. numbering, and complete-transcript sequence views. */
int duckvep_project_coding_cdna_bounds(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                         *coding_start_cdna_out,
    uint32_t                         *coding_end_cdna_out,
    uint32_t                         *coding_start_exon_idx_out,
    uint8_t                          *phase_offset_out);

/* Reproduce VariationEffect::_overlaps_start_codon for the unshifted complete
 * VariationFeature. The mapper preserves insertion geometry as start=end+1;
 * this is observably different from asking whether a normalized CDS edit
 * touches CDS position one. Mapper::map_insert drops an intronic Gap flank,
 * while an ordinary feature requires both endpoint coordinates. A
 * cds_start_NF transcript always returns false. */
int duckvep_project_feature_overlaps_start_codon_unshifted(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event);

/* Stop-codon counterpart of the start-codon helper above. A cds_end_NF
 * transcript has no complete annotated stop codon and always returns false. */
int duckvep_project_feature_overlaps_stop_codon_unshifted(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event);

/* Reproduce the cached `_pre_consequence_predicates->{coding}` admission for
 * a complete small-variant feature. This is broader than requiring both
 * feature endpoints in CDS: one mapped CDS segment is sufficient, including
 * one flank of an insertion at a UTR/CDS edge. */
int duckvep_project_feature_has_coding_precondition_unshifted(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event);

/* Reproduce BaseTranscriptVariation::translation_coords for the complete
 * VariationFeature after a signed genomic HGVS shift. Both the first and last
 * mapper items must be coding coordinates; internal introns are permitted.
 * Mapper::map_insert removes an intronic/transcript-external flank before the
 * CDS conversion, but retains an exonic UTR flank as a terminal Gap. */
int duckvep_project_complete_feature_translation_bounds(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event,
    uint32_t                          genomic_shift,
    uint32_t                         *cds_start_out,
    uint32_t                         *cds_end_out);

/* Full coding projection for a single genomic base. Returns 1 only when the
 * position is exonic AND inside the transcript's coding interval; otherwise 0.
 * This physical CDS view includes sequence padding; VEP consequence codons
 * additionally need the feature-coordinate conversion below. */
int duckvep_project_coding_base(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          genomic_pos,
    duckvep_coding_projection_t      *out);

/* Rephase a validated physical CDS position, including an insertion-before
 * position, using the first transcript exon phase. This is scalar coordinate
 * arithmetic, not genomic projection or REF validation. Both outputs are required
 * and are zero on failure. The physical phase is the stored CDS's leading padding. */
int duckvep_project_vep_cds_position(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          physical_position1,
    uint8_t                           physical_phase,
    uint32_t                         *position_out,
    uint8_t                          *phase_out);

/* Convert an already validated physical CDS projection to VEP's feature/codon
 * coordinates, using the first transcript exon phase. No genomic lookup or
 * sequence access. `physical` and `out` may alias; a failed conversion zeros
 * `out`. The converted position is not a genomic REF-validation coordinate. */
int duckvep_project_vep_coding_position(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_coding_projection_t *physical,
    duckvep_coding_projection_t      *out);

/* Return VEP's BaseTranscriptVariation::translation_start projection for a
 * non-insertion feature. The first mapper item is transcript-oriented: a
 * leading UTR/intron Gap leaves translation_start undefined even when a later
 * part of the uploaded span overlaps CDS. */
int duckvep_project_feature_translation_start(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event,
    duckvep_coding_projection_t      *out);

/* VEP partial_codon asks whether the first affected CDS coordinate belongs to
 * the incomplete codon at the end of the translateable CDS. */
int duckvep_cds_position_is_partial_codon(
    size_t   cds_length,
    uint32_t cds_position1);

/* Project one prepared small-variant event to its inclusive CDS-coordinate
 * bounds. Every changed reference base must map contiguously; splice-crossing
 * spans therefore fail instead of inventing a coding range. A pure insertion
 * returns the CDS boundary before which its payload is inserted. */
int duckvep_project_event_to_cds(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event,
    uint32_t                         *cds_start_out,
    uint32_t                         *cds_end_out);

/* Project VEP's VariationFeature endpoints to CDS coordinates. Unlike the
 * semantic edit projector above, this intentionally retains unchanged bases
 * in equal-length uploaded alleles and permits an intron between two mapped
 * endpoints. BaseTranscriptVariation::cds_coords makes the first or last
 * mapper Gap undefined; this helper therefore requires both endpoints to map.
 * A pure insertion reuses the one-flank insertion-boundary projector, including
 * exon edges, and returns VEP's reversed TranscriptVariation CDS range
 * (`cds_start > cds_end`). NMD.pm reads that lower `cds_end`; it is not the
 * expanded allele range rendered in VEP JSON. */
int duckvep_project_feature_to_cds(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event,
    uint32_t                         *cds_start_out,
    uint32_t                         *cds_end_out);

#ifdef __cplusplus
}
#endif

#endif /* DUCKVEP_PROJECTION_H */
