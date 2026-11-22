/*
 * duckvep_transcript_edit.h — shared transcript edit projection (INTERNAL).
 *
 * Independent HGVS rendering and later phased haplotype execution must
 * consume the same prepared-event and CDS-edit authorities as consequence
 * classification.  The existing duckvep_haplotype_edit_t is intentionally
 * CDS-only; this wider HGVS-facing IR retains transcript coordinates for
 * exonic, intronic, UTR, and non-coding events while borrowing that same
 * optional CDS edit set.  Consequence-only annotation still consumes the
 * prepared event and CDS edit helpers directly.  A synchronous derivative
 * observer constructs this carrier once and shares it through pair facts.
 *
 * No strings are rendered here.  Alleles remain borrowed in genomic-forward
 * orientation and carry transcript_strand explicitly.  A renderer or mutation
 * consumer reverse-complements while reading when transcript_strand is -1.
 */
#ifndef DUCKVEP_TRANSCRIPT_EDIT_H
#define DUCKVEP_TRANSCRIPT_EDIT_H

#include "duckvep_delta.h"

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum duckvep_transcript_edit_status {
    DUCKVEP_TRANSCRIPT_EDIT_OK = 0,
    DUCKVEP_TRANSCRIPT_EDIT_INVALID_ARG,
    DUCKVEP_TRANSCRIPT_EDIT_UNSUPPORTED_KIND,
    DUCKVEP_TRANSCRIPT_EDIT_INVALID_EVENT,
    DUCKVEP_TRANSCRIPT_EDIT_OUTSIDE_TRANSCRIPT,
    DUCKVEP_TRANSCRIPT_EDIT_INVALID_PROJECTION,
    DUCKVEP_TRANSCRIPT_EDIT_OUT_OF_RANGE
} duckvep_transcript_edit_status_t;

/* One genomic base expressed relative to the spliced transcript.  Exonic
 * positions have intron_offset == 0 and cdna_anchor1 is the base itself.
 * Intronic positions retain the closest exon base as cdna_anchor1 and a
 * signed HGVS offset: +N follows that exon base in transcript direction and
 * -N precedes it.  VEP resolves an exactly equidistant intronic base toward
 * the lower-genomic exon on '+' and the higher-genomic exon on '-'; the
 * projector reproduces that strand-dependent tie rule.  An exonic base that
 * an RNA edit removed has exonic == 0 and intron_offset == 0, with its
 * unedited (raw) exon cDNA position as cdna_anchor1.
 */
typedef struct duckvep_transcript_coordinate {
    uint32_t genomic_pos1;
    uint32_t cdna_anchor1;
    uint32_t exon_idx;       /* absolute model exon index anchoring the coordinate */
    int32_t  intron_offset;  /* zero exonic; otherwise signed transcript offset   */
    uint8_t  exonic;
} duckvep_transcript_coordinate_t;

/* One independent allele projected to one transcript.  `event` retains the
 * unchanged semantic genomic edit. `first`/`last` are the VEP-compatible
 * transcript slice after an endpoint-crossing feature is clipped to the
 * transcript span, in transcript 5'-to-3' order even on the reverse strand.
 * A pure insertion uses the two genomic flanks around its interbase coordinate.
 * `cds_edits` is empty when the event is outside CDS or cannot be represented
 * as a contiguous CDS edit; `cds_status` preserves that reason rather than
 * making transcript projection fail.
 */
typedef struct duckvep_transcript_edit {
    uint32_t variant_idx;
    uint32_t tx_idx;
    duckvep_event_t event;
    /* Transcript-slice coordinates for the minimized edit after VEP's
     * endpoint clipping. The unchanged semantic coordinates remain in event. */
    duckvep_transcript_coordinate_t first;
    duckvep_transcript_coordinate_t last;
    /* Transcript-slice coordinates for VEP's VariationFeature span after the
     * same endpoint clipping. Equal-length uploaded substitutions retain the
     * complete feature span; length-changing alleles use the minimized span.
     * Pure insertions retain their two flanking transcript bases. */
    duckvep_transcript_coordinate_t feature_first;
    duckvep_transcript_coordinate_t feature_last;
    const uint8_t *raw_ref;
    const uint8_t *raw_alt;
    uint16_t raw_ref_length;
    uint16_t raw_alt_length;
    const uint8_t *feature_ref;
    const uint8_t *feature_alt;
    uint16_t feature_ref_length;
    uint16_t feature_alt_length;
    const uint8_t *ref;
    const uint8_t *alt;
    uint16_t ref_length;
    uint16_t alt_length;
    int8_t transcript_strand;
    /* Edited-transcript bases of the genomic event span, transcript
     * oriented, when VEP reads the reference allele from the edited
     * transcript (--use_transcript_ref); NULL uses `ref`. */
    const uint8_t *transcript_ref;
    uint16_t transcript_ref_length;
    duckvep_edit_set_t cds_edits;
    uint8_t cds_status; /* duckvep_cds_edit_status_t; meaningful when cds_built */
    uint8_t cds_built;  /* zero until the optional CDS extension is attached */
} duckvep_transcript_edit_t;

/* Callback-scoped display facts for one independent transcript allele.  This
 * is the C authority behind VEP's cDNA/CDS/protein ranges, exon/intron ranks,
 * distance, amino-acid spans and case-marked codons.  Variable text remains
 * borrowed from the uploaded allele or coding context; callers copy it while
 * the annotation observer is active.  Zero coordinate/rank values are absent.
 * transcript_distance is valid only when has_transcript_distance is set. */
typedef struct duckvep_transcript_projection_facts {
    const uint8_t *output_allele;
    size_t output_allele_length;
    const duckvep_coding_context_t *coding_context;
    duckvep_coding_peptide_window_t coding_window;
    uint32_t cdna_start, cdna_end;
    uint32_t cds_start, cds_end;
    uint32_t protein_start, protein_end;
    uint32_t exon_first, exon_last, exon_total;
    uint32_t intron_first, intron_last, intron_total;
    uint64_t transcript_distance;
    uint16_t feature_ref_length, feature_alt_length;
    uint8_t changed_codon_offset;
    uint8_t interbase;
    uint8_t cds_start_nf, cds_end_nf;
    uint8_t has_transcript_distance;
    uint8_t has_coding_window;
    uint8_t has_amino_acids;
} duckvep_transcript_projection_facts_t;

/* Derive display facts from the same prepared event and optional coding
 * context already consumed by consequence annotation.  The function performs
 * no allocation and does not rebuild or translate a CDS. */
DUCKVEP_INTERNAL_API int duckvep_transcript_projection_facts_fill(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    const duckvep_variant_batch_t    *variants,
    uint32_t                          variant_idx,
    size_t                            tx_idx,
    const duckvep_event_t            *event,
    uint32_t                          region_mask,
    const duckvep_coding_context_t   *coding_context,
    duckvep_transcript_projection_facts_t *out);

/* Read one byte from the borrowed projection facts.  Codon bytes reproduce
 * VEP's case convention: changed feature bases are uppercase and surrounding
 * codon context is lowercase.  Zero means invalid/out of range. */
DUCKVEP_INTERNAL_API uint8_t duckvep_transcript_projection_output_allele_base(
    const duckvep_transcript_projection_facts_t *facts, size_t index);
DUCKVEP_INTERNAL_API uint8_t duckvep_transcript_projection_amino_acid_base(
    const duckvep_transcript_projection_facts_t *facts, int alternate,
    size_t index);
DUCKVEP_INTERNAL_API uint8_t duckvep_transcript_projection_codon_base(
    const duckvep_transcript_projection_facts_t *facts, int alternate,
    size_t index);

/* Project the uploaded event into transcript coordinates without constructing
 * a CDS edit. HGVSc and HGVSn consume this stage directly; protein and phased
 * mutation consumers attach the CDS extension below only when needed. */
DUCKVEP_INTERNAL_API duckvep_transcript_edit_status_t
duckvep_transcript_edit_project_prepared(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    const duckvep_variant_batch_t    *variants,
    uint32_t                          variant_idx,
    size_t                            tx_idx,
    const duckvep_event_t            *event,
    duckvep_transcript_edit_t        *out);

/* Sorted-annotation form. `exon_hint` is an absolute model exon index already
 * proved by the consequence classifier to contain the edit. The projector
 * uses it only when both semantic and uploaded feature coordinates fit that
 * exon; all other shapes retain the exhaustive transcript-coordinate path. */
DUCKVEP_INTERNAL_API duckvep_transcript_edit_status_t
duckvep_transcript_edit_project_prepared_hint(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    const duckvep_variant_batch_t    *variants,
    uint32_t                          variant_idx,
    size_t                            tx_idx,
    const duckvep_event_t            *event,
    uint32_t                          exon_hint,
    duckvep_transcript_edit_t        *out);

/* Attach the CDS edit-set extension to an already projected transcript edit.
 * The caller-owned scratch remains borrowed through edit->cds_edits until it
 * is reused. The returned status is also stored in edit->cds_status. */
DUCKVEP_INTERNAL_API duckvep_cds_edit_status_t
duckvep_transcript_edit_cds_fill_prepared(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    const duckvep_sequence_pool_t    *seq,
    const duckvep_variant_batch_t    *variants,
    duckvep_haplotype_edit_t         *cds_scratch,
    size_t                            cds_scratch_cap,
    duckvep_transcript_edit_t        *edit);

/* Project an arbitrary genomic base inside a transcript span to the coordinate
 * representation above.  This includes introns; use
 * duckvep_project_genomic_to_cdna() when only exonic bases are admissible.
 */
DUCKVEP_INTERNAL_API duckvep_transcript_edit_status_t
duckvep_project_transcript_coordinate(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          genomic_pos1,
    duckvep_transcript_coordinate_t  *out);

/* Transcript coordinate printed by TranscriptVariationAllele::hgvs_transcript
 * through _get_cDNA_position. On a transcript with length-changing RNA edits
 * under DUCKVEP_COMPAT_HGVS_RNA_EDIT_UNEDITED_EXONS, Ensembl walks the
 * unedited exons (Exon::cdna_start ignores edits) from the genomic base moved
 * `misalignment` bases downstream in transcript direction
 * (duckvep_project_hgvs_misalignment); the result is on the raw exon axis.
 * Without that policy the coordinate is on the edited axis and a base that an
 * edit removed has none. Any other transcript returns
 * duckvep_project_transcript_coordinate(). */
DUCKVEP_INTERNAL_API duckvep_transcript_edit_status_t
duckvep_project_hgvs_transcript_coordinate(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          genomic_pos1,
    int32_t                           misalignment,
    duckvep_transcript_coordinate_t  *out);

/* Build the shared transcript edit for one small allele.  `cds_scratch` is
 * caller-owned and is borrowed through out->cds_edits until reused.  Passing a
 * zero-capacity scratch is valid: transcript coordinates are still returned
 * and cds_status reports whether a CDS edit required capacity.
 */
DUCKVEP_INTERNAL_API duckvep_transcript_edit_status_t
duckvep_transcript_edit_build(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    const duckvep_sequence_pool_t    *seq,
    const duckvep_variant_batch_t    *variants,
    uint32_t                          variant_idx,
    size_t                            tx_idx,
    duckvep_haplotype_edit_t         *cds_scratch,
    size_t                            cds_scratch_cap,
    duckvep_transcript_edit_t        *out);

/* Prepared-event form of duckvep_transcript_edit_build(). This convenience
 * entry point performs both projection and CDS attachment. Consumers that can
 * decide lazily use project_prepared() followed by cds_fill_prepared(). */
DUCKVEP_INTERNAL_API duckvep_transcript_edit_status_t
duckvep_transcript_edit_build_prepared(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    const duckvep_sequence_pool_t    *seq,
    const duckvep_variant_batch_t    *variants,
    uint32_t                          variant_idx,
    size_t                            tx_idx,
    const duckvep_event_t            *event,
    duckvep_haplotype_edit_t         *cds_scratch,
    size_t                            cds_scratch_cap,
    duckvep_transcript_edit_t        *out);

#ifdef __cplusplus
}
#endif

#endif /* DUCKVEP_TRANSCRIPT_EDIT_H */
