/*
 * duckvep_compat.h — versioned executable-compatibility policy (INTERNAL).
 *
 * DuckVEP's release target is Ensembl VEP 116.  Most of the kernel implements
 * that declared semantics directly.  A smaller set of outputs instead depends
 * on implementation details of the VEP 116 Perl/BioPerl execution path.  Keep
 * those details behind named flags so they cannot silently become universal
 * biological rules or leak into a later VEP compatibility profile.
 */
#ifndef DUCKVEP_COMPAT_H
#define DUCKVEP_COMPAT_H

#include "duckvep_codon.h"

#include <stdint.h>

/* Internal coding-context fact. The reference TVA leaves a partial terminal
 * codon, although the stored transcript translation has a completed stop. */
#define DUCKVEP_CONTEXT_VEP_REF_TERMINAL_X UINT32_C(0x80000000)

typedef enum duckvep_compat_flag {
    /* hgvs_protein::_trim_incomplete_codon assigns instead of compares its
     * keep-length guard, retaining every alternate CDS with length >= 3. */
    DUCKVEP_COMPAT_HGVS_INCOMPLETE_CODON_ASSIGNMENT = UINT32_C(1) << 0,
    /* _get_fs_peptides/_stop_loss_extra_AA translate alternate CDS, and
     * _check_for_peptide_duplication translates reference CDS, without a
     * codon-table argument; BioPerl selects NCBI table 1. */
    DUCKVEP_COMPAT_HGVS_CDS_STANDARD_TABLE = UINT32_C(1) << 1,
    /* Perl substr with a negative start can produce VEP's position-zero
     * start-of-peptide insertion representation. */
    DUCKVEP_COMPAT_HGVS_NEGATIVE_SUBSTR = UINT32_C(1) << 3,
    /* VEP's protein formatter conflates BioPerl Xaa with Ter. */
    DUCKVEP_COMPAT_HGVS_XAA_AS_TER = UINT32_C(1) << 4,
    /* The delins/ins formatter tests reference /X$/ after three-letter
     * conversion and Xaa->Ter. No converted residue satisfies that guard,
     * so this path cannot append extTer; del/> stop loss is separate. */
    DUCKVEP_COMPAT_HGVS_THREE_LETTER_DELINS_NO_EXTENSION = UINT32_C(1) << 5,
    /* shift_feature_seqs rotates a shifted insertion `seq_length -
     * shift_length` places on a reverse-strand transcript. A shift longer
     * than the insertion makes that count negative, so hgvs_protein replays
     * the inserted bases unrotated at the shifted position. */
    DUCKVEP_COMPAT_HGVS_REVERSE_LONG_SHIFT_UNROTATED = UINT32_C(1) << 6,
    /* On a transcript with an _rna_edit attribute, hgvs_transcript places
     * and classifies the clipped, shifted edit and then overwrites both
     * notation alleles with the row's whole feature alleles. */
    DUCKVEP_COMPAT_HGVS_RNA_EDIT_FEATURE_ALLELES = UINT32_C(1) << 7,
    /* VariationEffect::within_cdna compares the edited mapper coordinate with
     * Transcript::length, the unedited exon sum. On a transcript whose RNA
     * edits lengthen it, its last genomic bases fail the bound. */
    DUCKVEP_COMPAT_RNA_EDIT_UNEDITED_WITHIN_CDNA = UINT32_C(1) << 8,
    /* hgvs_transcript numbers a transcript with RNA edits by walking the
     * unedited exons (Exon::cdna_start ignores edits) from the slice position
     * moved by get_misalignment_offset, which counts only edits at or before
     * the edited cdna_start and applies only to NM_/XM_ transcripts. */
    DUCKVEP_COMPAT_HGVS_RNA_EDIT_UNEDITED_EXONS = UINT32_C(1) << 9,
    /* A BAM-edited cache (info.txt `bam`) makes VEP enable
     * --use_transcript_ref: TranscriptVariation::_get_ref_allele reads the
     * reference allele from the edited spliced_seq, so a substitution prints
     * the edited base and a deletion 3-prime shifts the edited bases
     * against the genome. VariationFeatureOverlap::new applies the uploaded
     * ALT to that allele, so it is the coding reference too. */
    DUCKVEP_COMPAT_HGVS_RNA_EDIT_TRANSCRIPT_REF = UINT32_C(1) << 10,
    /* _get_hgvs_peptides 3-prime shifts an in-frame peptide deletion
     * (_check_peptides_post_var) before the start_lost override replaces its
     * alternate with '?', so the printed range is the shifted one. */
    DUCKVEP_COMPAT_HGVS_START_LOST_DELETION_SHIFT = UINT32_C(1) << 11,
    /* A cache entry of an RNA-edited transcript without a serialised
     * spliced_seq (DUCKVEP_TX_RNA_EDIT_UNEDITED_SPLICED_SEQ) makes
     * Transcript::spliced_seq return the unedited cDNA, which
     * _get_ref_allele still indexes by the edited cdna_start: the feature
     * reference allele is the raw base at the edited coordinate. The
     * reference codon is translateable_seq with that allele substituted
     * (TranscriptVariationAllele::codon), not the stored CDS. */
    DUCKVEP_COMPAT_RNA_EDIT_UNEDITED_SPLICED_SEQ = UINT32_C(1) << 12,
    /* Mapper::map_insert maps both insertion flanks around a cDNA gap;
     * BaseTranscriptVariation takes the outer start/end coordinates. An
     * insertion at a length-increasing RNA edit replaces that mapped gap. */
    DUCKVEP_COMPAT_RNA_EDIT_INSERTION_REPLACES_GAP = UINT32_C(1) << 13
} duckvep_compat_flag_t;

typedef struct duckvep_compat_policy {
    uint32_t flags;
} duckvep_compat_policy_t;

static inline int duckvep_compat_profile_valid(
    duckvep_compat_profile_t profile) {

    return profile == DUCKVEP_COMPAT_VEP_116 ||
           profile == DUCKVEP_COMPAT_STRICT;
}

/* This table is the sole executable authority for release-specific language
 * leaks.  Algorithms query the policy; they do not embed VEP-version tests or
 * substitute codon tables locally. */
static inline duckvep_compat_policy_t duckvep_compat_policy(
    duckvep_compat_profile_t profile) {

    duckvep_compat_policy_t policy;

    policy.flags = UINT32_C(0);
    if (profile == DUCKVEP_COMPAT_VEP_116) {
        policy.flags =
            (uint32_t)(DUCKVEP_COMPAT_HGVS_INCOMPLETE_CODON_ASSIGNMENT |
                       DUCKVEP_COMPAT_HGVS_CDS_STANDARD_TABLE |
                       DUCKVEP_COMPAT_HGVS_NEGATIVE_SUBSTR |
                       DUCKVEP_COMPAT_HGVS_XAA_AS_TER |
                       DUCKVEP_COMPAT_HGVS_THREE_LETTER_DELINS_NO_EXTENSION |
                       DUCKVEP_COMPAT_HGVS_REVERSE_LONG_SHIFT_UNROTATED |
                       DUCKVEP_COMPAT_HGVS_RNA_EDIT_FEATURE_ALLELES |
                       DUCKVEP_COMPAT_RNA_EDIT_UNEDITED_WITHIN_CDNA |
                       DUCKVEP_COMPAT_HGVS_RNA_EDIT_UNEDITED_EXONS |
                       DUCKVEP_COMPAT_HGVS_RNA_EDIT_TRANSCRIPT_REF |
                       DUCKVEP_COMPAT_HGVS_START_LOST_DELETION_SHIFT |
                       DUCKVEP_COMPAT_RNA_EDIT_UNEDITED_SPLICED_SEQ |
                       DUCKVEP_COMPAT_RNA_EDIT_INSERTION_REPLACES_GAP);
    }
    return policy;
}

static inline int duckvep_compat_enabled(
    duckvep_compat_profile_t profile,
    duckvep_compat_flag_t    flag) {

    return (duckvep_compat_policy(profile).flags & (uint32_t)flag) != 0u;
}

static inline duckvep_codon_table_t duckvep_compat_hgvs_codon_table(
    duckvep_compat_profile_t profile,
    duckvep_codon_table_t    transcript_table) {

    return duckvep_compat_enabled(
            profile, DUCKVEP_COMPAT_HGVS_CDS_STANDARD_TABLE)
        ? DUCKVEP_CODON_TABLE_STANDARD : transcript_table;
}

#endif /* DUCKVEP_COMPAT_H */
