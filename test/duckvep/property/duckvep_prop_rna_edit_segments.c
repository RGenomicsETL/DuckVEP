#include "duckvep_property.h"
#include "duckvep_model_internal.h"

/* ===================================================================== *
 * RNA-edit segment mapping (Ensembl TranscriptMapper exon split).
 *
 * Oracle: an explicit edited cDNA built base by base in transcript order. Each
 * raw exon base carries its genomic position; a deletion edit drops raw bases
 * and an insertion edit emits bases with no genomic position before its raw
 * base. Edited position k is element k of that list. The implementation keeps
 * the exon arrays on the raw axis and maps through the edit relation, so the
 * oracle never reads cdna_edit_* arithmetic it could restate.
 * ===================================================================== */

#define KPROP_SEG_MAX_EDITS 6u
#define KPROP_SEG_MAX_CDNA  128u

struct kprop_seg_scene {
    struct kprop_proj_scene base;
    uint32_t edit_offset[2];
    uint32_t edit_start[KPROP_SEG_MAX_EDITS];
    int32_t  edit_delta[KPROP_SEG_MAX_EDITS];
    int32_t  edit_misalignment[KPROP_SEG_MAX_EDITS];
    uint32_t edit_count;
    /* Oracle: edited cDNA element -> genomic base (0 = inserted). */
    uint32_t edited_genomic[KPROP_SEG_MAX_CDNA];
    uint32_t edited_length;
    /* Oracle: raw cDNA base -> genomic base. */
    uint32_t raw_genomic[KPROP_SEG_MAX_CDNA];
    uint32_t raw_length;
};

static void kprop_seg_publish(struct kprop_seg_scene *s) {
    kprop_proj_scene_finish(&s->base);
    s->base.tx.cdna_edit_offset = s->edit_offset;
    s->base.tx.cdna_edit_start1 = s->edit_start;
    s->base.tx.cdna_edit_delta = s->edit_delta;
    s->base.tx.cdna_edit_misalignment = s->edit_misalignment;
    s->base.tx.cdna_edit_count = s->edit_count;
}

static void kprop_seg_oracle(struct kprop_seg_scene *s) {
    uint32_t raw;
    uint32_t e = 0u;

    s->edited_length = 0u;
    for (raw = 1u; raw <= s->raw_length + 1u; raw++) {
        uint32_t skip = 0u;
        while (e < s->edit_count && s->edit_start[e] == raw) {
            if (s->edit_delta[e] > 0) {
                int32_t k;
                /* Bases appended after the last exon base are not mapped. */
                if (raw <= s->raw_length) {
                    for (k = 0; k < s->edit_delta[e]; k++)
                        s->edited_genomic[s->edited_length++] = 0u;
                }
            } else {
                skip = (uint32_t)(-s->edit_delta[e]);
            }
            e++;
        }
        if (raw > s->raw_length) break;
        if (skip != 0u) {
            raw += skip - 1u;
            continue;
        }
        s->edited_genomic[s->edited_length++] = s->raw_genomic[raw - 1u];
    }
}

static enum theft_alloc_res kprop_seg_alloc(struct theft *t, void *env, void **instance) {
    struct kprop_seg_scene *s = (struct kprop_seg_scene *)calloc(1u, sizeof *s);
    struct kprop_proj_scene *p;
    uint32_t nex;
    uint32_t asc_s[KPROP_MAX_PROJ_EXONS] = {0u};
    uint32_t asc_e[KPROP_MAX_PROJ_EXONS] = {0u};
    uint32_t cursor;
    uint32_t cdna = 1u;
    uint32_t i;
    uint32_t next_free = 1u;
    uint32_t wanted;
    (void)env;

    if (s == NULL) return THEFT_ALLOC_ERROR;
    p = &s->base;
    nex = (uint32_t)kprop_bounded(t, KPROP_MAX_PROJ_EXONS) + 1u;
    cursor = (uint32_t)kprop_bounded(t, 10000u) + 100u;
    for (i = 0u; i < nex; i++) {
        uint32_t len = (uint32_t)kprop_bounded(t, 12u) + 3u;
        uint32_t gap = (uint32_t)kprop_bounded(t, 12u) + 1u;
        asc_s[i] = cursor;
        asc_e[i] = cursor + len - 1u;
        cursor = asc_e[i] + gap + 1u;
    }
    p->tstart = asc_s[0];
    p->tend = asc_e[nex - 1u];
    p->strand = kprop_bounded(t, 2u) == 0u ? (int8_t)1 : (int8_t)-1;
    p->excnt = (uint16_t)nex;
    for (i = 0u; i < nex; i++) {
        uint32_t src = p->strand >= 0 ? i : nex - 1u - i;
        uint32_t len = asc_e[src] - asc_s[src] + 1u;
        uint32_t j;
        p->es[i] = asc_s[src];
        p->ee[i] = asc_e[src];
        p->cs[i] = cdna;
        p->ce[i] = cdna + len - 1u;
        p->phase[i] = (int8_t)-1;
        p->end_phase[i] = (int8_t)-1;
        for (j = 0u; j < len; j++)
            s->raw_genomic[cdna - 1u + j] = p->strand >= 0 ? p->es[i] + j : p->ee[i] - j;
        cdna += len;
    }
    s->raw_length = cdna - 1u;

    /* Non-overlapping edits in ascending raw start: deletions inside one
     * exon, insertions before a raw base, and an optional appended tail. */
    wanted = (uint32_t)kprop_bounded(t, KPROP_SEG_MAX_EDITS - 1u) + 1u;
    while (s->edit_count < wanted - 1u && next_free <= s->raw_length) {
        uint32_t start = next_free + (uint32_t)kprop_bounded(t, 6u);
        uint32_t exon;
        if (start > s->raw_length) break;
        for (exon = 0u; exon < nex && p->ce[exon] < start; exon++) {}
        if (kprop_bounded(t, 2u) == 0u) {
            uint32_t room = p->ce[exon] - start + 1u;
            uint32_t removed = (uint32_t)kprop_bounded(t, room < 9u ? room : 9u) + 1u;
            s->edit_start[s->edit_count] = start;
            s->edit_delta[s->edit_count] = -(int32_t)removed;
            s->edit_misalignment[s->edit_count] = -(int32_t)removed;
            next_free = start + removed;
        } else {
            uint32_t added = (uint32_t)kprop_bounded(t, 4u) + 1u;
            s->edit_start[s->edit_count] = start;
            s->edit_delta[s->edit_count] = (int32_t)added;
            s->edit_misalignment[s->edit_count] = (int32_t)added;
            next_free = start + 1u;
        }
        s->edit_count++;
    }
    if (kprop_bounded(t, 2u) == 0u) {
        uint32_t added = (uint32_t)kprop_bounded(t, 20u) + 1u;
        s->edit_start[s->edit_count] = s->raw_length + 1u;
        s->edit_delta[s->edit_count] = (int32_t)added;
        s->edit_misalignment[s->edit_count] = (int32_t)added;
        s->edit_count++;
    }
    s->edit_offset[0] = 0u;
    s->edit_offset[1] = s->edit_count;
    kprop_seg_oracle(s);
    kprop_seg_publish(s);
    *instance = s;
    return THEFT_ALLOC_OK;
}

static void kprop_seg_free(void *instance, void *env) { (void)env; free(instance); }
static struct theft_type_info kprop_seg_info = {
    .alloc = kprop_seg_alloc,
    .free  = kprop_seg_free,
};

static int kprop_seg_edited_of_genomic(const struct kprop_seg_scene *s, uint32_t genomic,
                                       uint32_t *edited) {
    uint32_t k;
    for (k = 0u; k < s->edited_length; k++) {
        if (s->edited_genomic[k] == genomic) {
            *edited = k + 1u;
            return 1;
        }
    }
    return 0;
}

static enum theft_trial_res prop_rna_edit_segments_match_edited_walk(struct theft *t, void *arg1) {
    struct kprop_seg_scene *s = (struct kprop_seg_scene *)arg1;
    const duckvep_transcript_model_t *tx = &s->base.tx;
    const duckvep_exon_model_t *ex = &s->base.ex;
    uint32_t k;
    uint32_t raw;
    (void)t;

    /* Edits that remove every exon base leave no cDNA to map. */
    if (s->edited_length == 0u) {
        return duckvep_model_validate_transcript_layout(tx, ex, 0u, NULL) != DUCKVEP_OK
            ? THEFT_TRIAL_PASS : THEFT_TRIAL_FAIL;
    }
    if (duckvep_model_validate_transcript_layout(tx, ex, 0u, NULL) != DUCKVEP_OK)
        return THEFT_TRIAL_FAIL;
    if (s->edit_count != 0u &&
        duckvep_project_transcript_cdna_length(tx, ex, 0u) != s->edited_length)
        return THEFT_TRIAL_FAIL;
    if (duckvep_project_unedited_cdna_length(tx, ex, 0u) != s->raw_length)
        return THEFT_TRIAL_FAIL;

    /* cDNA -> genome: inserted bases map to nothing, every other base round
     * trips through genome -> cDNA. */
    for (k = 1u; k <= s->edited_length + 2u; k++) {
        uint32_t genomic = 0u;
        uint32_t back = 0u;
        int mapped = duckvep_project_cdna_to_genomic(tx, ex, 0u, k, &genomic, NULL);
        uint32_t want = k <= s->edited_length ? s->edited_genomic[k - 1u] : 0u;

        if (mapped != (want != 0u) || genomic != want) return THEFT_TRIAL_FAIL;
        if (mapped &&
            (!duckvep_project_genomic_to_cdna(tx, ex, 0u, genomic, &back, NULL) || back != k))
            return THEFT_TRIAL_FAIL;
    }
    /* Genome -> cDNA over every transcript base: deleted exonic bases are the
     * only exonic bases that map to nothing, and they are exactly the gaps. */
    for (raw = s->base.tstart; raw <= s->base.tend; raw++) {
        uint32_t want = 0u;
        uint32_t got = 0u;
        uint32_t genomic = 0u;
        int exonic = 0;
        int want_mapped = kprop_seg_edited_of_genomic(s, raw, &want);
        int mapped = duckvep_project_genomic_to_cdna(tx, ex, 0u, raw, &got, NULL);
        uint32_t e;

        for (e = 0u; e < s->base.excnt; e++)
            exonic |= s->base.es[e] <= raw && raw <= s->base.ee[e];
        if (mapped != want_mapped || (mapped && got != want)) return THEFT_TRIAL_FAIL;
        if (duckvep_project_genomic_in_cdna_gap(tx, ex, 0u, raw) !=
            (exonic && !want_mapped && s->edit_count != 0u))
            return THEFT_TRIAL_FAIL;
        if (mapped &&
            (!duckvep_project_cdna_to_genomic(tx, ex, 0u, got, &genomic, NULL) || genomic != raw))
            return THEFT_TRIAL_FAIL;
    }
    /* Raw <-> edited axis maps agree with the oracle on every raw base. */
    for (raw = 1u; raw <= s->raw_length; raw++) {
        uint32_t edited = 0u;
        uint32_t back = 0u;
        uint32_t want = 0u;
        int want_mapped = kprop_seg_edited_of_genomic(s, s->raw_genomic[raw - 1u], &want);
        int mapped = duckvep_project_raw_to_edited_cdna(tx, 0u, raw, &edited);

        if (mapped != want_mapped || (mapped && edited != want)) return THEFT_TRIAL_FAIL;
        if (mapped &&
            (!duckvep_project_edited_to_raw_cdna(tx, 0u, edited, &back) || back != raw))
            return THEFT_TRIAL_FAIL;
    }
    /* Without the relation the same exons map one to one on the raw axis. */
    {
        duckvep_transcript_model_t raw_view = duckvep_project_unedited_view(tx);
        for (raw = 1u; raw <= s->raw_length; raw++) {
            uint32_t genomic = 0u;
            if (!duckvep_project_cdna_to_genomic(&raw_view, ex, 0u, raw, &genomic, NULL) ||
                genomic != s->raw_genomic[raw - 1u])
                return THEFT_TRIAL_FAIL;
        }
    }
    return THEFT_TRIAL_PASS;
}

TEST rna_edit_segments_match_edited_walk_for_any_small_transcript(void) {
    struct theft_run_config cfg;
    memset(&cfg, 0, sizeof cfg);
    cfg.name = "RNA-edit segment map == explicit edited cDNA walk; gaps map to nothing";
    cfg.prop1 = prop_rna_edit_segments_match_edited_walk;
    cfg.type_info[0] = &kprop_seg_info;
    cfg.trials = kprop_env_u64("DUCKVEP_PROP_TRIALS", KPROP_DEFAULT_TRIALS);
    cfg.seed = (theft_seed)kprop_env_u64("DUCKVEP_PROP_SEED", KPROP_DEFAULT_SEED);
    ASSERT_EQ(THEFT_RUN_PASS, theft_run(&cfg));
    PASS();
}

/* A forward transcript of two 10-base exons with a 3-base deletion at raw
 * cDNA 4-6 and a 2-base insertion before raw base 15. */
TEST rna_edit_segments_known_scene(void) {
    struct kprop_seg_scene s;
    uint32_t cdna = 0u;
    uint32_t genomic = 0u;
    uint32_t i;

    memset(&s, 0, sizeof s);
    s.base.strand = 1;
    s.base.excnt = 2u;
    s.base.es[0] = 101u; s.base.ee[0] = 110u; s.base.cs[0] = 1u; s.base.ce[0] = 10u;
    s.base.es[1] = 201u; s.base.ee[1] = 210u; s.base.cs[1] = 11u; s.base.ce[1] = 20u;
    s.base.phase[0] = s.base.phase[1] = (int8_t)-1;
    s.base.end_phase[0] = s.base.end_phase[1] = (int8_t)-1;
    s.base.tstart = 101u; s.base.tend = 210u;
    for (i = 0u; i < 10u; i++) {
        s.raw_genomic[i] = 101u + i;
        s.raw_genomic[10u + i] = 201u + i;
    }
    s.raw_length = 20u;
    s.edit_start[0] = 4u; s.edit_delta[0] = -3; s.edit_misalignment[0] = -3;
    s.edit_start[1] = 15u; s.edit_delta[1] = 2; s.edit_misalignment[1] = 2;
    s.edit_count = 2u;
    s.edit_offset[1] = 2u;
    kprop_seg_oracle(&s);
    kprop_seg_publish(&s);

    ASSERT_EQ(DUCKVEP_OK, duckvep_model_validate_transcript_layout(&s.base.tx, &s.base.ex, 0u, NULL));
    ASSERT_EQ(19u, duckvep_project_transcript_cdna_length(&s.base.tx, &s.base.ex, 0u));
    ASSERT_EQ(20u, duckvep_project_unedited_cdna_length(&s.base.tx, &s.base.ex, 0u));
    /* Deleted genomic bases 104-106 map to no cDNA and are gaps. */
    for (i = 104u; i <= 106u; i++) {
        ASSERT_EQ(0, duckvep_project_genomic_to_cdna(&s.base.tx, &s.base.ex, 0u, i, &cdna, NULL));
        ASSERT_EQ(1, duckvep_project_genomic_in_cdna_gap(&s.base.tx, &s.base.ex, 0u, i));
    }
    ASSERT_EQ(1, duckvep_project_genomic_to_cdna(&s.base.tx, &s.base.ex, 0u, 107u, &cdna, NULL));
    ASSERT_EQ(4u, cdna);
    /* Raw base 15 (genomic 205) follows the two inserted bases 12-13. */
    ASSERT_EQ(1, duckvep_project_genomic_to_cdna(&s.base.tx, &s.base.ex, 0u, 205u, &cdna, NULL));
    ASSERT_EQ(14u, cdna);
    ASSERT_EQ(0, duckvep_project_cdna_to_genomic(&s.base.tx, &s.base.ex, 0u, 12u, &genomic, NULL));
    ASSERT_EQ(0, duckvep_project_cdna_to_genomic(&s.base.tx, &s.base.ex, 0u, 13u, &genomic, NULL));
    ASSERT_EQ(1, duckvep_project_cdna_to_genomic(&s.base.tx, &s.base.ex, 0u, 11u, &genomic, NULL));
    ASSERT_EQ(204u, genomic);
    /* Intron bases are not gaps. */
    ASSERT_EQ(0, duckvep_project_genomic_in_cdna_gap(&s.base.tx, &s.base.ex, 0u, 150u));
    PASS();
}

TEST rna_edit_relation_rejects_invalid_layouts(void) {
    struct kprop_seg_scene s;

    memset(&s, 0, sizeof s);
    s.base.strand = 1;
    s.base.excnt = 1u;
    s.base.es[0] = 101u; s.base.ee[0] = 110u; s.base.cs[0] = 1u; s.base.ce[0] = 10u;
    s.base.phase[0] = (int8_t)-1; s.base.end_phase[0] = (int8_t)-1;
    s.base.tstart = 101u; s.base.tend = 110u;
    s.edit_offset[1] = 2u;
    s.edit_count = 2u;

    /* Overlapping deletions. */
    s.edit_start[0] = 3u; s.edit_delta[0] = -3;
    s.edit_start[1] = 5u; s.edit_delta[1] = -1;
    kprop_seg_publish(&s);
    ASSERT(duckvep_model_validate_transcript_layout(&s.base.tx, &s.base.ex, 0u, NULL) != DUCKVEP_OK);
    /* A zero-length change. */
    s.edit_start[1] = 7u; s.edit_delta[1] = 0;
    kprop_seg_publish(&s);
    ASSERT(duckvep_model_validate_transcript_layout(&s.base.tx, &s.base.ex, 0u, NULL) != DUCKVEP_OK);
    /* A deletion running past the last exon base. */
    s.edit_start[1] = 9u; s.edit_delta[1] = -3;
    kprop_seg_publish(&s);
    ASSERT(duckvep_model_validate_transcript_layout(&s.base.tx, &s.base.ex, 0u, NULL) != DUCKVEP_OK);
    /* An insertion beyond the appended-tail position. */
    s.edit_start[1] = 12u; s.edit_delta[1] = 2;
    kprop_seg_publish(&s);
    ASSERT(duckvep_model_validate_transcript_layout(&s.base.tx, &s.base.ex, 0u, NULL) != DUCKVEP_OK);
    /* An offset slice beyond the relation. */
    s.edit_start[1] = 11u; s.edit_delta[1] = 2;
    s.edit_offset[1] = 3u;
    kprop_seg_publish(&s);
    ASSERT(duckvep_model_validate_transcript_layout(&s.base.tx, &s.base.ex, 0u, NULL) != DUCKVEP_OK);
    /* The same edits with a valid slice pass. */
    s.edit_offset[1] = 2u;
    kprop_seg_publish(&s);
    ASSERT_EQ(DUCKVEP_OK, duckvep_model_validate_transcript_layout(&s.base.tx, &s.base.ex, 0u, NULL));
    PASS();
}
