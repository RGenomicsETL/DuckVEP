/*
 * duckvep_projection.c — transcript coordinate projection.
 * See duckvep_projection.h. No allocation; no sequence access.
 */
#include "duckvep_projection.h"
#include "duckvep_model_internal.h"
#include "duckvep_compat.h"
#include "duckvep_dna.h"

#include <string.h>

static duckvep_status_t layout_fail(duckvep_error_t *error, duckvep_status_t status,
                                    uint32_t where, const char *message) {
    if (error) {
        size_t n = strlen(message);
        if (n >= sizeof(error->message)) n = sizeof(error->message) - 1u;
        error->status = status;
        error->where_code = where;
        memcpy(error->message, message, n);
        error->message[n] = '\0';
    }
    return status;
}

DUCKVEP_INTERNAL_API duckvep_status_t duckvep_model_validate_transcript_layout(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t *exons, size_t t, duckvep_error_t *error) {
    if (!transcripts || !exons || t >= transcripts->transcript_count ||
        !transcripts->start1 || !transcripts->end1 || !transcripts->strand ||
        !transcripts->exon_offset || !transcripts->exon_count ||
        !transcripts->cds_start1 || !transcripts->cds_end1 ||
        (exons->exon_count && (!exons->start1 || !exons->end1)) ||
        ((exons->cdna_start1 == NULL) != (exons->cdna_end1 == NULL)) ||
        ((exons->phase == NULL) != (exons->end_phase == NULL)))
        return layout_fail(error, DUCKVEP_ERR_INVALID_ARG, DVW_MODEL_NULL_VIEW,
                    "transcript layout has incomplete columns");
    size_t eoff = transcripts->exon_offset[t];
    size_t ecnt = transcripts->exon_count[t];
    uint32_t cds_s = transcripts->cds_start1[t];
    uint32_t cds_e = transcripts->cds_end1[t];

    if (transcripts->start1[t] == 0u ||
        transcripts->start1[t] > transcripts->end1[t] ||
        (transcripts->strand[t] != 1 && transcripts->strand[t] != -1)) {
        return layout_fail(error, DUCKVEP_ERR_MODEL_INVALID, DVW_MODEL_TX_LAYOUT,
                    "transcript has an invalid span or strand");
    }
    if (eoff > exons->exon_count || ecnt > exons->exon_count - eoff) {
        return layout_fail(error, DUCKVEP_ERR_MODEL_INVALID, DVW_MODEL_EXON_RANGE,
                    "exon slice out of range for a transcript");
    }
    if (cds_s != 0u) {
        if (cds_s > cds_e || cds_s < transcripts->start1[t] ||
            cds_e > transcripts->end1[t]) {
            return layout_fail(error, DUCKVEP_ERR_MODEL_INVALID, DVW_MODEL_CDS_RANGE,
                        "cds interval outside the transcript span");
        }
    } else if (cds_e != 0u) {
        /* cds_start1 == 0 is the non-coding sentinel; a stray cds_end1 is malformed. */
        return layout_fail(error, DUCKVEP_ERR_MODEL_INVALID, DVW_MODEL_CDS_RANGE,
                    "cds_start1 == 0 (non-coding) but cds_end1 != 0");
    }
    int cds_start_exonic = 0, cds_end_exonic = 0;
    if (ecnt > 0u) {
        uint32_t genomic_min = UINT32_MAX;
        uint32_t genomic_max = 0u;
        size_t e;

        for (e = 0u; e < ecnt; e++) {
            size_t ei = eoff + e;
            uint32_t exon_len;

            if (exons->start1[ei] == 0u ||
                exons->start1[ei] > exons->end1[ei] ||
                exons->start1[ei] < transcripts->start1[t] ||
                exons->end1[ei] > transcripts->end1[t]) {
                return layout_fail(error, DUCKVEP_ERR_MODEL_INVALID,
                            DVW_MODEL_EXON_LAYOUT,
                            "exon lies outside its transcript span");
            }
            if (e > 0u) {
                size_t previous = ei - 1u;
                if ((transcripts->strand[t] > 0 &&
                     exons->start1[ei] <= exons->end1[previous]) ||
                    (transcripts->strand[t] < 0 &&
                     exons->end1[ei] >= exons->start1[previous])) {
                    return layout_fail(error, DUCKVEP_ERR_MODEL_INVALID,
                                DVW_MODEL_EXON_LAYOUT,
                                "exons overlap or are not in transcript order");
                }
            }
            if (exons->start1[ei] < genomic_min) genomic_min = exons->start1[ei];
            if (exons->end1[ei] > genomic_max) genomic_max = exons->end1[ei];
            cds_start_exonic |= exons->start1[ei] <= cds_s && cds_s <= exons->end1[ei];
            cds_end_exonic |= exons->start1[ei] <= cds_e && cds_e <= exons->end1[ei];
            exon_len = exons->end1[ei] - exons->start1[ei] + 1u;
            if (exons->cdna_start1 != NULL) {
                uint32_t cdna_len;
                if (exons->cdna_start1[ei] == 0u ||
                    exons->cdna_start1[ei] > exons->cdna_end1[ei]) {
                    return layout_fail(error, DUCKVEP_ERR_MODEL_INVALID,
                                DVW_MODEL_CDNA_LAYOUT,
                                "exon has an invalid cDNA span");
                }
                cdna_len = exons->cdna_end1[ei] -
                           exons->cdna_start1[ei] + 1u;
                if (cdna_len != exon_len ||
                    (e == 0u && exons->cdna_start1[ei] != 1u) ||
                    (e > 0u &&
                     (exons->cdna_end1[ei - 1u] == UINT32_MAX ||
                      exons->cdna_start1[ei] !=
                      exons->cdna_end1[ei - 1u] + 1u))) {
                    return layout_fail(error, DUCKVEP_ERR_MODEL_INVALID,
                                DVW_MODEL_CDNA_LAYOUT,
                                "exon cDNA spans are not contiguous and length preserving");
                }
            }
            if (exons->phase != NULL &&
                (exons->phase[ei] < -1 || exons->phase[ei] > 2 ||
                 exons->end_phase[ei] < -1 || exons->end_phase[ei] > 2)) {
                return layout_fail(error, DUCKVEP_ERR_MODEL_INVALID,
                            DVW_MODEL_PHASE,
                            "exon phase is outside -1,0,1,2");
            }
        }
        if (genomic_min != transcripts->start1[t] ||
            genomic_max != transcripts->end1[t]) {
            return layout_fail(error, DUCKVEP_ERR_MODEL_INVALID,
                        DVW_MODEL_EXON_LAYOUT,
                        "transcript span is not the outer exon envelope");
        }
    }
    if (cds_s != 0u && (!cds_start_exonic || !cds_end_exonic)) {
        return layout_fail(error, DUCKVEP_ERR_MODEL_INVALID,
                    DVW_MODEL_CDS_PROJECTION,
                    "CDS endpoint does not project into an exon");
    }
    if (transcripts->cdna_edit_offset != NULL) {
        size_t first = transcripts->cdna_edit_offset[t];
        size_t last = transcripts->cdna_edit_offset[t + 1u];
        uint64_t raw_length;
        uint64_t edited_length;
        uint64_t next_free = 1u;
        size_t i;

        if (last < first || last > transcripts->cdna_edit_count ||
            (last > first && (transcripts->cdna_edit_start1 == NULL ||
                              transcripts->cdna_edit_delta == NULL ||
                              exons->cdna_end1 == NULL || ecnt == 0u))) {
            return layout_fail(error, DUCKVEP_ERR_MODEL_INVALID,
                        DVW_MODEL_CDNA_LAYOUT,
                        "transcript cDNA edit slice is out of range");
        }
        raw_length = last > first ? exons->cdna_end1[eoff + ecnt - 1u] : 0u;
        edited_length = raw_length;
        for (i = first; i < last; i++) {
            uint64_t start = transcripts->cdna_edit_start1[i];
            int32_t delta = transcripts->cdna_edit_delta[i];
            uint64_t removed = delta < 0 ? (uint64_t)(-(int64_t)delta) : 0u;

            if (delta == 0 || start < next_free ||
                (delta < 0 && start + removed - 1u > raw_length) ||
                (delta > 0 && start > raw_length + 1u)) {
                return layout_fail(error, DUCKVEP_ERR_MODEL_INVALID,
                            DVW_MODEL_CDNA_LAYOUT,
                            "transcript cDNA edits overlap or leave the exons");
            }
            next_free = start + (removed != 0u ? removed : 1u);
            /* Bases appended after the last exon base are outside every exon
             * segment (TranscriptMapper never consumes them). */
            if (start <= raw_length) {
                edited_length = delta > 0 ? edited_length + (uint64_t)delta
                                          : edited_length - removed;
            }
        }
        if (last > first && (edited_length == 0u || edited_length > UINT32_MAX)) {
            return layout_fail(error, DUCKVEP_ERR_MODEL_INVALID,
                        DVW_MODEL_CDNA_LAYOUT,
                        "transcript cDNA edits leave an empty or oversized cDNA");
        }
    }
    return DUCKVEP_OK;
}

static int tx_cdna_edit_slice(const duckvep_transcript_model_t *tx,
                              size_t tx_idx,
                              size_t *first_out,
                              size_t *last_out) {
    size_t first;
    size_t last;

    if (tx == NULL || tx->cdna_edit_offset == NULL ||
        tx->cdna_edit_start1 == NULL || tx->cdna_edit_delta == NULL ||
        tx_idx >= tx->transcript_count) {
        return 0;
    }
    first = tx->cdna_edit_offset[tx_idx];
    last = tx->cdna_edit_offset[tx_idx + 1u];
    if (last <= first || last > tx->cdna_edit_count) return 0;
    *first_out = first;
    *last_out = last;
    return 1;
}

int duckvep_transcript_has_cdna_edits(const duckvep_transcript_model_t *transcripts,
                                      size_t tx_idx) {
    size_t first;
    size_t last;
    return tx_cdna_edit_slice(transcripts, tx_idx, &first, &last);
}

int duckvep_project_raw_to_edited_cdna(const duckvep_transcript_model_t *transcripts,
                                       size_t tx_idx,
                                       uint32_t raw_pos,
                                       uint32_t *edited_pos_out) {
    size_t first;
    size_t last;
    size_t i;
    int64_t shift = 0;
    int64_t edited;

    if (edited_pos_out == NULL) return 0;
    *edited_pos_out = 0u;
    if (raw_pos == 0u) return 0;
    if (!tx_cdna_edit_slice(transcripts, tx_idx, &first, &last)) {
        *edited_pos_out = raw_pos;
        return 1;
    }
    for (i = first; i < last; i++) {
        uint32_t start = transcripts->cdna_edit_start1[i];
        int32_t delta = transcripts->cdna_edit_delta[i];

        if (raw_pos < start) break;
        if (delta < 0 && (uint64_t)raw_pos - start < (uint64_t)(-(int64_t)delta))
            return 0;
        shift += delta;
    }
    edited = (int64_t)raw_pos + shift;
    if (edited <= 0 || edited > (int64_t)UINT32_MAX) return 0;
    *edited_pos_out = (uint32_t)edited;
    return 1;
}

int duckvep_project_edited_to_raw_cdna(const duckvep_transcript_model_t *transcripts,
                                       size_t tx_idx,
                                       uint32_t edited_pos,
                                       uint32_t *raw_pos_out) {
    size_t first;
    size_t last;
    size_t i;
    int64_t shift = 0;
    int64_t raw;

    if (raw_pos_out == NULL) return 0;
    *raw_pos_out = 0u;
    if (edited_pos == 0u) return 0;
    if (!tx_cdna_edit_slice(transcripts, tx_idx, &first, &last)) {
        *raw_pos_out = edited_pos;
        return 1;
    }
    for (i = first; i < last; i++) {
        int64_t edited_start = (int64_t)transcripts->cdna_edit_start1[i] + shift;
        int32_t delta = transcripts->cdna_edit_delta[i];

        if ((int64_t)edited_pos < edited_start) break;
        if (delta > 0 && (int64_t)edited_pos < edited_start + delta) return 0;
        shift += delta;
    }
    raw = (int64_t)edited_pos - shift;
    if (raw <= 0 || raw > (int64_t)UINT32_MAX) return 0;
    *raw_pos_out = (uint32_t)raw;
    return 1;
}

uint32_t duckvep_project_transcript_cdna_length(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx) {
    size_t off;
    size_t cnt;
    size_t first;
    size_t last;
    int64_t length;

    if (transcripts == NULL || exons == NULL || exons->cdna_end1 == NULL ||
        transcripts->exon_offset == NULL || transcripts->exon_count == NULL ||
        tx_idx >= transcripts->transcript_count) {
        return 0u;
    }
    off = (size_t)transcripts->exon_offset[tx_idx];
    cnt = (size_t)transcripts->exon_count[tx_idx];
    if (cnt == 0u || off > exons->exon_count || cnt > exons->exon_count - off)
        return 0u;
    length = (int64_t)exons->cdna_end1[off + cnt - 1u];
    if (tx_cdna_edit_slice(transcripts, tx_idx, &first, &last)) {
        size_t i;
        uint32_t raw_length = exons->cdna_end1[off + cnt - 1u];
        for (i = first; i < last; i++) {
            if (transcripts->cdna_edit_start1[i] <= raw_length)
                length += transcripts->cdna_edit_delta[i];
        }
    }
    return length > 0 && length <= (int64_t)UINT32_MAX ? (uint32_t)length : 0u;
}

uint32_t duckvep_project_unedited_cdna_length(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx) {
    size_t off;
    size_t cnt;

    if (transcripts == NULL || exons == NULL || exons->cdna_end1 == NULL ||
        transcripts->exon_offset == NULL || transcripts->exon_count == NULL ||
        tx_idx >= transcripts->transcript_count) {
        return 0u;
    }
    off = (size_t)transcripts->exon_offset[tx_idx];
    cnt = (size_t)transcripts->exon_count[tx_idx];
    if (cnt == 0u || off > exons->exon_count || cnt > exons->exon_count - off)
        return 0u;
    return exons->cdna_end1[off + cnt - 1u];
}

duckvep_transcript_model_t duckvep_project_unedited_view(
    const duckvep_transcript_model_t *transcripts) {
    duckvep_transcript_model_t view;

    memset(&view, 0, sizeof(view));
    if (transcripts == NULL) return view;
    view = *transcripts;
    view.cdna_edit_offset = NULL;
    view.cdna_edit_start1 = NULL;
    view.cdna_edit_delta = NULL;
    view.cdna_edit_misalignment = NULL;
    view.cdna_edit_count = 0u;
    return view;
}

static int valid_tx_exon_slice(const duckvep_transcript_model_t *tx,
                               const duckvep_exon_model_t *ex,
                               size_t tx_idx,
                               size_t *off_out,
                               size_t *cnt_out) {
    size_t off;
    size_t cnt;

    if (tx == NULL || ex == NULL || off_out == NULL || cnt_out == NULL) return 0;
    if (tx_idx >= tx->transcript_count) return 0;
    if (tx->exon_offset == NULL || tx->exon_count == NULL || tx->strand == NULL) {
        return 0;
    }
    if (ex->start1 == NULL || ex->end1 == NULL ||
        ex->cdna_start1 == NULL || ex->cdna_end1 == NULL) {
        return 0;
    }

    off = (size_t)tx->exon_offset[tx_idx];
    cnt = (size_t)tx->exon_count[tx_idx];
    if (cnt == 0u || off > ex->exon_count || cnt > ex->exon_count - off) return 0;

    *off_out = off;
    *cnt_out = cnt;
    return 1;
}

static uint8_t coding_phase_offset(const duckvep_exon_model_t *ex, size_t exon_idx) {
    int8_t ph;
    if (ex == NULL || ex->phase == NULL || exon_idx >= ex->exon_count) return 0u;
    ph = ex->phase[exon_idx];
    return ph > 0 ? (uint8_t)ph : 0u;
}

int duckvep_project_genomic_to_cdna(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          genomic_pos,
    uint32_t                         *cdna_pos_out,
    uint32_t                         *exon_idx_out) {

    size_t off;
    size_t cnt;
    size_t lo;
    size_t hi;
    size_t i;
    int fwd;

    if (cdna_pos_out == NULL) return 0;
    *cdna_pos_out = 0u;
    if (exon_idx_out != NULL) *exon_idx_out = 0u;
    if (!valid_tx_exon_slice(transcripts, exons, tx_idx, &off, &cnt)) return 0;

    fwd = transcripts->strand[tx_idx] >= 0;
    lo = 0u;
    hi = cnt;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2u;
        size_t ei = off + mid;

        if (fwd ? exons->end1[ei] < genomic_pos
                : exons->start1[ei] > genomic_pos) {
            lo = mid + 1u;
        } else {
            hi = mid;
        }
    }
    if (lo >= cnt) return 0;
    i = off + lo;
    {
        uint32_t es = exons->start1[i];
        uint32_t ee = exons->end1[i];
        uint32_t cs = exons->cdna_start1[i];
        uint32_t ce = exons->cdna_end1[i];
        uint32_t cdna;

        if (es > ee || cs == 0u || ce < cs ||
            genomic_pos < es || genomic_pos > ee) {
            return 0;
        }
        cdna = fwd ? (uint32_t)(cs + (genomic_pos - es))
                   : (uint32_t)(cs + (ee - genomic_pos));
        if (cdna > ce) return 0;
        if (!duckvep_project_raw_to_edited_cdna(transcripts, tx_idx, cdna, &cdna))
            return 0;
        *cdna_pos_out = cdna;
        if (exon_idx_out != NULL) *exon_idx_out = (uint32_t)i;
        return 1;
    }
}

int duckvep_project_cdna_to_genomic(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          cdna_pos,
    uint32_t                         *genomic_pos_out,
    uint32_t                         *exon_idx_out) {

    size_t off;
    size_t cnt;
    size_t lo;
    size_t hi;
    size_t i;
    int fwd;

    if (genomic_pos_out == NULL || cdna_pos == 0u) return 0;
    *genomic_pos_out = 0u;
    if (exon_idx_out != NULL) *exon_idx_out = 0u;
    if (!valid_tx_exon_slice(transcripts, exons, tx_idx, &off, &cnt)) return 0;
    if (!duckvep_project_edited_to_raw_cdna(transcripts, tx_idx, cdna_pos, &cdna_pos))
        return 0;

    fwd = transcripts->strand[tx_idx] >= 0;
    lo = 0u;
    hi = cnt;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2u;
        size_t ei = off + mid;

        if (exons->cdna_end1[ei] < cdna_pos)
            lo = mid + 1u;
        else
            hi = mid;
    }
    if (lo >= cnt) return 0;
    i = off + lo;
    {
        uint32_t es = exons->start1[i];
        uint32_t ee = exons->end1[i];
        uint32_t cs = exons->cdna_start1[i];
        uint32_t ce = exons->cdna_end1[i];
        uint32_t genomic;

        if (es > ee || cs == 0u || ce < cs ||
            cdna_pos < cs || cdna_pos > ce) {
            return 0;
        }
        genomic = fwd ? (uint32_t)(es + (cdna_pos - cs))
                      : (uint32_t)(ee - (cdna_pos - cs));
        if (genomic < es || genomic > ee) return 0;
        *genomic_pos_out = genomic;
        if (exon_idx_out != NULL) *exon_idx_out = (uint32_t)i;
        return 1;
    }
}

int duckvep_project_coding_cdna_bounds(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                         *coding_start_cdna_out,
    uint32_t                         *coding_end_cdna_out,
    uint32_t                         *coding_start_exon_idx_out,
    uint8_t                          *phase_offset_out) {

    uint32_t start_genomic;
    uint32_t end_genomic;
    uint32_t coding_start_cdna;
    uint32_t coding_end_cdna;
    uint32_t coding_start_exon_idx;
    uint32_t ignored_exon_idx;
    uint8_t phase;

    if (coding_start_cdna_out != NULL) *coding_start_cdna_out = 0u;
    if (coding_end_cdna_out != NULL) *coding_end_cdna_out = 0u;
    if (coding_start_exon_idx_out != NULL) {
        *coding_start_exon_idx_out = 0u;
    }
    if (phase_offset_out != NULL) *phase_offset_out = 0u;
    if (transcripts == NULL || exons == NULL ||
        coding_start_cdna_out == NULL || coding_end_cdna_out == NULL ||
        tx_idx >= transcripts->transcript_count ||
        transcripts->strand == NULL || transcripts->cds_start1 == NULL ||
        transcripts->cds_end1 == NULL ||
        transcripts->cds_start1[tx_idx] == 0u ||
        transcripts->cds_end1[tx_idx] < transcripts->cds_start1[tx_idx]) {
        return 0;
    }

    if (transcripts->cds_cdna_start1 != NULL &&
        transcripts->cds_cdna_end1 != NULL &&
        transcripts->cds_start_exon_index != NULL &&
        transcripts->cds_phase_offset != NULL &&
        transcripts->cds_cdna_start1[tx_idx] != 0u) {
        coding_start_cdna = transcripts->cds_cdna_start1[tx_idx];
        coding_end_cdna = transcripts->cds_cdna_end1[tx_idx];
        coding_start_exon_idx =
            transcripts->cds_start_exon_index[tx_idx];
        phase = transcripts->cds_phase_offset[tx_idx];
        if (coding_end_cdna < coding_start_cdna ||
            coding_start_exon_idx >= exons->exon_count || phase > 2u) {
            return 0;
        }
    } else {
        start_genomic = transcripts->strand[tx_idx] > 0
            ? transcripts->cds_start1[tx_idx]
            : transcripts->cds_end1[tx_idx];
        end_genomic = transcripts->strand[tx_idx] > 0
            ? transcripts->cds_end1[tx_idx]
            : transcripts->cds_start1[tx_idx];
        if (!duckvep_project_genomic_to_cdna(
                transcripts, exons, tx_idx, start_genomic,
                &coding_start_cdna, &coding_start_exon_idx) ||
            !duckvep_project_genomic_to_cdna(
                transcripts, exons, tx_idx, end_genomic,
                &coding_end_cdna, &ignored_exon_idx) ||
            coding_end_cdna < coding_start_cdna) {
            return 0;
        }
        phase = coding_phase_offset(exons, (size_t)coding_start_exon_idx);
    }

    *coding_start_cdna_out = coding_start_cdna;
    *coding_end_cdna_out = coding_end_cdna;
    if (coding_start_exon_idx_out != NULL) {
        *coding_start_exon_idx_out = coding_start_exon_idx;
    }
    if (phase_offset_out != NULL) *phase_offset_out = phase;
    return 1;
}

static int project_mapper_insert_cdna_bounds(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event,
    uint32_t                         *cdna_start_out,
    uint32_t                         *cdna_end_out) {

    uint32_t after_genomic;
    uint32_t before_genomic;
    uint32_t after_cdna = 0u;
    uint32_t before_cdna = 0u;
    int after_exonic;
    int before_exonic;

    if (transcripts == NULL || exons == NULL || event == NULL ||
        cdna_start_out == NULL || cdna_end_out == NULL ||
        tx_idx >= transcripts->transcript_count ||
        transcripts->strand == NULL || event->feature_start1 == 0u ||
        event->feature_end1 == UINT32_MAX ||
        event->feature_start1 != event->feature_end1 + 1u) {
        return 0;
    }
    /* In transcript order, map_insert's returned start is the flank after the
     * insertion and its returned end is the flank before it. When one flank
     * maps to a Gap, Mapper::map_insert drops that item and moves the surviving
     * coordinate one base inward to retain start=end+1 geometry. */
    after_genomic = transcripts->strand[tx_idx] > 0
        ? event->feature_start1 : event->feature_end1;
    before_genomic = transcripts->strand[tx_idx] > 0
        ? event->feature_end1 : event->feature_start1;
    after_exonic = after_genomic != 0u &&
        duckvep_project_genomic_to_cdna(
            transcripts, exons, tx_idx, after_genomic, &after_cdna, NULL);
    before_exonic = before_genomic != 0u &&
        duckvep_project_genomic_to_cdna(
            transcripts, exons, tx_idx, before_genomic, &before_cdna, NULL);
    if (!after_exonic && !before_exonic) return 0;
    if (after_exonic && before_exonic) {
        *cdna_start_out = after_cdna;
        *cdna_end_out = before_cdna;
    } else if (before_exonic) {
        if (before_cdna == UINT32_MAX) return 0;
        *cdna_start_out = before_cdna + 1u;
        *cdna_end_out = before_cdna;
    } else {
        *cdna_start_out = after_cdna;
        *cdna_end_out = after_cdna - 1u;
    }
    return 1;
}

static int project_feature_cdna_bounds_unshifted(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event,
    uint32_t                         *cdna_start_out,
    uint32_t                         *cdna_end_out) {

    uint32_t cdna_start;
    uint32_t cdna_end;

    if (transcripts == NULL || exons == NULL || event == NULL ||
        tx_idx >= transcripts->transcript_count ||
        transcripts->strand == NULL || event->feature_start1 == 0u ||
        cdna_start_out == NULL || cdna_end_out == NULL) {
        return 0;
    }
    if (event->feature_end1 != UINT32_MAX &&
        event->feature_start1 == event->feature_end1 + 1u) {
        if (!project_mapper_insert_cdna_bounds(
                transcripts, exons, tx_idx, event,
                &cdna_start, &cdna_end)) {
            return 0;
        }
    } else {
        uint32_t first_genomic = transcripts->strand[tx_idx] > 0
            ? event->feature_start1 : event->feature_end1;
        uint32_t last_genomic = transcripts->strand[tx_idx] > 0
            ? event->feature_end1 : event->feature_start1;
        if (event->feature_end1 == 0u ||
            !duckvep_project_genomic_to_cdna(
                transcripts, exons, tx_idx, first_genomic,
                &cdna_start, NULL) ||
            !duckvep_project_genomic_to_cdna(
                transcripts, exons, tx_idx, last_genomic,
                &cdna_end, NULL)) {
            return 0;
        }
    }
    if (cdna_start == 0u || cdna_end == 0u) return 0;
    *cdna_start_out = cdna_start;
    *cdna_end_out = cdna_end;
    return 1;
}

int duckvep_project_feature_overlaps_start_codon_unshifted(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event) {

    uint32_t cdna_start;
    uint32_t cdna_end;
    uint32_t coding_start;
    uint32_t coding_end;

    if (transcripts == NULL || tx_idx >= transcripts->transcript_count ||
        transcripts->flags == NULL ||
        (transcripts->flags[tx_idx] &
         (uint64_t)DUCKVEP_TX_CDS_START_NF) != 0u ||
        !project_feature_cdna_bounds_unshifted(
            transcripts, exons, tx_idx, event, &cdna_start, &cdna_end) ||
        !duckvep_project_coding_cdna_bounds(
            transcripts, exons, tx_idx, &coding_start, &coding_end,
            NULL, NULL) ||
        coding_start > UINT32_MAX - 2u) {
        return 0;
    }
    (void)coding_end;
    return cdna_end >= coding_start && cdna_start <= coding_start + 2u;
}

int duckvep_project_feature_overlaps_stop_codon_unshifted(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event) {

    uint32_t cdna_start;
    uint32_t cdna_end;
    uint32_t coding_start;
    uint32_t coding_end;

    if (transcripts == NULL || tx_idx >= transcripts->transcript_count ||
        transcripts->flags == NULL ||
        (transcripts->flags[tx_idx] &
         (uint64_t)DUCKVEP_TX_CDS_END_NF) != 0u ||
        !project_feature_cdna_bounds_unshifted(
            transcripts, exons, tx_idx, event, &cdna_start, &cdna_end) ||
        !duckvep_project_coding_cdna_bounds(
            transcripts, exons, tx_idx, &coding_start, &coding_end,
            NULL, NULL) ||
        coding_end < 3u) {
        return 0;
    }
    (void)coding_start;
    return cdna_end >= coding_end - 2u && cdna_start <= coding_end;
}

int duckvep_project_feature_has_coding_precondition_unshifted(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event) {

    size_t offset;
    size_t count;
    size_t i;
    uint32_t low;
    uint32_t high;
    uint32_t cds_low;
    uint32_t cds_high;

    if (!valid_tx_exon_slice(transcripts, exons, tx_idx, &offset, &count) ||
        event == NULL || transcripts->start1 == NULL ||
        transcripts->end1 == NULL || transcripts->cds_start1 == NULL ||
        transcripts->cds_end1 == NULL || event->feature_start1 == 0u ||
        event->feature_end1 == 0u ||
        transcripts->cds_start1[tx_idx] == 0u ||
        transcripts->cds_end1[tx_idx] < transcripts->cds_start1[tx_idx]) {
        return 0;
    }
    /* BaseVariationFeatureOverlapAllele::_bvfo_preds applies overlap() to
     * reversed insertion coordinates before normalizing them for exon trees. */
    if (event->feature_end1 < transcripts->start1[tx_idx] ||
        event->feature_start1 > transcripts->end1[tx_idx]) {
        return 0;
    }
    low = event->feature_start1 < event->feature_end1
        ? event->feature_start1 : event->feature_end1;
    high = event->feature_start1 > event->feature_end1
        ? event->feature_start1 : event->feature_end1;
    for (i = offset; i < offset + count; i++) {
        cds_low = exons->start1[i] > transcripts->cds_start1[tx_idx]
            ? exons->start1[i] : transcripts->cds_start1[tx_idx];
        cds_high = exons->end1[i] < transcripts->cds_end1[tx_idx]
            ? exons->end1[i] : transcripts->cds_end1[tx_idx];
        if (cds_low <= cds_high && high >= cds_low && low <= cds_high) {
            return 1;
        }
    }
    /* VEP stretches exon overlaps by 12 bases when the transcript has an
     * intron of at most 13 bases. A CDS mapper gap still counts as coding. */
    if (high >= transcripts->cds_start1[tx_idx] &&
        low <= transcripts->cds_end1[tx_idx]) {
        int short_intron = 0;
        for (i = offset + 1u; i < offset + count; i++) {
            int64_t gap = transcripts->strand[tx_idx] > 0
                ? (int64_t)exons->start1[i] - exons->end1[i - 1u] - 1
                : (int64_t)exons->start1[i - 1u] - exons->end1[i] - 1;
            if (gap > 0 && gap <= 13) {
                short_intron = 1;
                break;
            }
        }
        if (short_intron) {
            for (i = offset; i < offset + count; i++) {
                if ((int64_t)high >= (int64_t)exons->start1[i] - 12 &&
                    (int64_t)low <= (int64_t)exons->end1[i] + 12) return 1;
            }
        }
    }
    return 0;
}

int duckvep_project_vep_cds_position(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          physical_position1,
    uint8_t                           physical_phase,
    uint32_t                         *position_out,
    uint8_t                          *phase_out) {

    size_t offset;
    size_t count;
    int8_t phase;
    uint32_t unpadded_position;

    if (position_out != NULL) *position_out = 0u;
    if (phase_out != NULL) *phase_out = 0u;
    if (position_out == NULL || phase_out == NULL) return 0;
    if (!valid_tx_exon_slice(transcripts, exons, tx_idx, &offset, &count) ||
        physical_phase > 2u || physical_position1 <= physical_phase) return 0;
    phase = exons->phase == NULL ? 0 : exons->phase[offset];
    if (phase < -1 || phase > 2) return 0;
    unpadded_position = physical_position1 - physical_phase;
    phase = phase > 0 ? phase : 0;
    if (unpadded_position > UINT32_MAX - (uint32_t)phase) return 0;
    *phase_out = (uint8_t)phase;
    *position_out = unpadded_position + *phase_out;
    return 1;
}

int duckvep_project_vep_coding_position(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_coding_projection_t *physical,
    duckvep_coding_projection_t      *out) {

    duckvep_coding_projection_t result;
    uint8_t physical_phase;

    if (out == NULL) return 0;
    if (physical == NULL) {
        memset(out, 0, sizeof *out);
        return 0;
    }
    result = *physical;
    physical_phase = result.phase_offset;
    memset(out, 0, sizeof *out);
    if (!duckvep_project_vep_cds_position(transcripts, exons, tx_idx,
            result.cds_pos, physical_phase, &result.cds_pos, &result.phase_offset)) return 0;
    if (result.phase_offset == physical_phase) {
        *out = result;
        return 1;
    }
    result.protein_pos = (result.cds_pos - 1u) / 3u + 1u;
    result.codon_offset = (uint8_t)((result.cds_pos - 1u) % 3u);
    result.codon_start_cds = result.cds_pos - result.codon_offset;
    *out = result;
    return 1;
}

static int project_vep_coding_base(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          genomic_pos,
    duckvep_coding_projection_t      *out) {

    return duckvep_project_coding_base(transcripts, exons, tx_idx, genomic_pos, out) &&
        duckvep_project_vep_coding_position(transcripts, exons, tx_idx, out, out);
}

int duckvep_project_complete_feature_translation_bounds(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event,
    uint32_t                          genomic_shift,
    uint32_t                         *cds_start_out,
    uint32_t                         *cds_end_out) {

    duckvep_coding_projection_t first;
    duckvep_coding_projection_t last;
    uint32_t first_cdna;
    uint32_t last_cdna;
    uint32_t first_exon;
    uint32_t last_exon;
    uint32_t feature_start;
    uint32_t feature_end;
    uint32_t first_genomic;
    uint32_t last_genomic;
    int first_exonic;
    int last_exonic;
    int first_coding;
    int last_coding;
    int8_t strand;

    if (cds_start_out == NULL || cds_end_out == NULL) return 0;
    *cds_start_out = 0u;
    *cds_end_out = 0u;
    if (transcripts == NULL || exons == NULL || event == NULL ||
        tx_idx >= transcripts->transcript_count ||
        transcripts->strand == NULL || event->feature_start1 == 0u ||
        event->feature_end1 == 0u) {
        return 0;
    }
    strand = transcripts->strand[tx_idx];
    feature_start = event->feature_start1;
    feature_end = event->feature_end1;
    if (strand > 0) {
        if (feature_start > UINT32_MAX - genomic_shift ||
            feature_end > UINT32_MAX - genomic_shift) {
            return 0;
        }
        feature_start += genomic_shift;
        feature_end += genomic_shift;
    } else {
        if (feature_start <= genomic_shift || feature_end <= genomic_shift) {
            return 0;
        }
        feature_start -= genomic_shift;
        feature_end -= genomic_shift;
    }
    first_genomic = strand > 0 ? feature_start : feature_end;
    last_genomic = strand > 0 ? feature_end : feature_start;
    if (feature_end != UINT32_MAX && feature_start == feature_end + 1u) {
        /* Mapper::map_insert first maps both flanks as a two-base interval.
         * Intronic/transcript-external Gap items are then removed, while an
         * exonic UTR flank survives genomic2cdna() and becomes a Gap only in
         * genomic2cds(). Thus one coding exon flank is sufficient when the
         * other flank is not exonic, but two exonic flanks must both be in
         * CDS. This is observably different from projecting both raw genomic
         * endpoints independently. */
        first_exonic = duckvep_project_genomic_to_cdna(
            transcripts, exons, tx_idx, first_genomic,
            &first_cdna, &first_exon);
        last_exonic = duckvep_project_genomic_to_cdna(
            transcripts, exons, tx_idx, last_genomic,
            &last_cdna, &last_exon);
        (void)first_exon;
        (void)last_exon;
        first_coding = project_vep_coding_base(
            transcripts, exons, tx_idx, first_genomic, &first);
        last_coding = project_vep_coding_base(
            transcripts, exons, tx_idx, last_genomic, &last);
        if ((first_exonic && last_exonic &&
             (!first_coding || !last_coding)) ||
            (!first_exonic && !last_exonic) ||
            (first_exonic && !last_exonic && !first_coding) ||
            (!first_exonic && last_exonic && !last_coding)) {
            return 0;
        }
        /* map_insert narrows a lone exonic flank to the cDNA insertion
         * interval beside it: (c, c-1) after a transcript-3' flank at c,
         * (c+1, c) before a transcript-5' one. genomic2cds() turns that
         * interval into a Gap unless both of its bases lie in the CDS, so an
         * insertion between an intron and the first or last CDS base has no
         * translation coordinates. */
        if (first_exonic != last_exonic) {
            uint32_t coding_start_cdna;
            uint32_t coding_end_cdna;

            if (!duckvep_project_coding_cdna_bounds(
                    transcripts, exons, tx_idx, &coding_start_cdna,
                    &coding_end_cdna, NULL, NULL) ||
                (first_exonic && first_cdna <= coding_start_cdna) ||
                (last_exonic && last_cdna >= coding_end_cdna)) {
                return 0;
            }
        }
        if (first_coding && last_coding) {
            if (transcripts->flags != NULL &&
                (transcripts->flags[tx_idx] &
                    DUCKVEP_TX_RNA_EDIT_UNEDITED_SPLICED_SEQ) &&
                duckvep_compat_enabled(DUCKVEP_COMPAT_VEP_116,
                    DUCKVEP_COMPAT_RNA_EDIT_INSERTION_REPLACES_GAP) &&
                first.cds_pos > last.cds_pos &&
                first.cds_pos - last.cds_pos > 1u &&
                ((transcripts->strand[tx_idx] > 0 &&
                  event->feature_start1 <= transcripts->cds_end1[tx_idx] &&
                  transcripts->cds_end1[tx_idx] - event->feature_start1 < 3u) ||
                 (transcripts->strand[tx_idx] < 0 &&
                  event->feature_end1 >= transcripts->cds_start1[tx_idx] &&
                  event->feature_end1 - transcripts->cds_start1[tx_idx] < 3u))) {
                *cds_start_out = last.cds_pos + 1u;
                *cds_end_out = first.cds_pos - 1u;
            } else {
                *cds_start_out = first.cds_pos;
                *cds_end_out = last.cds_pos;
            }
        } else if (first_coding) {
            *cds_start_out = first.cds_pos;
            *cds_end_out = first.cds_pos;
        } else {
            *cds_start_out = last.cds_pos;
            *cds_end_out = last.cds_pos;
        }
        return 1;
    }
    if (!project_vep_coding_base(
            transcripts, exons, tx_idx, first_genomic, &first) ||
        !project_vep_coding_base(
            transcripts, exons, tx_idx, last_genomic, &last)) {
        return 0;
    }
    *cds_start_out = first.cds_pos;
    *cds_end_out = last.cds_pos;
    return 1;
}

int duckvep_project_coding_base(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          genomic_pos,
    duckvep_coding_projection_t      *out) {

    duckvep_coding_projection_t r;
    uint32_t cdna = 0u;
    uint32_t exon_idx = 0u;
    uint32_t coding_start_cdna = 0u;
    uint32_t coding_end_cdna = 0u;
    uint32_t cds_pos;
    uint8_t phase;

    if (out == NULL || transcripts == NULL) return 0;
    memset(&r, 0, sizeof r);
    *out = r;
    if (tx_idx >= transcripts->transcript_count) return 0;
    if (transcripts->strand == NULL || transcripts->cds_start1 == NULL ||
        transcripts->cds_end1 == NULL) {
        return 0;
    }
    if (transcripts->cds_start1[tx_idx] == 0u || transcripts->cds_end1[tx_idx] == 0u ||
        transcripts->cds_end1[tx_idx] < transcripts->cds_start1[tx_idx]) {
        return 0;
    }

    if (!duckvep_project_genomic_to_cdna(transcripts, exons, tx_idx, genomic_pos,
                                         &cdna, &exon_idx)) {
        return 0;
    }

    if (!duckvep_project_coding_cdna_bounds(
            transcripts, exons, tx_idx, &coding_start_cdna,
            &coding_end_cdna, NULL, &phase)) {
        return 0;
    }
    if (cdna < coding_start_cdna || cdna > coding_end_cdna) return 0;
    cds_pos = (uint32_t)(cdna - coding_start_cdna + 1u + (uint32_t)phase);

    r.cdna_pos = cdna;
    r.cds_pos = cds_pos;
    r.protein_pos = (uint32_t)((cds_pos - 1u) / 3u + 1u);
    r.codon_offset = (uint8_t)((cds_pos - 1u) % 3u);
    r.codon_start_cds = (uint32_t)(cds_pos - (uint32_t)r.codon_offset);
    r.exon_idx = exon_idx;
    r.phase_offset = phase;
    *out = r;
    return 1;
}

int duckvep_project_feature_translation_start(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event,
    duckvep_coding_projection_t      *out) {

    uint32_t first_genomic1;

    if (out == NULL) return 0;
    memset(out, 0, sizeof *out);
    if (transcripts == NULL || event == NULL || event->interbase ||
        tx_idx >= transcripts->transcript_count ||
        event->feature_start1 == 0u ||
        event->feature_end1 < event->feature_start1) {
        return 0;
    }

    /* TranscriptMapper reverses mapper pieces for a reverse-strand
     * transcript. Its first item is therefore the high genomic endpoint. */
    first_genomic1 = transcripts->strand[tx_idx] >= 0
        ? event->feature_start1 : event->feature_end1;
    return project_vep_coding_base(
        transcripts, exons, tx_idx, first_genomic1, out);
}

int duckvep_cds_position_is_partial_codon(
    size_t   cds_length,
    uint32_t cds_position1) {

    size_t codon_start0;
    size_t last_codon_length;

    if (cds_position1 == 0u || (size_t)cds_position1 > cds_length ||
        (cds_length % 3u) == 0u) {
        return 0;
    }
    codon_start0 = ((size_t)cds_position1 - 1u) / 3u * 3u;
    last_codon_length = cds_length - codon_start0;
    return last_codon_length > 0u && last_codon_length < 3u;
}

int duckvep_project_event_to_cds(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event,
    uint32_t                         *cds_start_out,
    uint32_t                         *cds_end_out) {

    duckvep_coding_projection_t first_projection;
    duckvep_coding_projection_t last_projection;
    uint32_t min_cds = UINT32_MAX;
    uint32_t max_cds = 0u;

    if (cds_start_out == NULL || cds_end_out == NULL) return 0;
    *cds_start_out = 0u;
    *cds_end_out = 0u;
    if (transcripts == NULL || exons == NULL || event == NULL ||
        tx_idx >= transcripts->transcript_count) {
        return 0;
    }
    if (event->interbase) {
        uint32_t boundary = event->insertion_boundary0;
        uint32_t right = duckvep_event_right_flank1(event);
        uint32_t projected_pos = event->start1;
        uint32_t cds_boundary;

        if (!duckvep_project_coding_base(transcripts, exons, tx_idx,
                                         projected_pos, &first_projection)) {
            projected_pos = event->anchor_side ==
                                (uint8_t)DUCKVEP_EVENT_ANCHOR_LEFT
                              ? right
                              : boundary;
            if (projected_pos == 0u ||
                !duckvep_project_coding_base(transcripts, exons, tx_idx,
                                             projected_pos, &first_projection)) {
                return 0;
            }
        }
        if (projected_pos == boundary) {
            if (transcripts->strand[tx_idx] > 0) {
                if (first_projection.cds_pos == UINT32_MAX) return 0;
                cds_boundary = first_projection.cds_pos + 1u;
            } else {
                cds_boundary = first_projection.cds_pos;
            }
        } else if (projected_pos == right) {
            if (transcripts->strand[tx_idx] > 0) {
                cds_boundary = first_projection.cds_pos;
            } else {
                if (first_projection.cds_pos == UINT32_MAX) return 0;
                cds_boundary = first_projection.cds_pos + 1u;
            }
        } else {
            return 0;
        }
        if (cds_boundary == 0u) return 0;
        *cds_start_out = cds_boundary;
        *cds_end_out = cds_boundary;
        return 1;
    }

    if (event->ref_diff_length == 0u || event->start1 == 0u ||
        (uint64_t)event->ref_diff_length - 1u >
            (uint64_t)UINT32_MAX - (uint64_t)event->start1) {
        return 0;
    }
    if (!duckvep_project_coding_base(
            transcripts, exons, tx_idx, event->start1, &first_projection) ||
        !duckvep_project_coding_base(
            transcripts, exons, tx_idx,
            event->start1 + (uint32_t)event->ref_diff_length - 1u,
            &last_projection)) {
        return 0;
    }
    min_cds = first_projection.cds_pos < last_projection.cds_pos
        ? first_projection.cds_pos : last_projection.cds_pos;
    max_cds = first_projection.cds_pos > last_projection.cds_pos
        ? first_projection.cds_pos : last_projection.cds_pos;
    if (min_cds == UINT32_MAX || max_cds < min_cds ||
        max_cds - min_cds + 1u != (uint32_t)event->ref_diff_length) {
        return 0;
    }
    *cds_start_out = min_cds;
    *cds_end_out = max_cds;
    return 1;
}

int duckvep_project_feature_to_cds(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event,
    uint32_t                         *cds_start_out,
    uint32_t                         *cds_end_out) {

    duckvep_coding_projection_t first;
    duckvep_coding_projection_t last;
    uint32_t feature_start1;
    uint32_t feature_end1;

    if (cds_start_out == NULL || cds_end_out == NULL) return 0;
    *cds_start_out = 0u;
    *cds_end_out = 0u;
    if (transcripts == NULL || exons == NULL || event == NULL ||
        tx_idx >= transcripts->transcript_count) {
        return 0;
    }

    feature_start1 = event->feature_start1;
    feature_end1 = event->feature_end1;
    if (event->interbase) {
        uint32_t cds_boundary;
        uint32_t ignored_end;
        uint32_t coding_start_cdna;
        uint32_t coding_end_cdna;
        uint8_t physical_phase;
        uint8_t feature_phase;

        if (feature_start1 == 0u || feature_end1 == UINT32_MAX ||
            feature_start1 != feature_end1 + 1u) {
            return 0;
        }
        /* VEP's mapper projects an empty insertion interval from whichever
         * genomic flank maps, including an exon edge. The ordinary insertion
         * projector implements that rule and returns the transcript boundary.
         * TranscriptVariation then exposes the boundary as a reversed range. */
        if (!duckvep_project_event_to_cds(
                transcripts, exons, tx_idx, event,
                &cds_boundary, &ignored_end) || cds_boundary == 0u) {
            return 0;
        }
        if (!duckvep_project_coding_cdna_bounds(transcripts, exons, tx_idx,
                &coding_start_cdna, &coding_end_cdna, NULL, &physical_phase) ||
            !duckvep_project_vep_cds_position(transcripts, exons, tx_idx,
                cds_boundary, physical_phase, &cds_boundary, &feature_phase)) {
            return 0;
        }
        *cds_start_out = cds_boundary;
        *cds_end_out = cds_boundary - 1u;
        return 1;
    }
    if (feature_start1 == 0u || feature_end1 == 0u ||
        feature_end1 < feature_start1) {
        return 0;
    }
    if (!project_vep_coding_base(
            transcripts, exons, tx_idx, feature_start1, &first) ||
        !project_vep_coding_base(
            transcripts, exons, tx_idx, feature_end1, &last)) {
        return 0;
    }
    *cds_start_out = first.cds_pos < last.cds_pos
        ? first.cds_pos : last.cds_pos;
    *cds_end_out = first.cds_pos > last.cds_pos
        ? first.cds_pos : last.cds_pos;
    return *cds_start_out != 0u && *cds_end_out != 0u;
}

/* Upper cDNA bound of within_cdna: Ensembl compares with the unedited
 * Transcript::length; the edited length is the strict bound. */
static uint32_t project_within_cdna_length(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx) {
    return duckvep_compat_enabled(DUCKVEP_COMPAT_VEP_116,
                                  DUCKVEP_COMPAT_RNA_EDIT_UNEDITED_WITHIN_CDNA)
        ? duckvep_project_unedited_cdna_length(transcripts, exons, tx_idx)
        : duckvep_project_transcript_cdna_length(transcripts, exons, tx_idx);
}

int duckvep_project_genomic_within_cdna(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          genomic_pos) {
    uint32_t cdna = 0u;

    if (!duckvep_project_genomic_to_cdna(transcripts, exons, tx_idx,
                                         genomic_pos, &cdna, NULL)) {
        return 0;
    }
    return cdna <= project_within_cdna_length(transcripts, exons, tx_idx);
}

void duckvep_project_span_cdna_facts(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          start1,
    uint32_t                          end1,
    uint8_t                          *within_cdna_out,
    uint8_t                          *within_cds_out) {
    size_t off;
    size_t cnt;
    size_t e;
    uint32_t cds_s;
    uint32_t cds_e;
    int fwd;
    uint8_t within_cdna = 0u;
    uint8_t within_cds = 0u;

    if (within_cdna_out != NULL) *within_cdna_out = 0u;
    if (within_cds_out != NULL) *within_cds_out = 0u;
    if (!valid_tx_exon_slice(transcripts, exons, tx_idx, &off, &cnt) ||
        start1 > end1) {
        return;
    }
    cds_s = transcripts->cds_start1[tx_idx];
    cds_e = transcripts->cds_end1[tx_idx];
    fwd = transcripts->strand[tx_idx] >= 0;
    for (e = 0u; e < cnt && (!within_cdna || (cds_s != 0u && !within_cds)); e++) {
        uint32_t es = exons->start1[off + e];
        uint32_t ee = exons->end1[off + e];
        uint32_t lo = start1 > es ? start1 : es;
        uint32_t hi = end1 < ee ? end1 : ee;
        uint64_t p;

        if (lo > hi) continue;
        /* The transcript-5' mapped base carries the smallest cDNA position of
         * the overlap: one mapped base decides Ensembl's within_cdna. */
        for (p = 0u; !within_cdna && p <= (uint64_t)(hi - lo); p++) {
            uint32_t g = fwd ? lo + (uint32_t)p : hi - (uint32_t)p;
            uint32_t cdna = 0u;

            if (duckvep_project_genomic_to_cdna(transcripts, exons, tx_idx,
                                                g, &cdna, NULL)) {
                within_cdna = (uint8_t)(cdna <= project_within_cdna_length(
                                                    transcripts, exons, tx_idx));
                break;
            }
        }
        if (cds_s != 0u && !within_cds) {
            uint32_t clo = lo > cds_s ? lo : cds_s;
            uint32_t chi = hi < cds_e ? hi : cds_e;

            for (p = clo; clo <= chi && p <= (uint64_t)chi; p++) {
                uint32_t cdna = 0u;

                if (duckvep_project_genomic_to_cdna(transcripts, exons, tx_idx,
                                                    (uint32_t)p, &cdna, NULL)) {
                    within_cds = 1u;
                    break;
                }
            }
        }
    }
    if (within_cdna_out != NULL) *within_cdna_out = within_cdna;
    if (within_cds_out != NULL) *within_cds_out = within_cds;
}

int duckvep_project_genomic_in_cdna_gap(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    uint32_t                          genomic_pos) {
    size_t off;
    size_t cnt;
    size_t e;
    uint32_t cdna = 0u;

    if (!duckvep_transcript_has_cdna_edits(transcripts, tx_idx) ||
        !valid_tx_exon_slice(transcripts, exons, tx_idx, &off, &cnt) ||
        duckvep_project_genomic_to_cdna(transcripts, exons, tx_idx,
                                        genomic_pos, &cdna, NULL)) {
        return 0;
    }
    for (e = 0u; e < cnt; e++) {
        if (exons->start1[off + e] <= genomic_pos &&
            genomic_pos <= exons->end1[off + e]) {
            return 1;
        }
    }
    return 0;
}

int32_t duckvep_project_hgvs_misalignment(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    size_t                            tx_idx,
    const duckvep_event_t            *event) {
    size_t first;
    size_t last;
    size_t i;
    uint32_t cdna_start = 0u;
    uint32_t cdna_end = 0u;
    int64_t offset = 0;

    if (event == NULL || transcripts->flags == NULL ||
        transcripts->cdna_edit_misalignment == NULL ||
        (transcripts->flags[tx_idx] & DUCKVEP_TX_HGVS_RNA_MISALIGNMENT) == 0u ||
        !tx_cdna_edit_slice(transcripts, tx_idx, &first, &last)) {
        return 0;
    }
    /* TranscriptVariation::cdna_start: the first mapper item of the unshifted
     * feature, undefined (0) when it is a Gap. */
    if (event->feature_end1 != UINT32_MAX &&
        event->feature_start1 == event->feature_end1 + 1u) {
        if (!project_mapper_insert_cdna_bounds(transcripts, exons, tx_idx,
                                               event, &cdna_start, &cdna_end)) {
            cdna_start = 0u;
        }
    } else if (!duckvep_project_genomic_to_cdna(
                   transcripts, exons, tx_idx,
                   transcripts->strand[tx_idx] > 0 ? event->feature_start1
                                                   : event->feature_end1,
                   &cdna_start, NULL)) {
        cdna_start = 0u;
    }
    for (i = first; i < last; i++) {
        if (cdna_start >= transcripts->cdna_edit_start1[i])
            offset += transcripts->cdna_edit_misalignment[i];
    }
    return offset >= INT32_MIN && offset <= INT32_MAX ? (int32_t)offset : 0;
}

/* A transcript sequence indexed by edited cDNA positions. With `vep_spliced`
 * it is the one TranscriptVariation::_get_ref_allele reads: the edited cDNA,
 * or the unedited cDNA when VEP's spliced_seq is unedited
 * (DUCKVEP_TX_RNA_EDIT_UNEDITED_SPLICED_SEQ). Without it, the edited cDNA
 * the stored CDS is cut from. */
static int project_spliced_seq(const duckvep_transcript_model_t *transcripts,
                               const duckvep_sequence_pool_t *sequences,
                               size_t tx_idx,
                               int vep_spliced,
                               const uint8_t **bytes_out,
                               uint32_t *length_out) {
    const uint8_t *bytes = sequences->edited_cdna_bytes;
    size_t bytes_len = sequences->edited_cdna_bytes_len;
    const uint64_t *offsets = sequences->edited_cdna_offset;
    const uint32_t *lengths = sequences->edited_cdna_length;
    uint64_t offset;
    uint32_t length;

    if (vep_spliced &&
        (transcripts->flags[tx_idx] & DUCKVEP_TX_RNA_EDIT_UNEDITED_SPLICED_SEQ) &&
        duckvep_compat_enabled(DUCKVEP_COMPAT_VEP_116,
            DUCKVEP_COMPAT_RNA_EDIT_UNEDITED_SPLICED_SEQ)) {
        bytes = sequences->cdna_bytes;
        bytes_len = sequences->cdna_bytes_len;
        offsets = sequences->cdna_offset;
        lengths = sequences->cdna_length;
    }
    if (bytes == NULL || offsets == NULL || lengths == NULL ||
        tx_idx >= sequences->transcript_count)
        return 0;
    length = lengths[tx_idx];
    offset = offsets[tx_idx];
    if (length == 0u || offset > bytes_len || length > bytes_len - offset)
        return 0;
    *bytes_out = bytes + offset;
    *length_out = length;
    return 1;
}

int duckvep_project_transcript_ref(const duckvep_transcript_model_t *transcripts,
                                   const duckvep_exon_model_t *exons,
                                   const duckvep_sequence_pool_t *sequences,
                                   size_t tx_idx,
                                   uint32_t feature_start1,
                                   uint32_t feature_end1,
                                   const uint8_t **ref_out,
                                   uint16_t *ref_length_out) {
    uint32_t first_cdna, last_cdna, first_exon, last_exon, low, high;
    uint32_t raw_low, raw_high, length;
    uint64_t span, edited_span;
    const uint8_t *spliced;
    size_t i, crossed = 0u;

    if (ref_out == NULL || ref_length_out == NULL) return 0;
    *ref_out = NULL;
    *ref_length_out = 0u;
    if (transcripts == NULL || exons == NULL || sequences == NULL ||
        tx_idx >= transcripts->transcript_count || transcripts->flags == NULL ||
        !(transcripts->flags[tx_idx] & DUCKVEP_TX_RNA_EDIT) ||
        !duckvep_compat_enabled(DUCKVEP_COMPAT_VEP_116,
            DUCKVEP_COMPAT_HGVS_RNA_EDIT_TRANSCRIPT_REF) ||
        feature_start1 == 0u || feature_start1 > feature_end1 ||
        !project_spliced_seq(transcripts, sequences, tx_idx, 1, &spliced, &length))
        return 0;
    span = (uint64_t)feature_end1 - feature_start1 + 1u;
    if (!duckvep_project_genomic_to_cdna(transcripts, exons, tx_idx,
            feature_start1, &first_cdna, &first_exon) ||
        !duckvep_project_genomic_to_cdna(transcripts, exons, tx_idx,
            feature_end1, &last_cdna, &last_exon) ||
        first_exon != last_exon)
        return 0;
    low = first_cdna < last_cdna ? first_cdna : last_cdna;
    high = first_cdna < last_cdna ? last_cdna : first_cdna;
    if (low == 0u || high > length) return 0;
    edited_span = (uint64_t)high - low + 1u;
    if (edited_span > UINT16_MAX || edited_span < span ||
        !duckvep_project_edited_to_raw_cdna(transcripts, tx_idx, low, &raw_low) ||
        !duckvep_project_edited_to_raw_cdna(transcripts, tx_idx, high, &raw_high))
        return 0;
    if (transcripts->cdna_edit_offset != NULL &&
        transcripts->cdna_edit_start1 != NULL &&
        transcripts->cdna_edit_delta != NULL) {
        for (i = transcripts->cdna_edit_offset[tx_idx];
             i < transcripts->cdna_edit_offset[tx_idx + 1u] &&
             i < transcripts->cdna_edit_count; i++) {
            uint32_t start = transcripts->cdna_edit_start1[i];
            if (start <= raw_low || start > raw_high) continue;
            if (transcripts->cdna_edit_delta[i] < 0) return 0;
            crossed++;
        }
    }
    if (crossed > 1u || (crossed == 0u) != (edited_span == span)) return 0;
    *ref_out = spliced + (low - 1u);
    *ref_length_out = (uint16_t)edited_span;
    return 1;
}

int duckvep_project_transcript_anchor_base(
    const duckvep_transcript_model_t *transcripts,
    const duckvep_exon_model_t       *exons,
    const duckvep_sequence_pool_t    *sequences,
    size_t                            tx_idx,
    uint32_t                          genomic_pos1,
    uint8_t                          *base) {
    const uint8_t *edited;
    uint32_t length, cdna;
    char edited_base;

    if (transcripts == NULL || exons == NULL || sequences == NULL ||
        base == NULL || genomic_pos1 == 0u ||
        tx_idx >= transcripts->transcript_count || transcripts->flags == NULL ||
        !(transcripts->flags[tx_idx] & DUCKVEP_TX_RNA_EDIT) ||
        !duckvep_compat_enabled(DUCKVEP_COMPAT_VEP_116,
            DUCKVEP_COMPAT_HGVS_RNA_EDIT_TRANSCRIPT_REF) ||
        !project_spliced_seq(transcripts, sequences, tx_idx, 0, &edited, &length) ||
        !duckvep_project_genomic_to_cdna(transcripts, exons, tx_idx,
            genomic_pos1, &cdna, NULL) ||
        cdna == 0u || cdna > length)
        return 0;
    edited_base = duckvep_dna_normalize((char)edited[cdna - 1u], 0);
    if (edited_base == '\0') return 0;
    if (transcripts->strand[tx_idx] < 0)
        edited_base = duckvep_dna_complement(edited_base);
    if ((uint8_t)edited_base == (uint8_t)duckvep_dna_normalize((char)*base, 0))
        return 0;
    *base = (uint8_t)edited_base;
    return 1;
}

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
    duckvep_transcript_allele_view_t *view) {
    const uint8_t *spliced, *edited;
    uint64_t ref_off, alt_off;
    uint32_t length, edited_length, pos1;
    uint16_t ref_len, alt_len, i;
    uint8_t kind;
    int changed = 0;
    int reverse;

    if (view == NULL) return 0;
    memset(view, 0, sizeof *view);
    if (transcripts == NULL || exons == NULL || sequences == NULL ||
        variants == NULL || bytes == NULL ||
        tx_idx >= transcripts->transcript_count || transcripts->flags == NULL ||
        !(transcripts->flags[tx_idx] & DUCKVEP_TX_RNA_EDIT) ||
        !duckvep_compat_enabled(DUCKVEP_COMPAT_VEP_116,
            DUCKVEP_COMPAT_HGVS_RNA_EDIT_TRANSCRIPT_REF) ||
        !project_spliced_seq(transcripts, sequences, tx_idx, 1, &spliced, &length) ||
        !project_spliced_seq(transcripts, sequences, tx_idx, 0, &edited, &edited_length) ||
        variant_idx >= variants->count || variants->variant_kind == NULL ||
        variants->allele_bytes == NULL)
        return 0;
    kind = variants->variant_kind[variant_idx];
    if (kind != (uint8_t)DUCKVEP_KIND_SNV && kind != (uint8_t)DUCKVEP_KIND_INS &&
        kind != (uint8_t)DUCKVEP_KIND_DEL && kind != (uint8_t)DUCKVEP_KIND_INDEL &&
        kind != (uint8_t)DUCKVEP_KIND_MNV)
        return 0;
    ref_off = variants->ref_offset[variant_idx];
    alt_off = variants->alt_offset[variant_idx];
    ref_len = variants->ref_length[variant_idx];
    alt_len = variants->alt_length[variant_idx];
    pos1 = variants->pos1[variant_idx];
    if (ref_len == 0u || pos1 == 0u ||
        (uint64_t)pos1 + ref_len - 1u > UINT32_MAX ||
        ref_off > variants->allele_bytes_len ||
        ref_len > variants->allele_bytes_len - ref_off ||
        alt_off > variants->allele_bytes_len ||
        alt_len > variants->allele_bytes_len - alt_off ||
        (size_t)ref_len + alt_len > bytes_cap)
        return 0;
    reverse = transcripts->strand[tx_idx] < 0;
    memcpy(bytes, variants->allele_bytes + ref_off, ref_len);
    memcpy(bytes + ref_len, variants->allele_bytes + alt_off, alt_len);
    for (i = 0u; i < ref_len; i++) {
        uint32_t cdna;
        char base, uploaded;

        uint32_t genomic = pos1 + i;
        int feature = event != NULL && !event->interbase &&
            genomic >= event->feature_start1 && genomic <= event->feature_end1;

        if (!duckvep_project_genomic_to_cdna(transcripts, exons, tx_idx,
                genomic, &cdna, NULL) ||
            cdna == 0u || cdna > (feature ? length : edited_length))
            continue;
        base = duckvep_dna_normalize(
            (char)(feature ? spliced : edited)[cdna - 1u], 0);
        uploaded = duckvep_dna_normalize((char)bytes[i], 0);
        if (base == '\0' || uploaded == '\0') continue;
        if (reverse) base = duckvep_dna_complement(base);
        if (feature && i < 512u)
            view->spliced_mask[i / 64u] |= UINT64_C(1) << (i % 64u);
        if (base == uploaded) continue;
        bytes[i] = (uint8_t)base;
        changed = 1;
    }

    view->chrom_id = variants->chrom_id[variant_idx];
    view->pos1 = pos1;
    view->end1 = variants->end1[variant_idx];
    view->mate_chrom_id = variants->mate_chrom_id != NULL
        ? variants->mate_chrom_id[variant_idx] : 0u;
    view->mate_pos1 = variants->mate_pos1 != NULL
        ? variants->mate_pos1[variant_idx] : 0u;
    view->ref_offset = 0u;
    view->ref_length = ref_len;
    view->alt_offset = ref_len;
    view->alt_length = alt_len;
    view->variant_kind = kind;
    view->sv_type = variants->sv_type != NULL ? variants->sv_type[variant_idx] : 0u;
    view->copy_change = variants->copy_change != NULL
        ? variants->copy_change[variant_idx] : 0u;
    view->batch.chrom_id = &view->chrom_id;
    view->batch.pos1 = &view->pos1;
    view->batch.end1 = &view->end1;
    view->batch.mate_chrom_id = variants->mate_chrom_id != NULL
        ? &view->mate_chrom_id : NULL;
    view->batch.mate_pos1 = variants->mate_pos1 != NULL ? &view->mate_pos1 : NULL;
    view->batch.ref_offset = &view->ref_offset;
    view->batch.ref_length = &view->ref_length;
    view->batch.alt_offset = &view->alt_offset;
    view->batch.alt_length = &view->alt_length;
    view->batch.allele_bytes = bytes;
    view->batch.allele_bytes_len = (size_t)ref_len + alt_len;
    view->batch.variant_kind = &view->variant_kind;
    view->batch.sv_type = variants->sv_type != NULL ? &view->sv_type : NULL;
    view->batch.copy_change = variants->copy_change != NULL
        ? &view->copy_change : NULL;
    view->batch.count = 1u;
    return changed;
}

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
    duckvep_sequence_pool_t                *pool_out) {
    const uint8_t *stored;
    uint64_t offset;
    uint32_t length;
    uint16_t i;
    int changed = 0;
    int reverse;

    if (transcripts == NULL || exons == NULL || sequences == NULL ||
        event == NULL || event->interbase ||
        event->feature_start1 == 0u || event->feature_start1 > event->feature_end1 ||
        view == NULL || cds == NULL || cds_offset == NULL ||
        cds_length == NULL || pool_out == NULL ||
        tx_idx >= transcripts->transcript_count ||
        !(transcripts->flags[tx_idx] & DUCKVEP_TX_RNA_EDIT_UNEDITED_SPLICED_SEQ) ||
        !duckvep_compat_enabled(DUCKVEP_COMPAT_VEP_116,
            DUCKVEP_COMPAT_RNA_EDIT_UNEDITED_SPLICED_SEQ) ||
        view->batch.count != 1u || view->batch.allele_bytes == NULL ||
        sequences->cds_bytes == NULL || sequences->cds_offset == NULL ||
        sequences->cds_length == NULL || tx_idx >= sequences->transcript_count)
        return 0;
    offset = sequences->cds_offset[tx_idx];
    length = sequences->cds_length[tx_idx];
    if (length == 0u || length > cds_cap ||
        offset > sequences->cds_bytes_len ||
        length > sequences->cds_bytes_len - offset ||
        (size_t)view->ref_length > view->batch.allele_bytes_len)
        return 0;
    stored = sequences->cds_bytes + offset;
    reverse = transcripts->strand[tx_idx] < 0;
    memcpy(cds, stored, length);
    for (i = 0u; i < view->ref_length; i++) {
        duckvep_coding_projection_t coding;
        uint32_t genomic = view->pos1 + i;
        char base;

        if (i >= 512u ||
            !(view->spliced_mask[i / 64u] & (UINT64_C(1) << (i % 64u))) ||
            !duckvep_project_coding_base(transcripts, exons, tx_idx,
                genomic, &coding) ||
            coding.cds_pos == 0u || coding.cds_pos > length)
            continue;
        base = duckvep_dna_normalize((char)view->batch.allele_bytes[i], 0);
        if (base == '\0') continue;
        if (reverse) base = duckvep_dna_complement(base);
        if (duckvep_dna_normalize((char)cds[coding.cds_pos - 1u], 0) == base)
            continue;
        cds[coding.cds_pos - 1u] = (uint8_t)base;
        changed = 1;
    }
    if (!changed) return 0;
    *pool_out = *sequences;
    cds_offset[tx_idx] = 0u;
    cds_length[tx_idx] = length;
    pool_out->cds_bytes = cds;
    pool_out->cds_bytes_len = length;
    pool_out->cds_offset = cds_offset;
    pool_out->cds_length = cds_length;
    pool_out->first_stop_position1 = NULL;
    return 1;
}
