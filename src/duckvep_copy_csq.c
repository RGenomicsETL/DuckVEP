#include "duckdb_extension.h"
#include "htslib/bgzf.h"
#include "htslib/hts.h"
#include "htslib/kstring.h"
#include "htslib/vcf.h"

#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <windows.h>
#else
#include <pthread.h>
#endif

DUCKDB_EXTENSION_EXTERN

typedef enum {
    DUCKVEP_CSQ_COMP_AUTO = 0,
    DUCKVEP_CSQ_COMP_BGZF = 1,
    DUCKVEP_CSQ_COMP_UNCOMPRESSED = 2
} duckvep_csq_compression_t;

typedef struct {
    idx_t col_count;
    duckdb_type col_types[9];
    char *header_vcf;
    char *csq_tag;
    char *csq_format;
    duckvep_csq_compression_t compression;
} duckvep_csq_bind_t;

typedef struct {
    BGZF *fp;
    bool finalized;
#ifdef _WIN32
    CRITICAL_SECTION lock;
#else
    pthread_mutex_t lock;
#endif
} duckvep_csq_global_t;

static char *csq_strdup(const char *s) {
    if (!s) return NULL;
    size_t n = strlen(s);
    char *out = (char *)malloc(n + 1);
    if (!out) return NULL;
    memcpy(out, s, n + 1);
    return out;
}

static int csq_strcasecmp(const char *a, const char *b) {
    while (*a && *b) {
        int ca = tolower((unsigned char)*a);
        int cb = tolower((unsigned char)*b);
        if (ca != cb) return ca - cb;
        a++;
        b++;
    }
    return tolower((unsigned char)*a) - tolower((unsigned char)*b);
}

static bool csq_ends_with_ci(const char *s, const char *suffix) {
    size_t sl = strlen(s);
    size_t fl = strlen(suffix);
    if (fl > sl) return false;
    return csq_strcasecmp(s + sl - fl, suffix) == 0;
}

static bool csq_is_int_type(duckdb_type t) {
    return t == DUCKDB_TYPE_INTEGER || t == DUCKDB_TYPE_BIGINT ||
           t == DUCKDB_TYPE_UINTEGER || t == DUCKDB_TYPE_UBIGINT;
}

static bool csq_is_qual_type(duckdb_type t) {
    return t == DUCKDB_TYPE_VARCHAR || t == DUCKDB_TYPE_DOUBLE ||
           t == DUCKDB_TYPE_FLOAT || csq_is_int_type(t);
}

static bool csq_check_external_access(duckdb_client_context ctx) {
    if (!ctx) return true;
    duckdb_config_option_scope scope = DUCKDB_CONFIG_OPTION_SCOPE_INVALID;
    duckdb_value val = duckdb_client_context_get_config_option(ctx, "enable_external_access", &scope);
    if (!val) return true;
    bool allowed = duckdb_get_bool(val);
    duckdb_destroy_value(&val);
    return allowed;
}

static void csq_bind_destroy(void *data) {
    duckvep_csq_bind_t *b = (duckvep_csq_bind_t *)data;
    if (!b) return;
    free(b->header_vcf);
    free(b->csq_tag);
    free(b->csq_format);
    free(b);
}

static void csq_global_destroy(void *data) {
    duckvep_csq_global_t *g = (duckvep_csq_global_t *)data;
    if (!g) return;
    if (g->fp) {
        bgzf_close(g->fp);
        g->fp = NULL;
    }
#ifdef _WIN32
    DeleteCriticalSection(&g->lock);
#else
    pthread_mutex_destroy(&g->lock);
#endif
    free(g);
}

static bool csq_extract_string_option(duckdb_value val, char **out, char *err, size_t err_cap) {
    if (!val || duckdb_is_null_value(val)) {
        *out = NULL;
        return true;
    }
    duckdb_logical_type lt = duckdb_get_value_type(val);
    duckdb_type tid = duckdb_get_type_id(lt);
    duckdb_value target = val;
    bool owned = false;
    if (tid == DUCKDB_TYPE_LIST) {
        idx_t sz = duckdb_get_list_size(val);
        if (sz != 1) {
            snprintf(err, err_cap, "COPY FORMAT csq: option expects a single string value");
            return false;
        }
        target = duckdb_get_list_child(val, 0);
        owned = true;
        lt = duckdb_get_value_type(target);
        tid = duckdb_get_type_id(lt);
    }
    if (tid != DUCKDB_TYPE_VARCHAR) {
        if (owned) duckdb_destroy_value(&target);
        snprintf(err, err_cap, "COPY FORMAT csq: option value must be VARCHAR");
        return false;
    }
    char *s = duckdb_get_varchar(target);
    if (owned) duckdb_destroy_value(&target);
    if (!s) {
        snprintf(err, err_cap, "COPY FORMAT csq: out of memory reading option");
        return false;
    }
    char *copy = csq_strdup(s);
    duckdb_free(s);
    if (!copy) {
        snprintf(err, err_cap, "COPY FORMAT csq: out of memory copying option");
        return false;
    }
    free(*out);
    *out = copy;
    return true;
}

static void duckvep_copy_csq_bind(duckdb_copy_function_bind_info info) {
    duckdb_client_context ctx = duckdb_copy_function_bind_get_client_context(info);
    bool allowed = csq_check_external_access(ctx);
    if (ctx) duckdb_destroy_client_context(&ctx);
    if (!allowed) {
        duckdb_copy_function_bind_set_error(
            info, "COPY FORMAT csq: external access is disabled (enable_external_access = false)");
        return;
    }

    idx_t ncols = duckdb_copy_function_bind_get_column_count(info);
    if (ncols != 5 && ncols != 8 && ncols != 9) {
        duckdb_copy_function_bind_set_error(
            info,
            "COPY FORMAT csq requires 5 columns (chrom, pos, ref, alt, csq), "
            "8 columns (chrom, pos, id, ref, alt, qual, filter, csq), or "
            "9 columns (chrom, pos, id, ref, alt, qual, filter, info, csq)");
        return;
    }

    duckvep_csq_bind_t *bind = (duckvep_csq_bind_t *)calloc(1, sizeof(*bind));
    if (!bind) {
        duckdb_copy_function_bind_set_error(info, "COPY FORMAT csq: out of memory");
        return;
    }
    bind->col_count = ncols;
    bind->csq_tag = csq_strdup("CSQ");
    bind->csq_format = csq_strdup("Consequence|IMPACT|HGVSc|HGVSp");
    bind->compression = DUCKVEP_CSQ_COMP_AUTO;
    if (!bind->csq_tag || !bind->csq_format) {
        csq_bind_destroy(bind);
        duckdb_copy_function_bind_set_error(info, "COPY FORMAT csq: out of memory");
        return;
    }

    for (idx_t i = 0; i < ncols; i++) {
        duckdb_logical_type lt = duckdb_copy_function_bind_get_column_type(info, i);
        bind->col_types[i] = duckdb_get_type_id(lt);
        duckdb_destroy_logical_type(&lt);
    }

    bool types_ok = false;
    if (ncols == 5) {
        types_ok = bind->col_types[0] == DUCKDB_TYPE_VARCHAR &&
                   csq_is_int_type(bind->col_types[1]) &&
                   bind->col_types[2] == DUCKDB_TYPE_VARCHAR &&
                   bind->col_types[3] == DUCKDB_TYPE_VARCHAR &&
                   bind->col_types[4] == DUCKDB_TYPE_VARCHAR;
    } else if (ncols == 8) {
        types_ok = bind->col_types[0] == DUCKDB_TYPE_VARCHAR &&
                   csq_is_int_type(bind->col_types[1]) &&
                   bind->col_types[2] == DUCKDB_TYPE_VARCHAR &&
                   bind->col_types[3] == DUCKDB_TYPE_VARCHAR &&
                   bind->col_types[4] == DUCKDB_TYPE_VARCHAR &&
                   csq_is_qual_type(bind->col_types[5]) &&
                   bind->col_types[6] == DUCKDB_TYPE_VARCHAR &&
                   bind->col_types[7] == DUCKDB_TYPE_VARCHAR;
    } else {
        types_ok = bind->col_types[0] == DUCKDB_TYPE_VARCHAR &&
                   csq_is_int_type(bind->col_types[1]) &&
                   bind->col_types[2] == DUCKDB_TYPE_VARCHAR &&
                   bind->col_types[3] == DUCKDB_TYPE_VARCHAR &&
                   bind->col_types[4] == DUCKDB_TYPE_VARCHAR &&
                   csq_is_qual_type(bind->col_types[5]) &&
                   bind->col_types[6] == DUCKDB_TYPE_VARCHAR &&
                   bind->col_types[7] == DUCKDB_TYPE_VARCHAR &&
                   bind->col_types[8] == DUCKDB_TYPE_VARCHAR;
    }
    if (!types_ok) {
        csq_bind_destroy(bind);
        duckdb_copy_function_bind_set_error(
            info,
            "COPY FORMAT csq: column types must be VARCHAR for text fields, integer for pos, "
            "and VARCHAR/numeric for qual");
        return;
    }

    duckdb_value opts = duckdb_copy_function_bind_get_options(info);
    if (opts && !duckdb_is_null_value(opts)) {
        duckdb_logical_type lt = duckdb_get_value_type(opts);
        if (duckdb_get_type_id(lt) == DUCKDB_TYPE_STRUCT) {
            idx_t nopts = duckdb_struct_type_child_count(lt);
            for (idx_t i = 0; i < nopts; i++) {
                char *key = duckdb_struct_type_child_name(lt, i);
                duckdb_value val = duckdb_get_struct_child(opts, i);
                char err[256] = {0};
                bool ok = true;
                if (key && csq_strcasecmp(key, "header_vcf") == 0) {
                    ok = csq_extract_string_option(val, &bind->header_vcf, err, sizeof(err));
                } else if (key && csq_strcasecmp(key, "csq_tag") == 0) {
                    ok = csq_extract_string_option(val, &bind->csq_tag, err, sizeof(err));
                    if (ok && (!bind->csq_tag || bind->csq_tag[0] == '\0')) {
                        snprintf(err, sizeof(err), "COPY FORMAT csq: csq_tag cannot be empty");
                        ok = false;
                    }
                } else if (key && csq_strcasecmp(key, "csq_format") == 0) {
                    ok = csq_extract_string_option(val, &bind->csq_format, err, sizeof(err));
                } else if (key && csq_strcasecmp(key, "compression") == 0) {
                    char *comp = NULL;
                    ok = csq_extract_string_option(val, &comp, err, sizeof(err));
                    if (ok && comp) {
                        if (csq_strcasecmp(comp, "auto") == 0) {
                            bind->compression = DUCKVEP_CSQ_COMP_AUTO;
                        } else if (csq_strcasecmp(comp, "bgzf") == 0 || csq_strcasecmp(comp, "gzip") == 0) {
                            bind->compression = DUCKVEP_CSQ_COMP_BGZF;
                        } else if (csq_strcasecmp(comp, "uncompressed") == 0 || csq_strcasecmp(comp, "none") == 0) {
                            bind->compression = DUCKVEP_CSQ_COMP_UNCOMPRESSED;
                        } else {
                            snprintf(err, sizeof(err),
                                     "COPY FORMAT csq: unsupported compression '%s' (use auto, bgzf, or uncompressed)",
                                     comp);
                            ok = false;
                        }
                    }
                    free(comp);
                } else if (key) {
                    snprintf(err, sizeof(err),
                             "COPY FORMAT csq: unknown option '%s' (supported: header_vcf, csq_tag, csq_format, compression)",
                             key);
                    ok = false;
                }
                if (key) duckdb_free(key);
                if (val) duckdb_destroy_value(&val);
                if (!ok) {
                    duckdb_destroy_value(&opts);
                    csq_bind_destroy(bind);
                    duckdb_copy_function_bind_set_error(info, err);
                    return;
                }
            }
        }
    }
    if (opts) duckdb_destroy_value(&opts);

    duckdb_copy_function_bind_set_bind_data(info, bind, csq_bind_destroy);
}

static bool csq_write_all(BGZF *fp, const char *buf, size_t len) {
    if (len == 0) return true;
    ssize_t written = bgzf_write(fp, buf, len);
    return written == (ssize_t)len;
}

static bool csq_write_header(BGZF *fp, const duckvep_csq_bind_t *bind, char *err, size_t err_cap) {
    kstring_t info_line = {0, 0, NULL};
    ksprintf(&info_line,
             "##INFO=<ID=%s,Number=.,Type=String,Description=\"Consequence annotations from DuckVEP. Format: %s\">\n",
             bind->csq_tag, bind->csq_format ? bind->csq_format : "");

    if (bind->header_vcf && bind->header_vcf[0] != '\0') {
        htsFile *in = hts_open(bind->header_vcf, "r");
        if (!in) {
            free(info_line.s);
            snprintf(err, err_cap, "COPY FORMAT csq: cannot open header_vcf '%s'", bind->header_vcf);
            return false;
        }
        bcf_hdr_t *hdr = bcf_hdr_read(in);
        hts_close(in);
        if (!hdr) {
            free(info_line.s);
            snprintf(err, err_cap, "COPY FORMAT csq: cannot read VCF/BCF header from '%s'", bind->header_vcf);
            return false;
        }
        kstring_t htxt = {0, 0, NULL};
        if (bcf_hdr_format(hdr, 0, &htxt) != 0) {
            bcf_hdr_destroy(hdr);
            free(htxt.s);
            free(info_line.s);
            snprintf(err, err_cap, "COPY FORMAT csq: cannot format VCF header");
            return false;
        }
        bcf_hdr_destroy(hdr);

        /* Split before final #CHROM line so the CSQ ##INFO header precedes #CHROM. */
        const char *chrom_hdr = NULL;
        const char *p = htxt.s;
        while (p && *p) {
            if (strncmp(p, "#CHROM\t", 7) == 0) {
                chrom_hdr = p;
                break;
            }
            const char *nl = strchr(p, '\n');
            if (!nl) break;
            p = nl + 1;
        }

        bool ok = true;
        if (chrom_hdr) {
            size_t prefix_len = (size_t)(chrom_hdr - htxt.s);
            ok = csq_write_all(fp, htxt.s, prefix_len) &&
                 csq_write_all(fp, info_line.s, info_line.l) &&
                 csq_write_all(fp, chrom_hdr, htxt.l - prefix_len);
        } else {
            ok = csq_write_all(fp, htxt.s, htxt.l) &&
                 csq_write_all(fp, info_line.s, info_line.l) &&
                 csq_write_all(fp, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n", 45);
        }
        free(htxt.s);
        free(info_line.s);
        if (!ok) {
            snprintf(err, err_cap, "COPY FORMAT csq: failed writing VCF header");
            return false;
        }
        return true;
    }

    const char *minimal_start = "##fileformat=VCFv4.2\n";
    const char *minimal_end = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    bool ok = csq_write_all(fp, minimal_start, strlen(minimal_start)) &&
              csq_write_all(fp, info_line.s, info_line.l) &&
              csq_write_all(fp, minimal_end, strlen(minimal_end));
    free(info_line.s);
    if (!ok) {
        snprintf(err, err_cap, "COPY FORMAT csq: failed writing VCF header");
        return false;
    }
    return true;
}

static void duckvep_copy_csq_global_init(duckdb_copy_function_global_init_info info) {
    const duckvep_csq_bind_t *bind =
        (const duckvep_csq_bind_t *)duckdb_copy_function_global_init_get_bind_data(info);
    const char *path = duckdb_copy_function_global_init_get_file_path(info);
    if (!path || path[0] == '\0') {
        duckdb_copy_function_global_init_set_error(info, "COPY FORMAT csq: output path is empty");
        return;
    }

    bool use_bgzf = false;
    if (bind->compression == DUCKVEP_CSQ_COMP_BGZF) {
        use_bgzf = true;
    } else if (bind->compression == DUCKVEP_CSQ_COMP_UNCOMPRESSED) {
        use_bgzf = false;
    } else {
        use_bgzf = csq_ends_with_ci(path, ".gz") || csq_ends_with_ci(path, ".bgz");
    }

    BGZF *fp = bgzf_open(path, use_bgzf ? "w" : "wu");
    if (!fp) {
        char msg[512];
        snprintf(msg, sizeof(msg), "COPY FORMAT csq: cannot open '%s' for writing: %s", path, strerror(errno));
        duckdb_copy_function_global_init_set_error(info, msg);
        return;
    }

    char err[256] = {0};
    if (!csq_write_header(fp, bind, err, sizeof(err))) {
        bgzf_close(fp);
        duckdb_copy_function_global_init_set_error(info, err);
        return;
    }

    duckvep_csq_global_t *g = (duckvep_csq_global_t *)calloc(1, sizeof(*g));
    if (!g) {
        bgzf_close(fp);
        duckdb_copy_function_global_init_set_error(info, "COPY FORMAT csq: out of memory");
        return;
    }
    g->fp = fp;
#ifdef _WIN32
    InitializeCriticalSection(&g->lock);
#else
    pthread_mutex_init(&g->lock, NULL);
#endif
    duckdb_copy_function_global_init_set_global_state(info, g, csq_global_destroy);
}

static bool csq_append_varchar(kstring_t *ks, duckdb_vector vec, idx_t row, const char *fallback) {
    uint64_t *val = duckdb_vector_get_validity(vec);
    if (val && !duckdb_validity_row_is_valid(val, row)) {
        return kputs(fallback, ks) >= 0;
    }
    duckdb_string_t *data = (duckdb_string_t *)duckdb_vector_get_data(vec);
    idx_t len = duckdb_string_t_length(data[row]);
    if (len == 0) {
        return kputs(fallback, ks) >= 0;
    }
    const char *ptr = duckdb_string_t_data(&data[row]);
    return kputsn(ptr, (size_t)len, ks) >= 0;
}

static bool csq_append_pos(kstring_t *ks, duckdb_vector vec, duckdb_type tid, idx_t row) {
    uint64_t *val = duckdb_vector_get_validity(vec);
    if (val && !duckdb_validity_row_is_valid(val, row)) {
        return kputs(".", ks) >= 0;
    }
    if (tid == DUCKDB_TYPE_INTEGER) {
        int32_t v = ((const int32_t *)duckdb_vector_get_data(vec))[row];
        return ksprintf(ks, "%" PRId32, v) >= 0;
    }
    if (tid == DUCKDB_TYPE_BIGINT) {
        int64_t v = ((const int64_t *)duckdb_vector_get_data(vec))[row];
        return ksprintf(ks, "%" PRId64, v) >= 0;
    }
    if (tid == DUCKDB_TYPE_UINTEGER) {
        uint32_t v = ((const uint32_t *)duckdb_vector_get_data(vec))[row];
        return ksprintf(ks, "%" PRIu32, v) >= 0;
    }
    uint64_t v = ((const uint64_t *)duckdb_vector_get_data(vec))[row];
    return ksprintf(ks, "%" PRIu64, v) >= 0;
}

static bool csq_append_qual(kstring_t *ks, duckdb_vector vec, duckdb_type tid, idx_t row) {
    uint64_t *val = duckdb_vector_get_validity(vec);
    if (val && !duckdb_validity_row_is_valid(val, row)) {
        return kputc('.', ks) >= 0;
    }
    if (tid == DUCKDB_TYPE_VARCHAR) {
        return csq_append_varchar(ks, vec, row, ".");
    }
    if (tid == DUCKDB_TYPE_DOUBLE) {
        double v = ((const double *)duckdb_vector_get_data(vec))[row];
        return ksprintf(ks, "%g", v) >= 0;
    }
    if (tid == DUCKDB_TYPE_FLOAT) {
        float v = ((const float *)duckdb_vector_get_data(vec))[row];
        return ksprintf(ks, "%g", (double)v) >= 0;
    }
    return csq_append_pos(ks, vec, tid, row);
}

static void duckvep_copy_csq_sink(duckdb_copy_function_sink_info info, duckdb_data_chunk input) {
    const duckvep_csq_bind_t *bind =
        (const duckvep_csq_bind_t *)duckdb_copy_function_sink_get_bind_data(info);
    duckvep_csq_global_t *g =
        (duckvep_csq_global_t *)duckdb_copy_function_sink_get_global_state(info);
    idx_t nrows = duckdb_data_chunk_get_size(input);
    if (nrows == 0) return;

    duckdb_vector vecs[9];
    for (idx_t c = 0; c < bind->col_count; c++) {
        vecs[c] = duckdb_data_chunk_get_vector(input, c);
    }

    kstring_t buf = {0, 0, NULL};
    for (idx_t r = 0; r < nrows; r++) {
        bool ok = true;
        if (bind->col_count == 5) {
            /* chrom, pos, ref, alt, csq */
            ok = csq_append_varchar(&buf, vecs[0], r, ".") && kputc('\t', &buf) >= 0 &&
                 csq_append_pos(&buf, vecs[1], bind->col_types[1], r) &&
                 kputs("\t.\t", &buf) >= 0 &&
                 csq_append_varchar(&buf, vecs[2], r, ".") && kputc('\t', &buf) >= 0 &&
                 csq_append_varchar(&buf, vecs[3], r, ".") &&
                 kputs("\t.\t.\t", &buf) >= 0;
            if (ok) {
                uint64_t *v_csq = duckdb_vector_get_validity(vecs[4]);
                duckdb_string_t *d_csq = (duckdb_string_t *)duckdb_vector_get_data(vecs[4]);
                bool has_csq = (!v_csq || duckdb_validity_row_is_valid(v_csq, r)) &&
                               duckdb_string_t_length(d_csq[r]) > 0;
                if (has_csq) {
                    ok = kputs(bind->csq_tag, &buf) >= 0 && kputc('=', &buf) >= 0 &&
                         kputsn(duckdb_string_t_data(&d_csq[r]),
                                (size_t)duckdb_string_t_length(d_csq[r]), &buf) >= 0;
                } else {
                    ok = kputc('.', &buf) >= 0;
                }
            }
            ok = ok && kputc('\n', &buf) >= 0;
        } else {
            /* 8: chrom, pos, id, ref, alt, qual, filter, csq
             * 9: chrom, pos, id, ref, alt, qual, filter, info, csq */
            idx_t csq_idx = bind->col_count - 1;
            ok = csq_append_varchar(&buf, vecs[0], r, ".") && kputc('\t', &buf) >= 0 &&
                 csq_append_pos(&buf, vecs[1], bind->col_types[1], r) && kputc('\t', &buf) >= 0 &&
                 csq_append_varchar(&buf, vecs[2], r, ".") && kputc('\t', &buf) >= 0 &&
                 csq_append_varchar(&buf, vecs[3], r, ".") && kputc('\t', &buf) >= 0 &&
                 csq_append_varchar(&buf, vecs[4], r, ".") && kputc('\t', &buf) >= 0 &&
                 csq_append_qual(&buf, vecs[5], bind->col_types[5], r) && kputc('\t', &buf) >= 0 &&
                 csq_append_varchar(&buf, vecs[6], r, ".") && kputc('\t', &buf) >= 0;
            if (ok) {
                bool has_info = false;
                if (bind->col_count == 9) {
                    uint64_t *v_info = duckdb_vector_get_validity(vecs[7]);
                    duckdb_string_t *d_info = (duckdb_string_t *)duckdb_vector_get_data(vecs[7]);
                    if ((!v_info || duckdb_validity_row_is_valid(v_info, r)) &&
                        duckdb_string_t_length(d_info[r]) > 0) {
                        const char *ip = duckdb_string_t_data(&d_info[r]);
                        idx_t il = duckdb_string_t_length(d_info[r]);
                        if (!(il == 1 && ip[0] == '.')) {
                            has_info = true;
                            ok = kputsn(ip, (size_t)il, &buf) >= 0;
                        }
                    }
                }
                uint64_t *v_csq = duckdb_vector_get_validity(vecs[csq_idx]);
                duckdb_string_t *d_csq = (duckdb_string_t *)duckdb_vector_get_data(vecs[csq_idx]);
                bool has_csq = (!v_csq || duckdb_validity_row_is_valid(v_csq, r)) &&
                               duckdb_string_t_length(d_csq[r]) > 0;
                if (ok && has_csq) {
                    if (has_info) ok = kputc(';', &buf) >= 0;
                    ok = ok && kputs(bind->csq_tag, &buf) >= 0 && kputc('=', &buf) >= 0 &&
                         kputsn(duckdb_string_t_data(&d_csq[r]),
                                (size_t)duckdb_string_t_length(d_csq[r]), &buf) >= 0;
                } else if (ok && !has_info) {
                    ok = kputc('.', &buf) >= 0;
                }
            }
            ok = ok && kputc('\n', &buf) >= 0;
        }
        if (!ok) {
            free(buf.s);
            duckdb_copy_function_sink_set_error(info, "COPY FORMAT csq: out of memory formatting VCF record");
            return;
        }
    }

#ifdef _WIN32
    EnterCriticalSection(&g->lock);
#else
    pthread_mutex_lock(&g->lock);
#endif
    bool written = csq_write_all(g->fp, buf.s, buf.l);
#ifdef _WIN32
    LeaveCriticalSection(&g->lock);
#else
    pthread_mutex_unlock(&g->lock);
#endif
    free(buf.s);
    if (!written) {
        duckdb_copy_function_sink_set_error(info, "COPY FORMAT csq: write failed");
    }
}

static void duckvep_copy_csq_finalize(duckdb_copy_function_finalize_info info) {
    duckvep_csq_global_t *g =
        (duckvep_csq_global_t *)duckdb_copy_function_finalize_get_global_state(info);
    if (!g || g->finalized) return;
    g->finalized = true;
    if (g->fp) {
        int rc = bgzf_close(g->fp);
        g->fp = NULL;
        if (rc != 0) {
            duckdb_copy_function_finalize_set_error(info, "COPY FORMAT csq: failed closing BGZF stream");
        }
    }
}

bool duckvep_register_copy_csq(duckdb_connection connection) {
    duckdb_copy_function fn = duckdb_create_copy_function();
    if (!fn) return false;
    duckdb_copy_function_set_name(fn, "csq");
    duckdb_copy_function_set_bind(fn, duckvep_copy_csq_bind);
    duckdb_copy_function_set_global_init(fn, duckvep_copy_csq_global_init);
    duckdb_copy_function_set_sink(fn, duckvep_copy_csq_sink);
    duckdb_copy_function_set_finalize(fn, duckvep_copy_csq_finalize);
    duckdb_state st = duckdb_register_copy_function(connection, fn);
    duckdb_destroy_copy_function(&fn);
    return st == DuckDBSuccess;
}
