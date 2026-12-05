/* The VEP cache transcript reader behind duckvep_vep_cache_transcripts.
 *
 * A VEP cache directory holds one subdirectory per sequence region and, in it, one gzip file per region window
 * (<start>-<end>.gz). Each file is a Perl Storable image, network order, of a hash { seq region name => [transcript,
 * ...] } where every transcript is a blessed Bio::EnsEMBL::Transcript hash as VEP serialised it: exons, translation,
 * attributes, the edited spliced and translateable sequences and the cDNA/genomic mapper in
 * _variation_effect_feature_cache.
 *
 * The decoder reads the whole decompressed file into one buffer and builds a tree whose strings point into the
 * buffer; all nodes come from one arena that is released before the next file. Every length is checked against the
 * bytes that remain, back-references against the objects decoded so far, nesting against a fixed depth, so hostile
 * input ends in an error. Opcodes outside the set VEP writes, native byte order and Sereal images are refused by
 * name.
 *
 * VEP stores a transcript in every window it overlaps. The reader yields the first copy in directory order (regions
 * by name, windows by start) and skips later copies with the same region, dbID and _source_cache, as VEP's
 * merge_features does by dbID; a later copy with other coordinates is an error. The selection follows
 * Bio::EnsEMBL::VEP::AnnotationType::Transcript::filter_transcript of VEP 116. */
#include "core/duckvep_core_vep_cache.h"
#include "kernel/src/duckvep_budget.h"

#include <htslib/bgzf.h>
#include <htslib/hts.h>

#include <dirent.h>
#include <errno.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#define VC "duckvep_vep_cache_transcripts: "
#define VC_MAX_DEPTH 256u
#define VC_MAX_CLASSES 4096u
#define VC_MAX_SOURCES 16u
#define VC_MAX_REGION_BYTES ((size_t)1 << 30)
#define VC_ARENA_CHUNK ((size_t)1 << 20)

/* ---- output schema ---------------------------------------------------------------------------------------- */

enum { ROOT_TX, ROOT_VFC, ROOT_TL, ROOT_SLICE, ROOT_CS, ROOT_COMPUTED, ROOT_ITEM };
enum { COMPUTED_SEQ_REGION, COMPUTED_REGION_FILE, COMPUTED_START_EXON, COMPUTED_END_EXON, COMPUTED_RANK };

typedef struct {
    const char *name;
    duckvep_vc_type_t type;
    uint8_t root;
    const char *key[2];   /* the hash path below the root; computed values use key[0] = NULL */
    uint8_t computed;
} vc_field_t;

typedef struct {
    const char *name;
    duckvep_vc_type_t type;
    uint8_t root;
    const char *key[3];
    uint8_t computed;
    bool single_entry;            /* the path ends at a hash of one entry whose value is the list */
    const vc_field_t *fields;
    unsigned field_count;
} vc_column_t;

static const vc_field_t exon_fields[] = {
    {"rank", DUCKVEP_VC_BIGINT, ROOT_COMPUTED, {NULL, NULL}, COMPUTED_RANK},
    {"stable_id", DUCKVEP_VC_VARCHAR, ROOT_ITEM, {"stable_id", NULL}, 0},
    {"exon_start", DUCKVEP_VC_BIGINT, ROOT_ITEM, {"start", NULL}, 0},
    {"exon_end", DUCKVEP_VC_BIGINT, ROOT_ITEM, {"end", NULL}, 0},
    {"strand", DUCKVEP_VC_BIGINT, ROOT_ITEM, {"strand", NULL}, 0},
    {"phase", DUCKVEP_VC_BIGINT, ROOT_ITEM, {"phase", NULL}, 0},
    {"end_phase", DUCKVEP_VC_BIGINT, ROOT_ITEM, {"end_phase", NULL}, 0},
};
static const vc_field_t pair_fields[] = {
    {"cdna_start", DUCKVEP_VC_BIGINT, ROOT_ITEM, {"from", "start"}, 0},
    {"cdna_end", DUCKVEP_VC_BIGINT, ROOT_ITEM, {"from", "end"}, 0},
    {"genomic_start", DUCKVEP_VC_BIGINT, ROOT_ITEM, {"to", "start"}, 0},
    {"genomic_end", DUCKVEP_VC_BIGINT, ROOT_ITEM, {"to", "end"}, 0},
    {"ori", DUCKVEP_VC_BIGINT, ROOT_ITEM, {"ori", NULL}, 0},
};
static const vc_field_t attribute_fields[] = {
    {"code", DUCKVEP_VC_VARCHAR, ROOT_ITEM, {"code", NULL}, 0},
    {"value", DUCKVEP_VC_VARCHAR, ROOT_ITEM, {"value", NULL}, 0},
};
static const vc_field_t edit_fields[] = {
    {"code", DUCKVEP_VC_VARCHAR, ROOT_ITEM, {"code", NULL}, 0},
    {"edit_start", DUCKVEP_VC_BIGINT, ROOT_ITEM, {"start", NULL}, 0},
    {"edit_end", DUCKVEP_VC_BIGINT, ROOT_ITEM, {"end", NULL}, 0},
    {"alt_seq", DUCKVEP_VC_VARCHAR, ROOT_ITEM, {"alt_seq", NULL}, 0},
};

#define VC_SCALAR(name, type, root, key) {name, type, root, {key, NULL, NULL}, 0, false, NULL, 0u}
#define VC_COMPUTED(name, type, which) {name, type, ROOT_COMPUTED, {NULL, NULL, NULL}, which, false, NULL, 0u}
#define VC_FIELDS(array) array, (unsigned)(sizeof(array) / sizeof(array[0]))

static const vc_column_t columns[] = {
    VC_COMPUTED("seq_region_name", DUCKVEP_VC_VARCHAR, COMPUTED_SEQ_REGION),
    VC_COMPUTED("region_file", DUCKVEP_VC_VARCHAR, COMPUTED_REGION_FILE),
    VC_SCALAR("seq_region_length", DUCKVEP_VC_BIGINT, ROOT_SLICE, "seq_region_length"),
    VC_SCALAR("circular", DUCKVEP_VC_BOOLEAN, ROOT_SLICE, "circular"),
    VC_SCALAR("coord_system_name", DUCKVEP_VC_VARCHAR, ROOT_CS, "name"),
    VC_SCALAR("coord_system_version", DUCKVEP_VC_VARCHAR, ROOT_CS, "version"),
    VC_SCALAR("coord_system_rank", DUCKVEP_VC_BIGINT, ROOT_CS, "rank"),
    VC_SCALAR("transcript_id", DUCKVEP_VC_BIGINT, ROOT_TX, "dbID"),
    VC_SCALAR("stable_id", DUCKVEP_VC_VARCHAR, ROOT_TX, "stable_id"),
    VC_SCALAR("version", DUCKVEP_VC_BIGINT, ROOT_TX, "version"),
    VC_SCALAR("transcript_start", DUCKVEP_VC_BIGINT, ROOT_TX, "start"),
    VC_SCALAR("transcript_end", DUCKVEP_VC_BIGINT, ROOT_TX, "end"),
    VC_SCALAR("strand", DUCKVEP_VC_BIGINT, ROOT_TX, "strand"),
    VC_SCALAR("biotype", DUCKVEP_VC_VARCHAR, ROOT_TX, "biotype"),
    VC_SCALAR("source", DUCKVEP_VC_VARCHAR, ROOT_TX, "source"),
    VC_SCALAR("source_cache", DUCKVEP_VC_VARCHAR, ROOT_TX, "_source_cache"),
    VC_SCALAR("is_canonical", DUCKVEP_VC_BOOLEAN, ROOT_TX, "is_canonical"),
    VC_SCALAR("gene_stable_id", DUCKVEP_VC_VARCHAR, ROOT_TX, "_gene_stable_id"),
    VC_SCALAR("gene_version", DUCKVEP_VC_BIGINT, ROOT_TX, "_gene_version"),
    VC_SCALAR("gene_symbol", DUCKVEP_VC_VARCHAR, ROOT_TX, "_gene_symbol"),
    VC_SCALAR("ccds", DUCKVEP_VC_VARCHAR, ROOT_TX, "_ccds"),
    VC_SCALAR("translation_id", DUCKVEP_VC_BIGINT, ROOT_TL, "dbID"),
    VC_SCALAR("translation_stable_id", DUCKVEP_VC_VARCHAR, ROOT_TL, "stable_id"),
    VC_SCALAR("translation_version", DUCKVEP_VC_BIGINT, ROOT_TL, "version"),
    VC_SCALAR("translation_start", DUCKVEP_VC_BIGINT, ROOT_TL, "start"),
    VC_SCALAR("translation_end", DUCKVEP_VC_BIGINT, ROOT_TL, "end"),
    VC_COMPUTED("translation_start_exon", DUCKVEP_VC_BIGINT, COMPUTED_START_EXON),
    VC_COMPUTED("translation_end_exon", DUCKVEP_VC_BIGINT, COMPUTED_END_EXON),
    VC_SCALAR("cdna_coding_start", DUCKVEP_VC_BIGINT, ROOT_TX, "cdna_coding_start"),
    VC_SCALAR("cdna_coding_end", DUCKVEP_VC_BIGINT, ROOT_TX, "cdna_coding_end"),
    VC_SCALAR("codon_table", DUCKVEP_VC_BIGINT, ROOT_VFC, "codon_table"),
    VC_SCALAR("bam_edit_status", DUCKVEP_VC_VARCHAR, ROOT_TX, "_bam_edit_status"),
    VC_SCALAR("spliced_seq", DUCKVEP_VC_VARCHAR, ROOT_VFC, "spliced_seq"),
    VC_SCALAR("translateable_seq", DUCKVEP_VC_VARCHAR, ROOT_VFC, "translateable_seq"),
    VC_SCALAR("peptide", DUCKVEP_VC_VARCHAR, ROOT_VFC, "peptide"),
    {"exons", DUCKVEP_VC_LIST, ROOT_TX, {"_trans_exon_array", NULL, NULL}, 0, false, VC_FIELDS(exon_fields)},
    {"mapper_pairs", DUCKVEP_VC_LIST, ROOT_VFC, {"mapper", "exon_coord_mapper", "_pair_cdna"}, 0, true,
     VC_FIELDS(pair_fields)},
    {"attributes", DUCKVEP_VC_LIST, ROOT_TX, {"attributes", NULL, NULL}, 0, false, VC_FIELDS(attribute_fields)},
    {"translation_edits", DUCKVEP_VC_LIST, ROOT_VFC, {"seq_edits", NULL, NULL}, 0, false, VC_FIELDS(edit_fields)},
};
#define VC_COLUMNS ((unsigned)(sizeof(columns) / sizeof(columns[0])))

unsigned duckvep_vc_column_count(void) { return VC_COLUMNS; }
const char *duckvep_vc_column_name(unsigned c) { return c < VC_COLUMNS ? columns[c].name : NULL; }
duckvep_vc_type_t duckvep_vc_column_type(unsigned c) { return c < VC_COLUMNS ? columns[c].type : DUCKVEP_VC_VARCHAR; }
unsigned duckvep_vc_field_count(unsigned c) { return c < VC_COLUMNS ? columns[c].field_count : 0u; }
const char *duckvep_vc_field_name(unsigned c, unsigned f) {
    return c < VC_COLUMNS && f < columns[c].field_count ? columns[c].fields[f].name : NULL;
}
duckvep_vc_type_t duckvep_vc_field_type(unsigned c, unsigned f) {
    return c < VC_COLUMNS && f < columns[c].field_count ? columns[c].fields[f].type : DUCKVEP_VC_VARCHAR;
}

/* ---- plan: the region files of a cache directory ----------------------------------------------------------- */

enum { SELECT_ENSEMBL, SELECT_REFSEQ, SELECT_MERGED };

typedef struct {
    char *path;      /* DIRECTORY/<region>/<start>-<end>.gz */
    char *name;      /* <region>/<start>-<end>.gz */
    uint32_t region; /* index into regions */
    uint64_t start, end;
} vc_file_t;

struct duckvep_vc_plan {
    char **regions;
    uint32_t region_count;
    vc_file_t *files;
    size_t file_count;
    int selection;
    const void *route_ctx;
    char *(*route_path)(const void *ctx, const char *path);
    void (*free_path)(const void *ctx, char *path);
};

static int vc_grow(void **array, size_t *capacity, size_t need, size_t width) {
    if (need <= *capacity) return 1;
    size_t next = *capacity ? *capacity : 16u;
    while (next < need) {
        if (next > SIZE_MAX / 2u) return 0;
        next *= 2u;
    }
    if (next > SIZE_MAX / width) return 0;
    void *grown = duckvep_budget_realloc(DUCKVEP_OWNER_WORKSPACE, *array, next * width);
    if (!grown) return 0;
    *array = grown;
    *capacity = next;
    return 1;
}

static char *vc_join(const char *a, const char *b) {
    size_t la = strlen(a), lb = strlen(b);
    char *out = duckvep_budget_malloc(DUCKVEP_OWNER_WORKSPACE, la + lb + 2u);
    if (!out) return NULL;
    memcpy(out, a, la);
    out[la] = '/';
    memcpy(out + la + 1u, b, lb + 1u);
    return out;
}

static int vc_is_directory(const char *path) {
    struct stat st;
    return stat(path, &st) == 0 && S_ISDIR(st.st_mode);
}

/* A window file name: <start>-<end>.gz with decimal bounds. */
static int vc_window_name(const char *name, uint64_t *start, uint64_t *end) {
    uint64_t v[2] = {0u, 0u};
    const char *p = name;
    for (unsigned i = 0u; i < 2u; i++) {
        if (*p < '0' || *p > '9') return 0;
        while (*p >= '0' && *p <= '9') {
            if (v[i] > (UINT64_MAX - 9u) / 10u) return 0;
            v[i] = v[i] * 10u + (uint64_t)(*p++ - '0');
        }
        if (*p++ != (i == 0u ? '-' : '.')) return 0;
    }
    if (strcmp(p, "gz") != 0) return 0;
    *start = v[0];
    *end = v[1];
    return 1;
}

static int vc_compare_names(const void *a, const void *b) {
    return strcmp(*(char *const *)a, *(char *const *)b);
}

static int vc_compare_files(const void *a, const void *b) {
    const vc_file_t *x = a, *y = b;
    if (x->region != y->region) return x->region < y->region ? -1 : 1;
    if (x->start != y->start) return x->start < y->start ? -1 : 1;
    if (x->end != y->end) return x->end < y->end ? -1 : 1;
    return 0;
}

/* info.txt names the serialiser of a cache built with --serialiser_type; only Storable is readable. */
static int vc_check_info(const char *directory, char *error, size_t error_size) {
    char *path = vc_join(directory, "info.txt");
    if (!path) { snprintf(error, error_size, VC "out of memory"); return 0; }
    FILE *fp = fopen(path, "r");
    duckvep_budget_free(path);
    if (!fp) return 1;
    char line[512];
    int ok = 1;
    while (ok && fgets(line, sizeof line, fp)) {
        if (strncmp(line, "serialiser_type", 15) != 0 || (line[15] != '\t' && line[15] != ' ')) continue;
        const char *value = line + 16;
        while (*value == ' ' || *value == '\t') value++;
        if (strncmp(value, "storable", 8) != 0) {
            size_t n = strcspn(value, "\r\n");
            snprintf(error, error_size, VC "'%s' is a %.*s cache; only Storable caches are readable", directory,
                     (int)(n > 64u ? 64u : n), value);
            ok = 0;
        }
    }
    fclose(fp);
    return ok;
}

void duckvep_vc_plan_destroy(duckvep_vc_plan_t *plan) {
    if (!plan) return;
    for (uint32_t i = 0u; i < plan->region_count; i++) duckvep_budget_free(plan->regions[i]);
    for (size_t i = 0u; i < plan->file_count; i++) {
        duckvep_budget_free(plan->files[i].path);
        duckvep_budget_free(plan->files[i].name);
    }
    duckvep_budget_free(plan->regions);
    duckvep_budget_free(plan->files);
    duckvep_budget_free(plan);
}

duckvep_vc_plan_t *duckvep_vc_plan_create(const char *directory, const char *selection, char *error,
                                          size_t error_size) {
    duckvep_vc_plan_t *plan = duckvep_budget_calloc(DUCKVEP_OWNER_WORKSPACE, 1u, sizeof *plan);
    size_t region_capacity = 0u, file_capacity = 0u;
    DIR *dir = NULL;
    if (!plan) { snprintf(error, error_size, VC "out of memory"); return NULL; }
    if (!selection || !strcmp(selection, "ensembl")) plan->selection = SELECT_ENSEMBL;
    else if (!strcmp(selection, "refseq")) plan->selection = SELECT_REFSEQ;
    else if (!strcmp(selection, "merged")) plan->selection = SELECT_MERGED;
    else {
        snprintf(error, error_size, VC "transcripts must be 'ensembl', 'refseq' or 'merged'");
        goto fail;
    }
    if (!vc_check_info(directory, error, error_size)) goto fail;
    dir = opendir(directory);
    if (!dir) {
        snprintf(error, error_size, VC "cannot open cache directory '%s': %s", directory, strerror(errno));
        goto fail;
    }
    for (struct dirent *entry; (entry = readdir(dir)) != NULL;) {
        if (entry->d_name[0] == '.') continue;
        char *path = vc_join(directory, entry->d_name);
        if (!path) goto nomem;
        int is_dir = vc_is_directory(path);
        duckvep_budget_free(path);
        if (!is_dir) continue;
        if (plan->region_count == UINT32_MAX ||
            !vc_grow((void **)&plan->regions, &region_capacity, (size_t)plan->region_count + 1u, sizeof(char *)))
            goto nomem;
        if (!(plan->regions[plan->region_count] = duckvep_budget_strdup(DUCKVEP_OWNER_WORKSPACE, entry->d_name)))
            goto nomem;
        plan->region_count++;
    }
    closedir(dir);
    dir = NULL;
    if (plan->region_count) qsort(plan->regions, plan->region_count, sizeof(char *), vc_compare_names);
    for (uint32_t r = 0u; r < plan->region_count; r++) {
        char *region_path = vc_join(directory, plan->regions[r]);
        if (!region_path) goto nomem;
        dir = opendir(region_path);
        if (!dir) {
            snprintf(error, error_size, VC "cannot open region directory '%s': %s", region_path, strerror(errno));
            duckvep_budget_free(region_path);
            goto fail;
        }
        for (struct dirent *entry; (entry = readdir(dir)) != NULL;) {
            uint64_t start, end;
            if (!vc_window_name(entry->d_name, &start, &end)) continue;
            if (!vc_grow((void **)&plan->files, &file_capacity, plan->file_count + 1u, sizeof(vc_file_t))) {
                duckvep_budget_free(region_path);
                goto nomem;
            }
            vc_file_t *file = &plan->files[plan->file_count];
            file->path = vc_join(region_path, entry->d_name);
            file->name = vc_join(plan->regions[r], entry->d_name);
            file->region = r;
            file->start = start;
            file->end = end;
            plan->file_count++;
            if (!file->path || !file->name) { duckvep_budget_free(region_path); goto nomem; }
        }
        closedir(dir);
        dir = NULL;
        duckvep_budget_free(region_path);
    }
    if (!plan->file_count) {
        snprintf(error, error_size, VC "'%s' holds no transcript region files (<region>/<start>-<end>.gz)", directory);
        goto fail;
    }
    qsort(plan->files, plan->file_count, sizeof(vc_file_t), vc_compare_files);
    return plan;
nomem:
    snprintf(error, error_size, VC "out of memory listing '%s'", directory);
fail:
    if (dir) closedir(dir);
    duckvep_vc_plan_destroy(plan);
    return NULL;
}

/* ---- Storable decoder ------------------------------------------------------------------------------------- */

enum {
    SX_OBJECT = 0, SX_LSCALAR = 1, SX_ARRAY = 2, SX_HASH = 3, SX_REF = 4, SX_UNDEF = 5, SX_BYTE = 8,
    SX_NETINT = 9, SX_SCALAR = 10, SX_SV_UNDEF = 14, SX_SV_YES = 15, SX_SV_NO = 16, SX_BLESS = 17,
    SX_IX_BLESS = 18, SX_OVERLOAD = 20, SX_UTF8STR = 23, SX_LUTF8STR = 24, SX_WEAKREF = 27,
    SX_WEAKOVERLOAD = 28
};

static const char *const opcode_names[] = {
    "SX_OBJECT", "SX_LSCALAR", "SX_ARRAY", "SX_HASH", "SX_REF", "SX_UNDEF", "SX_INTEGER", "SX_DOUBLE",
    "SX_BYTE", "SX_NETINT", "SX_SCALAR", "SX_TIED_ARRAY", "SX_TIED_HASH", "SX_TIED_SCALAR", "SX_SV_UNDEF",
    "SX_SV_YES", "SX_SV_NO", "SX_BLESS", "SX_IX_BLESS", "SX_HOOK", "SX_OVERLOAD", "SX_TIED_KEY", "SX_TIED_IDX",
    "SX_UTF8STR", "SX_LUTF8STR", "SX_FLAG_HASH", "SX_CODE", "SX_WEAKREF", "SX_WEAKOVERLOAD", "SX_VSTRING",
    "SX_LVSTRING", "SX_SVUNDEF_ELEM", "SX_REGEXP", "SX_LOBJECT", "SX_BOOLEAN_TRUE", "SX_BOOLEAN_FALSE",
};

enum { K_UNDEF, K_INT, K_STR, K_ARRAY, K_HASH, K_REF };

typedef struct vc_node vc_node_t;
typedef struct {
    const char *key;
    uint32_t length;
    vc_node_t *value;
} vc_entry_t;
struct vc_node {
    uint8_t kind;
    uint32_t count;   /* string bytes, array items or hash entries */
    union {
        int64_t integer;
        const char *bytes;
        vc_node_t **items;
        vc_entry_t *entries;
        vc_node_t *target;
    } u;
};

typedef struct vc_chunk {
    struct vc_chunk *next;
    size_t used, size;
} vc_chunk_t;
#define VC_CHUNK_HEADER ((sizeof(vc_chunk_t) + 15u) & ~(size_t)15u)

typedef struct {
    int64_t transcript_id, start, end;
    uint32_t region, source;
    bool used;
} vc_seen_t;

struct duckvep_vc_reader {
    const duckvep_vc_plan_t *plan;
    size_t next_file;
    const vc_file_t *file;
    unsigned char *buffer;
    size_t length, capacity, offset;
    vc_chunk_t *arena;
    vc_node_t **tags;
    size_t tag_count, tag_capacity;
    uint32_t classes;
    const vc_node_t *root;     /* the region hash of the current file */
    uint32_t root_entry, item;
    const vc_node_t *transcripts;
    const vc_node_t *tx;       /* the current transcript */
    vc_seen_t *seen;
    size_t seen_count, seen_capacity;
    char *sources[VC_MAX_SOURCES];
    size_t source_lengths[VC_MAX_SOURCES];
    unsigned source_count;
};

static void *vc_alloc(duckvep_vc_reader_t *r, size_t size) {
    size = (size + 15u) & ~(size_t)15u;
    if (!size) size = 16u;
    vc_chunk_t *chunk = r->arena;
    if (!chunk || chunk->size - chunk->used < size) {
        size_t want = size > VC_ARENA_CHUNK ? size : VC_ARENA_CHUNK;
        if (want > SIZE_MAX - VC_CHUNK_HEADER) return NULL;
        chunk = duckvep_budget_malloc(DUCKVEP_OWNER_WORKSPACE, VC_CHUNK_HEADER + want);
        if (!chunk) return NULL;
        chunk->next = r->arena;
        chunk->used = 0u;
        chunk->size = want;
        r->arena = chunk;
    }
    void *out = (unsigned char *)chunk + VC_CHUNK_HEADER + chunk->used;
    chunk->used += size;
    return out;
}

static void vc_release_region(duckvep_vc_reader_t *r) {
    while (r->arena) {
        vc_chunk_t *next = r->arena->next;
        duckvep_budget_free(r->arena);
        r->arena = next;
    }
    r->tag_count = 0u;
    r->classes = 0u;
    r->root = NULL;
    r->transcripts = NULL;
    r->tx = NULL;
}

static int vc_decode_error(duckvep_vc_reader_t *r, const char *what, char *error, size_t error_size) {
    snprintf(error, error_size, VC "%s at byte %zu of region file '%s'", what, r->offset, r->file->name);
    return 0;
}

static int vc_take(duckvep_vc_reader_t *r, size_t n, const unsigned char **out, char *error, size_t error_size) {
    if (n > r->length - r->offset) return vc_decode_error(r, "truncated Storable image", error, error_size);
    *out = r->buffer + r->offset;
    r->offset += n;
    return 1;
}

static int vc_byte(duckvep_vc_reader_t *r, unsigned *out, char *error, size_t error_size) {
    const unsigned char *p;
    if (!vc_take(r, 1u, &p, error, error_size)) return 0;
    *out = p[0];
    return 1;
}

static int vc_net32(duckvep_vc_reader_t *r, uint32_t *out, char *error, size_t error_size) {
    const unsigned char *p;
    if (!vc_take(r, 4u, &p, error, error_size)) return 0;
    *out = (uint32_t)p[0] << 24 | (uint32_t)p[1] << 16 | (uint32_t)p[2] << 8 | (uint32_t)p[3];
    return 1;
}

/* A class name length or index: one byte, or a flagged byte followed by a 32-bit value. */
static int vc_class_length(duckvep_vc_reader_t *r, uint32_t *out, char *error, size_t error_size) {
    unsigned b;
    if (!vc_byte(r, &b, error, error_size)) return 0;
    if (b & 0x80u) return vc_net32(r, out, error, error_size);
    *out = b;
    return 1;
}

static vc_node_t *vc_tagged(duckvep_vc_reader_t *r, uint8_t kind, char *error, size_t error_size) {
    vc_node_t *node = vc_alloc(r, sizeof *node);
    if (!node || !vc_grow((void **)&r->tags, &r->tag_capacity, r->tag_count + 1u, sizeof(vc_node_t *))) {
        vc_decode_error(r, "out of memory decoding", error, error_size);
        return NULL;
    }
    memset(node, 0, sizeof *node);
    node->kind = kind;
    r->tags[r->tag_count++] = node;
    return node;
}

static vc_node_t *vc_decode(duckvep_vc_reader_t *r, unsigned depth, char *error, size_t error_size) {
    unsigned op;
    uint32_t n;
    vc_node_t *node;
    const unsigned char *bytes;
    char what[96];

    if (depth >= VC_MAX_DEPTH) {
        vc_decode_error(r, "Storable nesting deeper than 256 levels", error, error_size);
        return NULL;
    }
    for (;;) {
        if (!vc_byte(r, &op, error, error_size)) return NULL;
        switch (op) {
        case SX_OBJECT:
            if (!vc_net32(r, &n, error, error_size)) return NULL;
            if (n >= r->tag_count) {
                snprintf(what, sizeof what, "back-reference to object %u of %zu decoded", n, r->tag_count);
                vc_decode_error(r, what, error, error_size);
                return NULL;
            }
            return r->tags[n];
        case SX_BLESS:
            if (!vc_class_length(r, &n, error, error_size) || !vc_take(r, n, &bytes, error, error_size)) return NULL;
            if (++r->classes > VC_MAX_CLASSES) {
                vc_decode_error(r, "more than 4096 blessed classes", error, error_size);
                return NULL;
            }
            continue;   /* the blessed value follows */
        case SX_IX_BLESS:
            if (!vc_class_length(r, &n, error, error_size)) return NULL;
            if (n >= r->classes) {
                vc_decode_error(r, "class index out of range", error, error_size);
                return NULL;
            }
            continue;
        case SX_SCALAR:
        case SX_UTF8STR:
        case SX_LSCALAR:
        case SX_LUTF8STR:
            if (op == SX_SCALAR || op == SX_UTF8STR) {
                unsigned b;
                if (!vc_byte(r, &b, error, error_size)) return NULL;
                n = b;
            } else if (!vc_net32(r, &n, error, error_size)) return NULL;
            if (!(node = vc_tagged(r, K_STR, error, error_size))) return NULL;
            if (!vc_take(r, n, &bytes, error, error_size)) return NULL;
            node->count = n;
            node->u.bytes = (const char *)bytes;
            return node;
        case SX_BYTE: {
            unsigned b;
            if (!vc_byte(r, &b, error, error_size) || !(node = vc_tagged(r, K_INT, error, error_size))) return NULL;
            node->u.integer = (int64_t)b - 128;
            return node;
        }
        case SX_NETINT:
            if (!vc_net32(r, &n, error, error_size) || !(node = vc_tagged(r, K_INT, error, error_size))) return NULL;
            node->u.integer = (int32_t)n;
            return node;
        case SX_SV_YES:
        case SX_SV_NO:
            if (!(node = vc_tagged(r, K_INT, error, error_size))) return NULL;
            node->u.integer = op == SX_SV_YES;
            return node;
        case SX_UNDEF:
        case SX_SV_UNDEF:
            return vc_tagged(r, K_UNDEF, error, error_size);
        case SX_REF:
        case SX_WEAKREF:
        case SX_OVERLOAD:
        case SX_WEAKOVERLOAD:
            if (!(node = vc_tagged(r, K_REF, error, error_size))) return NULL;
            node->count = 1u;
            if (!(node->u.target = vc_decode(r, depth + 1u, error, error_size))) return NULL;
            return node;
        case SX_ARRAY:
            if (!vc_net32(r, &n, error, error_size)) return NULL;
            if (n > r->length - r->offset) {   /* every item takes at least one byte */
                snprintf(what, sizeof what, "array of %u items longer than the image", n);
                vc_decode_error(r, what, error, error_size);
                return NULL;
            }
            if (!(node = vc_tagged(r, K_ARRAY, error, error_size))) return NULL;
            if (n && !(node->u.items = vc_alloc(r, (size_t)n * sizeof(vc_node_t *)))) {
                vc_decode_error(r, "out of memory decoding", error, error_size);
                return NULL;
            }
            for (uint32_t i = 0u; i < n; i++) {
                if (!(node->u.items[i] = vc_decode(r, depth + 1u, error, error_size))) return NULL;
                node->count = i + 1u;
            }
            return node;
        case SX_HASH:
            if (!vc_net32(r, &n, error, error_size)) return NULL;
            if (n > (r->length - r->offset) / 5u) {   /* a value byte and a key length per entry */
                snprintf(what, sizeof what, "hash of %u entries longer than the image", n);
                vc_decode_error(r, what, error, error_size);
                return NULL;
            }
            if (!(node = vc_tagged(r, K_HASH, error, error_size))) return NULL;
            if (n && !(node->u.entries = vc_alloc(r, (size_t)n * sizeof(vc_entry_t)))) {
                vc_decode_error(r, "out of memory decoding", error, error_size);
                return NULL;
            }
            for (uint32_t i = 0u; i < n; i++) {
                vc_entry_t *entry = &node->u.entries[i];
                uint32_t key_length;
                if (!(entry->value = vc_decode(r, depth + 1u, error, error_size))) return NULL;
                if (!vc_net32(r, &key_length, error, error_size) ||
                    !vc_take(r, key_length, &bytes, error, error_size))
                    return NULL;
                entry->key = (const char *)bytes;
                entry->length = key_length;
                node->count = i + 1u;
            }
            return node;
        default:
            if (op < sizeof opcode_names / sizeof opcode_names[0])
                snprintf(what, sizeof what, "unsupported Storable opcode %u (%s)", op, opcode_names[op]);
            else
                snprintf(what, sizeof what, "unknown Storable opcode %u", op);
            r->offset--;
            vc_decode_error(r, what, error, error_size);
            return NULL;
        }
    }
}

static const vc_node_t *vc_deref(const vc_node_t *node) {
    for (unsigned hops = 0u; node && node->kind == K_REF; hops++) {
        if (hops > VC_MAX_DEPTH) return NULL;
        node = node->u.target;
    }
    return node;
}

/* ---- region files ----------------------------------------------------------------------------------------- */

void duckvep_vc_plan_set_path_router(duckvep_vc_plan_t *plan, const void *ctx,
                                     char *(*route_path)(const void *ctx, const char *path),
                                     void (*free_path)(const void *ctx, char *path)) {
    if (!plan) return;
    plan->route_ctx = ctx;
    plan->route_path = route_path;
    plan->free_path = free_path;
}

static int vc_read_file(duckvep_vc_reader_t *r, char *error, size_t error_size) {
    int level = hts_get_log_level();
    char *routed = NULL;
    const char *open_path = r->file->path;
    if (r->plan && r->plan->route_path) {
        routed = r->plan->route_path(r->plan->route_ctx, r->file->path);
        if (!routed) {
            snprintf(error, error_size, VC "out of memory routing region file '%s'", r->file->name);
            return 0;
        }
        open_path = routed;
    }
    hts_set_log_level(HTS_LOG_OFF);
    errno = 0;
    BGZF *fp = bgzf_open(open_path, "r");
    hts_set_log_level(level);
    if (routed && r->plan->free_path) r->plan->free_path(r->plan->route_ctx, routed);
    if (!fp) {
        snprintf(error, error_size, VC "cannot open region file '%s'%s%s", r->file->path, errno ? ": " : "",
                 errno ? strerror(errno) : "");
        return 0;
    }
    r->length = 0u;
    int ok = 1;
    for (;;) {
        if (r->capacity - r->length < 65536u &&
            !vc_grow((void **)&r->buffer, &r->capacity, r->length + 65536u, 1u)) {
            snprintf(error, error_size, VC "out of memory reading region file '%s'", r->file->name);
            ok = 0;
            break;
        }
        hts_set_log_level(HTS_LOG_OFF);
        ssize_t got = bgzf_read(fp, r->buffer + r->length, r->capacity - r->length);
        hts_set_log_level(level);
        if (got < 0) {
            snprintf(error, error_size, VC "cannot decompress region file '%s'", r->file->name);
            ok = 0;
            break;
        }
        if (got == 0) break;
        r->length += (size_t)got;
        if (r->length > VC_MAX_REGION_BYTES) {
            snprintf(error, error_size, VC "region file '%s' decompresses to more than 1 GiB", r->file->name);
            ok = 0;
            break;
        }
    }
    if (bgzf_close(fp) != 0 && ok) {
        snprintf(error, error_size, VC "cannot decompress region file '%s'", r->file->name);
        ok = 0;
    }
    return ok;
}

static int vc_open_region(duckvep_vc_reader_t *r, char *error, size_t error_size) {
    const unsigned char *head;
    vc_release_region(r);
    r->offset = 0u;
    if (!vc_read_file(r, error, error_size)) return 0;
    if (r->length >= 4u && r->buffer[0] == '=' && (r->buffer[1] == 's' || r->buffer[1] == 0xF3u) &&
        r->buffer[2] == 'r' && r->buffer[3] == 'l') {
        snprintf(error, error_size, VC "region file '%s' is a Sereal image; only Storable caches are readable",
                 r->file->name);
        return 0;
    }
    if (r->length < 6u || memcmp(r->buffer, "pst0", 4u) != 0) {
        snprintf(error, error_size, VC "region file '%s' is not a Storable image", r->file->name);
        return 0;
    }
    if (!vc_take(r, 6u, &head, error, error_size)) return 0;
    if (!(head[4] & 1u)) {
        snprintf(error, error_size, VC "region file '%s' is a native byte order Storable image; only network order "
                 "is readable", r->file->name);
        return 0;
    }
    if (head[4] >> 1 != 2u) {
        snprintf(error, error_size, VC "region file '%s' is Storable format %u.%u; only format 2 is readable",
                 r->file->name, head[4] >> 1, head[5]);
        return 0;
    }
    const vc_node_t *root = vc_decode(r, 0u, error, error_size);
    if (!root) return 0;
    if (r->offset != r->length) return vc_decode_error(r, "trailing bytes after the Storable image", error, error_size);
    root = vc_deref(root);
    if (!root || root->kind != K_HASH) {
        snprintf(error, error_size, VC "region file '%s' is not a hash of sequence regions", r->file->name);
        return 0;
    }
    r->root = root;
    r->root_entry = 0u;
    r->item = 0u;
    r->transcripts = NULL;
    return 1;
}

/* ---- cells ------------------------------------------------------------------------------------------------ */

static int vc_utf8(const char *s, size_t n) {
    const unsigned char *p = (const unsigned char *)s, *end = p + n;
    while (p < end) {
        unsigned c = *p++;
        unsigned extra;
        uint32_t cp;
        if (c < 0x80u) continue;
        if ((c & 0xE0u) == 0xC0u) { extra = 1u; cp = c & 0x1Fu; }
        else if ((c & 0xF0u) == 0xE0u) { extra = 2u; cp = c & 0x0Fu; }
        else if ((c & 0xF8u) == 0xF0u) { extra = 3u; cp = c & 0x07u; }
        else return 0;
        if ((size_t)(end - p) < extra) return 0;
        for (unsigned i = 0u; i < extra; i++) {
            if ((p[i] & 0xC0u) != 0x80u) return 0;
            cp = cp << 6 | (p[i] & 0x3Fu);
        }
        p += extra;
        if ((extra == 1u && cp < 0x80u) || (extra == 2u && cp < 0x800u) || (extra == 3u && cp < 0x10000u) ||
            cp > 0x10FFFFu || (cp >= 0xD800u && cp <= 0xDFFFu))
            return 0;
    }
    return 1;
}

static int vc_cell_error(duckvep_vc_reader_t *r, const char *field, const char *what, char *error,
                         size_t error_size) {
    snprintf(error, error_size, VC "transcript %u of region file '%s': %s %s", r->item, r->file->name, field, what);
    return 0;
}

/* The value at a hash path; absent (NULL) when a step is missing or undef, an error when a step is not a hash. */
static int vc_path(duckvep_vc_reader_t *r, const vc_node_t *node, const char *const *keys, unsigned key_count,
                   const char *field, const vc_node_t **out, char *error, size_t error_size) {
    for (unsigned k = 0u; k < key_count && keys[k]; k++) {
        node = vc_deref(node);
        if (!node || node->kind == K_UNDEF) { *out = NULL; return 1; }
        if (node->kind != K_HASH) return vc_cell_error(r, field, "has a non-hash on its path", error, error_size);
        size_t length = strlen(keys[k]);
        const vc_node_t *next = NULL;
        for (uint32_t i = 0u; i < node->count; i++) {
            if (node->u.entries[i].length == length && !memcmp(node->u.entries[i].key, keys[k], length)) {
                next = node->u.entries[i].value;
                break;
            }
        }
        if (!next) { *out = NULL; return 1; }
        node = next;
    }
    node = vc_deref(node);
    *out = node && node->kind != K_UNDEF ? node : NULL;
    return 1;
}

static const vc_node_t *vc_key(const vc_node_t *node, const char *key) {
    const vc_node_t *out = NULL;
    node = vc_deref(node);
    if (node && node->kind == K_HASH) {
        size_t length = strlen(key);
        for (uint32_t i = 0u; i < node->count; i++) {
            if (node->u.entries[i].length == length && !memcmp(node->u.entries[i].key, key, length)) {
                out = vc_deref(node->u.entries[i].value);
                break;
            }
        }
    }
    return out && out->kind != K_UNDEF ? out : NULL;
}

static int vc_convert(duckvep_vc_reader_t *r, const vc_node_t *node, duckvep_vc_type_t type, const char *field,
                      duckvep_vc_cell_t *cell, char *error, size_t error_size) {
    memset(cell, 0, sizeof *cell);
    if (!node) return 1;
    if (node->kind == K_INT) {
        cell->present = 1;
        cell->integer = node->u.integer;
        if (type == DUCKVEP_VC_VARCHAR) {
            int n = snprintf(cell->digits, sizeof cell->digits, "%lld", (long long)node->u.integer);
            cell->text = cell->digits;
            cell->length = (size_t)n;
        }
        return 1;
    }
    if (node->kind != K_STR) return vc_cell_error(r, field, "is not a scalar", error, error_size);
    if (type == DUCKVEP_VC_VARCHAR) {
        if (!vc_utf8(node->u.bytes, node->count)) return vc_cell_error(r, field, "is not UTF-8", error, error_size);
        cell->present = 1;
        cell->text = node->u.bytes;
        cell->length = node->count;
        return 1;
    }
    const char *p = node->u.bytes, *end = p + node->count;
    bool negative = p < end && *p == '-';
    uint64_t v = 0u;
    if (negative) p++;
    if (p == end) return vc_cell_error(r, field, "is not an integer", error, error_size);
    for (; p < end; p++) {
        if (*p < '0' || *p > '9') return vc_cell_error(r, field, "is not an integer", error, error_size);
        if (v > ((uint64_t)INT64_MAX - 9u) / 10u)
            return vc_cell_error(r, field, "is out of the integer range", error, error_size);
        v = v * 10u + (uint64_t)(*p - '0');
    }
    cell->present = 1;
    cell->integer = negative ? -(int64_t)v : (int64_t)v;
    return 1;
}

static const vc_node_t *vc_root(duckvep_vc_reader_t *r, uint8_t root) {
    const vc_node_t *tx = r->tx;
    switch (root) {
    case ROOT_TX: return tx;
    case ROOT_VFC: return vc_key(tx, "_variation_effect_feature_cache");
    case ROOT_TL: return vc_key(tx, "translation");
    case ROOT_SLICE: return vc_key(tx, "slice");
    case ROOT_CS: return vc_key(vc_key(tx, "slice"), "coord_system");
    default: return NULL;
    }
}

/* The rank of a translation's start or end exon: the exon object itself, which Storable shares by back-reference
 * with the transcript's exon array. */
static int vc_exon_rank(duckvep_vc_reader_t *r, const char *key, const char *field, duckvep_vc_cell_t *cell,
                        char *error, size_t error_size) {
    memset(cell, 0, sizeof *cell);
    const vc_node_t *exon = vc_key(vc_key(r->tx, "translation"), key);
    if (!exon) return 1;
    const vc_node_t *exons = vc_key(r->tx, "_trans_exon_array");
    for (uint32_t i = 0u; exons && exons->kind == K_ARRAY && i < exons->count; i++) {
        if (vc_deref(exons->u.items[i]) == exon) {
            cell->present = 1;
            cell->integer = (int64_t)i + 1;
            return 1;
        }
    }
    return vc_cell_error(r, field, "is not an exon of the transcript", error, error_size);
}

int duckvep_vc_cell(duckvep_vc_reader_t *r, unsigned column, duckvep_vc_cell_t *cell, char *error,
                    size_t error_size) {
    const vc_node_t *node;
    memset(cell, 0, sizeof *cell);
    if (column >= VC_COLUMNS || columns[column].type == DUCKVEP_VC_LIST || !r->tx) {
        snprintf(error, error_size, VC "no scalar cell %u", column);
        return 0;
    }
    const vc_column_t *c = &columns[column];
    if (c->root == ROOT_COMPUTED) {
        switch (c->computed) {
        case COMPUTED_SEQ_REGION:
            cell->present = 1;
            cell->text = r->plan->regions[r->file->region];
            cell->length = strlen(cell->text);
            return 1;
        case COMPUTED_REGION_FILE:
            cell->present = 1;
            cell->text = r->file->name;
            cell->length = strlen(cell->text);
            return 1;
        case COMPUTED_START_EXON: return vc_exon_rank(r, "start_exon", c->name, cell, error, error_size);
        default: return vc_exon_rank(r, "end_exon", c->name, cell, error, error_size);
        }
    }
    if (!vc_path(r, vc_root(r, c->root), c->key, 3u, c->name, &node, error, error_size)) return 0;
    return vc_convert(r, node, c->type, c->name, cell, error, error_size);
}

static int vc_list(duckvep_vc_reader_t *r, unsigned column, const vc_node_t **out, char *error, size_t error_size) {
    const vc_node_t *node;
    *out = NULL;
    if (column >= VC_COLUMNS || columns[column].type != DUCKVEP_VC_LIST || !r->tx) {
        snprintf(error, error_size, VC "no list column %u", column);
        return 0;
    }
    const vc_column_t *c = &columns[column];
    if (!vc_path(r, vc_root(r, c->root), c->key, 3u, c->name, &node, error, error_size)) return 0;
    if (node && c->single_entry) {
        if (node->kind != K_HASH || node->count != 1u)
            return vc_cell_error(r, c->name, "is not a hash of one pair list", error, error_size);
        node = vc_deref(node->u.entries[0].value);
    }
    if (node && node->kind != K_ARRAY) return vc_cell_error(r, c->name, "is not an array", error, error_size);
    *out = node;
    return 1;
}

int64_t duckvep_vc_list_length(duckvep_vc_reader_t *r, unsigned column, int *present, char *error,
                               size_t error_size) {
    const vc_node_t *list;
    *present = 0;
    if (!vc_list(r, column, &list, error, error_size)) return -1;
    if (!list) return 0;
    *present = 1;
    return list->count;
}

int duckvep_vc_list_cell(duckvep_vc_reader_t *r, unsigned column, uint32_t item, unsigned field,
                         duckvep_vc_cell_t *cell, char *error, size_t error_size) {
    const vc_node_t *list, *node;
    memset(cell, 0, sizeof *cell);
    if (!vc_list(r, column, &list, error, error_size)) return 0;
    if (!list || item >= list->count || field >= columns[column].field_count) {
        snprintf(error, error_size, VC "no item %u field %u in list column %u", item, field, column);
        return 0;
    }
    const vc_field_t *f = &columns[column].fields[field];
    if (f->root == ROOT_COMPUTED) {
        cell->present = 1;
        cell->integer = (int64_t)item + 1;
        return 1;
    }
    node = vc_deref(list->u.items[item]);
    if (!node || node->kind != K_HASH) return vc_cell_error(r, columns[column].name, "has a non-hash item", error,
                                                            error_size);
    if (!vc_path(r, node, f->key, 2u, f->name, &node, error, error_size)) return 0;
    return vc_convert(r, node, f->type, f->name, cell, error, error_size);
}

/* ---- selection and de-duplication ------------------------------------------------------------------------- */

static bool vc_upper_digit(char c) { return (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9'); }
static bool vc_digit(char c) { return c >= '0' && c <= '9'; }

/* /^[A-Z]{2}_\d+/ */
static bool vc_refseq_accession(const char *s, size_t n) {
    return n >= 4u && s[0] >= 'A' && s[0] <= 'Z' && s[1] >= 'A' && s[1] <= 'Z' && s[2] == '_' && vc_digit(s[3]);
}

/* /^\d{4}$|^(rna-)?[A-Z0-9]{3,}$/ */
static bool vc_mt_identifier(const char *s, size_t n) {
    if (n == 4u && vc_digit(s[0]) && vc_digit(s[1]) && vc_digit(s[2]) && vc_digit(s[3])) return true;
    if (n >= 4u && !memcmp(s, "rna-", 4u)) { s += 4; n -= 4u; }
    if (n < 3u) return false;
    for (size_t i = 0u; i < n; i++) if (!vc_upper_digit(s[i])) return false;
    return true;
}

static int vc_selected(duckvep_vc_reader_t *r, const duckvep_vc_cell_t *stable_id, const duckvep_vc_cell_t *source,
                       bool *keep, char *error, size_t error_size) {
    *keep = true;
    if (r->plan->selection == SELECT_ENSEMBL) return 1;
    if (r->plan->selection == SELECT_MERGED &&
        !(source->present && source->length == 6u && !memcmp(source->text, "RefSeq", 6u)))
        return 1;
    const char *region = r->plan->regions[r->file->region];
    if (vc_refseq_accession(stable_id->text, stable_id->length)) return 1;
    if (!strcmp(region, "MT") && vc_mt_identifier(stable_id->text, stable_id->length)) return 1;
    duckvep_vc_cell_t label;
    static const char *const path[] = {"display_xref", "display_id"};
    const vc_node_t *node;
    if (!vc_path(r, r->tx, path, 2u, "display_xref", &node, error, error_size) ||
        !vc_convert(r, node, DUCKVEP_VC_VARCHAR, "display_xref display_id", &label, error, error_size))
        return 0;
    if (label.present &&
        (vc_refseq_accession(label.text, label.length) ||
         (label.length >= 4u && vc_digit(label.text[0]) && vc_digit(label.text[1]) && vc_digit(label.text[2]) &&
          vc_digit(label.text[3]))))
        return 1;
    *keep = false;
    return 1;
}

static uint64_t vc_hash(int64_t id, uint32_t region, uint32_t source) {
    uint64_t h = (uint64_t)id * 0x9E3779B97F4A7C15ull ^ ((uint64_t)region << 20 | source) * 0xC2B2AE3D27D4EB4Full;
    h ^= h >> 29;
    return h * 0xBF58476D1CE4E5B9ull;
}

/* 1 when the transcript is new, 0 when it repeats, -1 on error. */
static int vc_first_copy(duckvep_vc_reader_t *r, int64_t id, uint32_t source, int64_t start, int64_t end,
                         char *error, size_t error_size) {
    if (r->seen_count + 1u > r->seen_capacity / 2u) {
        size_t capacity = r->seen_capacity ? r->seen_capacity * 2u : 4096u;
        if (capacity > SIZE_MAX / sizeof(vc_seen_t)) goto nomem;
        vc_seen_t *grown = duckvep_budget_calloc(DUCKVEP_OWNER_WORKSPACE, capacity, sizeof(vc_seen_t));
        if (!grown) goto nomem;
        for (size_t i = 0u; i < r->seen_capacity; i++) {
            if (!r->seen[i].used) continue;
            size_t slot = vc_hash(r->seen[i].transcript_id, r->seen[i].region, r->seen[i].source) & (capacity - 1u);
            while (grown[slot].used) slot = (slot + 1u) & (capacity - 1u);
            grown[slot] = r->seen[i];
        }
        duckvep_budget_free(r->seen);
        r->seen = grown;
        r->seen_capacity = capacity;
    }
    uint32_t region = r->file->region;
    size_t slot = vc_hash(id, region, source) & (r->seen_capacity - 1u);
    for (; r->seen[slot].used; slot = (slot + 1u) & (r->seen_capacity - 1u)) {
        vc_seen_t *s = &r->seen[slot];
        if (s->transcript_id != id || s->region != region || s->source != source) continue;
        if (s->start != start || s->end != end) {
            snprintf(error, error_size, VC "transcript dbID %lld of region file '%s' repeats with other coordinates",
                     (long long)id, r->file->name);
            return -1;
        }
        return 0;
    }
    r->seen[slot] = (vc_seen_t){id, start, end, region, source, true};
    r->seen_count++;
    return 1;
nomem:
    snprintf(error, error_size, VC "out of memory");
    return -1;
}

static int vc_source_index(duckvep_vc_reader_t *r, const duckvep_vc_cell_t *source, uint32_t *out, char *error,
                           size_t error_size) {
    *out = 0u;
    if (!source->present) return 1;
    for (unsigned i = 0u; i < r->source_count; i++) {
        if (r->source_lengths[i] == source->length && !memcmp(r->sources[i], source->text, source->length)) {
            *out = i + 1u;
            return 1;
        }
    }
    if (r->source_count == VC_MAX_SOURCES) {
        snprintf(error, error_size, VC "more than %u distinct _source_cache values", VC_MAX_SOURCES);
        return 0;
    }
    if (!(r->sources[r->source_count] = duckvep_budget_strndup(DUCKVEP_OWNER_WORKSPACE, source->text, source->length))) {
        snprintf(error, error_size, VC "out of memory");
        return 0;
    }
    r->source_lengths[r->source_count++] = source->length;
    *out = r->source_count;
    return 1;
}

/* ---- reader ----------------------------------------------------------------------------------------------- */

duckvep_vc_reader_t *duckvep_vc_reader_create(const duckvep_vc_plan_t *plan, char *error, size_t error_size) {
    duckvep_vc_reader_t *r = duckvep_budget_calloc(DUCKVEP_OWNER_WORKSPACE, 1u, sizeof *r);
    if (!r) { snprintf(error, error_size, VC "out of memory"); return NULL; }
    r->plan = plan;
    return r;
}

void duckvep_vc_reader_destroy(duckvep_vc_reader_t *r) {
    if (!r) return;
    vc_release_region(r);
    for (unsigned i = 0u; i < r->source_count; i++) duckvep_budget_free(r->sources[i]);
    duckvep_budget_free(r->tags);
    duckvep_budget_free(r->buffer);
    duckvep_budget_free(r->seen);
    duckvep_budget_free(r);
}

/* Positions in columns[] of the cells that the selection and de-duplication read. */
enum { COL_TRANSCRIPT_ID = 7, COL_STABLE_ID = 8, COL_START = 10, COL_END = 11, COL_SOURCE_CACHE = 15 };

int duckvep_vc_next(duckvep_vc_reader_t *r, char *error, size_t error_size) {
    for (;;) {
        if (r->transcripts && r->item < r->transcripts->count) {
            const vc_node_t *tx = vc_deref(r->transcripts->u.items[r->item++]);
            duckvep_vc_cell_t stable_id, source, id, start, end;
            uint32_t source_index;
            bool keep;
            if (!tx || tx->kind != K_HASH) {
                vc_cell_error(r, "transcript", "is not a hash", error, error_size);
                return -1;
            }
            r->tx = tx;
            if (!duckvep_vc_cell(r, COL_STABLE_ID, &stable_id, error, error_size)) return -1;
            if (!stable_id.present || !stable_id.length) continue;   /* VEP skips transcripts without one */
            if (!duckvep_vc_cell(r, COL_SOURCE_CACHE, &source, error, error_size) ||
                !vc_selected(r, &stable_id, &source, &keep, error, error_size))
                return -1;
            if (!keep) continue;
            if (!duckvep_vc_cell(r, COL_TRANSCRIPT_ID, &id, error, error_size) ||
                !duckvep_vc_cell(r, COL_START, &start, error, error_size) ||
                !duckvep_vc_cell(r, COL_END, &end, error, error_size) ||
                !vc_source_index(r, &source, &source_index, error, error_size))
                return -1;
            if (!id.present) {
                vc_cell_error(r, "dbID", "is missing", error, error_size);
                return -1;
            }
            int first = vc_first_copy(r, id.integer, source_index, start.present ? start.integer : INT64_MIN,
                                      end.present ? end.integer : INT64_MIN, error, error_size);
            if (first < 0) return -1;
            if (first) return 1;
            continue;
        }
        r->tx = NULL;
        if (r->root && r->root_entry < r->root->count) {
            const vc_entry_t *entry = &r->root->u.entries[r->root_entry++];
            const char *region = r->plan->regions[r->file->region];
            if (entry->length != strlen(region) || memcmp(entry->key, region, entry->length) != 0) {
                snprintf(error, error_size, VC "region file '%s' holds another sequence region", r->file->name);
                return -1;
            }
            const vc_node_t *list = vc_deref(entry->value);
            if (list && list->kind == K_UNDEF) list = NULL;
            if (list && list->kind != K_ARRAY) {
                snprintf(error, error_size, VC "region file '%s': the transcripts are not an array", r->file->name);
                return -1;
            }
            r->transcripts = list;
            r->item = 0u;
            continue;
        }
        if (r->next_file >= r->plan->file_count) {
            vc_release_region(r);
            return 0;
        }
        r->file = &r->plan->files[r->next_file++];
        if (!vc_open_region(r, error, error_size)) return -1;
    }
}
