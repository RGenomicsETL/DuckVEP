/* duckvep_vep_cache_transcripts, host-neutral: a reader of the transcript region files of a VEP cache directory
 * (SPECIES/VERSION/<seq region>/<start>-<end>.gz, Perl Storable in network order). A plan lists the region files and
 * fixes the transcript selection (the bind-time checks); a reader decodes one region file at a time and yields one
 * transcript at a time, each once although VEP stores a transcript in every region file it overlaps. The cells of a
 * row stay valid until the next duckvep_vc_next. See duckvep_core_vep_cache.c. */
#ifndef DUCKVEP_CORE_VEP_CACHE_H
#define DUCKVEP_CORE_VEP_CACHE_H

#include <stddef.h>
#include <stdint.h>

typedef struct duckvep_vc_plan duckvep_vc_plan_t;
typedef struct duckvep_vc_reader duckvep_vc_reader_t;

typedef enum { DUCKVEP_VC_VARCHAR, DUCKVEP_VC_BIGINT, DUCKVEP_VC_BOOLEAN, DUCKVEP_VC_LIST } duckvep_vc_type_t;

/* A cell: NULL, an integer (BIGINT and BOOLEAN columns) or a UTF-8 string (VARCHAR columns). */
typedef struct {
    int present;
    int64_t integer;
    const char *text;
    size_t length;
    char digits[24];   /* the text of an integer that a VARCHAR column holds */
} duckvep_vc_cell_t;

/* The output schema. A LIST column is a list of structs whose fields are scalar. */
unsigned duckvep_vc_column_count(void);
const char *duckvep_vc_column_name(unsigned column);
duckvep_vc_type_t duckvep_vc_column_type(unsigned column);
unsigned duckvep_vc_field_count(unsigned column);
const char *duckvep_vc_field_name(unsigned column, unsigned field);
duckvep_vc_type_t duckvep_vc_field_type(unsigned column, unsigned field);

/* selection: "ensembl" keeps every transcript with a stable identifier, "refseq" applies the RefSeq identifier test
 * of VEP --refseq, "merged" applies it to the transcripts whose _source_cache is RefSeq (VEP --merged). */
duckvep_vc_plan_t *duckvep_vc_plan_create(const char *directory, const char *selection, char *error, size_t error_size);
void duckvep_vc_plan_set_path_router(duckvep_vc_plan_t *plan, const void *ctx,
                                     char *(*route_path)(const void *ctx, const char *path),
                                     void (*free_path)(const void *ctx, char *path));
void duckvep_vc_plan_destroy(duckvep_vc_plan_t *plan);

duckvep_vc_reader_t *duckvep_vc_reader_create(const duckvep_vc_plan_t *plan, char *error, size_t error_size);
void duckvep_vc_reader_destroy(duckvep_vc_reader_t *reader);
/* 1: a transcript is current; 0: end of the cache; -1: error (message in error). */
int duckvep_vc_next(duckvep_vc_reader_t *reader, char *error, size_t error_size);
/* The cells of the current transcript; 0 on a malformed value (message in error). */
int duckvep_vc_cell(duckvep_vc_reader_t *reader, unsigned column, duckvep_vc_cell_t *cell, char *error,
                    size_t error_size);
/* The items of a LIST column: -1 on a malformed value, else the count (0 for an absent list, see present). */
int64_t duckvep_vc_list_length(duckvep_vc_reader_t *reader, unsigned column, int *present, char *error,
                               size_t error_size);
int duckvep_vc_list_cell(duckvep_vc_reader_t *reader, unsigned column, uint32_t item, unsigned field,
                         duckvep_vc_cell_t *cell, char *error, size_t error_size);

#endif
