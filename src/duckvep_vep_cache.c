/* duckvep_vep_cache_transcripts(directory, transcripts := 'ensembl'): the v1 (stable C API) table function over the
 * host-neutral VEP cache reader of src/core/duckvep_core_vep_cache.c. The reader yields one transcript at a time;
 * this file binds the function and writes the projected cells into the output vectors. */
#include "duckdb_extension.h"
#include "kernel/src/duckvep_budget.h"
DUCKDB_EXTENSION_EXTERN
#include "duckvep_list.h"

#include "core/duckvep_core_vep_cache.h"
#include "duckvep_file_access.h"
#include "duckvep_vep_cache.h"

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define VCH "duckvep_vep_cache_transcripts: "
#define VCH_ERROR_SIZE 512u

typedef struct {
    duckvep_vc_plan_t *plan;
    duckvep_file_access_t *access;
} vch_bind_t;

typedef struct {
    duckvep_vc_reader_t *reader;
    idx_t projected;
    unsigned *columns;   /* output vector i holds columns[i] */
} vch_state_t;

static void vch_bind_destroy(void *pointer) {
    vch_bind_t *b = pointer;
    if (!b) return;
    duckvep_vc_plan_destroy(b->plan);
    duckvep_file_access_destroy(b->access);
    duckvep_budget_free(b);
}

static char *vch_route_path(const void *ctx, const char *path) {
    return duckvep_file_access_route_path((const duckvep_file_access_t *)ctx, path);
}

static void vch_free_path(const void *ctx, char *path) {
    (void)ctx;
    duckdb_free(path);
}

static void vch_state_destroy(void *pointer) {
    vch_state_t *s = pointer;
    if (!s) return;
    duckvep_vc_reader_destroy(s->reader);
    duckvep_budget_free(s->columns);
    duckvep_budget_free(s);
}

static duckdb_logical_type vch_scalar_type(duckvep_vc_type_t type) {
    return duckdb_create_logical_type(type == DUCKVEP_VC_BIGINT ? DUCKDB_TYPE_BIGINT
                                      : type == DUCKVEP_VC_BOOLEAN ? DUCKDB_TYPE_BOOLEAN
                                      : DUCKDB_TYPE_VARCHAR);
}

static duckdb_logical_type vch_column_type(unsigned column) {
    if (duckvep_vc_column_type(column) != DUCKVEP_VC_LIST) return vch_scalar_type(duckvep_vc_column_type(column));
    unsigned n = duckvep_vc_field_count(column);
    duckdb_logical_type types[8];
    const char *names[8];
    for (unsigned f = 0u; f < n && f < 8u; f++) {
        types[f] = vch_scalar_type(duckvep_vc_field_type(column, f));
        names[f] = duckvep_vc_field_name(column, f);
    }
    duckdb_logical_type item = duckdb_create_struct_type(types, names, n);
    duckdb_logical_type list = duckdb_create_list_type(item);
    for (unsigned f = 0u; f < n && f < 8u; f++) duckdb_destroy_logical_type(&types[f]);
    duckdb_destroy_logical_type(&item);
    return list;
}

static void vch_bind(duckdb_bind_info info) {
    char error[VCH_ERROR_SIZE] = {0};
    if (!duckvep_file_access_bind_external(info, "duckvep_vep_cache_transcripts",
                                           "reads VEP cache directories"))
        return;
    vch_bind_t *b = duckvep_budget_calloc(DUCKVEP_OWNER_CONTROL, 1u, sizeof *b);
    if (!b) { duckdb_bind_set_error(info, VCH "bind allocation failed"); return; }
    if (!duckvep_file_access_bind(info, "duckvep_vep_cache_transcripts", &b->access)) {
        vch_bind_destroy(b);
        return;
    }
    duckdb_value value = duckdb_bind_get_parameter(info, 0u);
    char *directory = value && !duckdb_is_null_value(value) ? duckdb_get_varchar(value) : NULL;
    duckdb_destroy_value(&value);
    value = duckdb_bind_get_named_parameter(info, "transcripts");
    char *selection = value && !duckdb_is_null_value(value) ? duckdb_get_varchar(value) : NULL;
    bool selection_null = value && duckdb_is_null_value(value);
    duckdb_destroy_value(&value);
    if (!directory || !directory[0] || selection_null) {
        duckdb_bind_set_error(info, VCH "require a nonempty cache directory and a non-NULL transcripts selection");
    } else if (!(b->plan = duckvep_vc_plan_create(directory, selection, error, sizeof error))) {
        duckdb_bind_set_error(info, error);
    }
    duckdb_free(directory);
    duckdb_free(selection);
    if (!b->plan) { vch_bind_destroy(b); return; }
    if (duckvep_file_access_uses_duckdb(b->access))
        duckvep_vc_plan_set_path_router(b->plan, b->access, vch_route_path, vch_free_path);
    for (unsigned c = 0u; c < duckvep_vc_column_count(); c++) {
        duckdb_logical_type type = vch_column_type(c);
        duckdb_bind_add_result_column(info, duckvep_vc_column_name(c), type);
        duckdb_destroy_logical_type(&type);
    }
    duckdb_bind_set_bind_data(info, b, vch_bind_destroy);
}

static void vch_init(duckdb_init_info info) {
    const vch_bind_t *bind = duckdb_init_get_bind_data(info);
    char error[VCH_ERROR_SIZE] = {0};
    vch_state_t *s = duckvep_budget_calloc(DUCKVEP_OWNER_CONTROL, 1u, sizeof *s);
    if (!s) { duckdb_init_set_error(info, VCH "init allocation failed"); return; }
    duckdb_init_set_max_threads(info, 1u);
    s->projected = duckdb_init_get_column_count(info);
    if (s->projected &&
        !(s->columns = duckvep_budget_calloc(DUCKVEP_OWNER_CONTROL, s->projected, sizeof *s->columns))) {
        vch_state_destroy(s);
        duckdb_init_set_error(info, VCH "init allocation failed");
        return;
    }
    for (idx_t i = 0u; i < s->projected; i++) {
        idx_t c = duckdb_init_get_column_index(info, i);
        s->columns[i] = c < duckvep_vc_column_count() ? (unsigned)c : UINT32_MAX;
    }
    if (!(s->reader = duckvep_vc_reader_create(bind->plan, error, sizeof error))) {
        vch_state_destroy(s);
        duckdb_init_set_error(info, error);
        return;
    }
    duckdb_init_set_init_data(info, s, vch_state_destroy);
}

/* One scalar cell into row `row` of `vector`. */
static void vch_write(duckdb_vector vector, idx_t row, duckvep_vc_type_t type, const duckvep_vc_cell_t *cell) {
    uint64_t *validity = duckdb_vector_get_validity(vector);
    if (!cell->present) { duckdb_validity_set_row_invalid(validity, row); return; }
    duckdb_validity_set_row_valid(validity, row);
    if (type == DUCKVEP_VC_BIGINT) ((int64_t *)duckdb_vector_get_data(vector))[row] = cell->integer;
    else if (type == DUCKVEP_VC_BOOLEAN) ((bool *)duckdb_vector_get_data(vector))[row] = cell->integer != 0;
    else duckdb_vector_assign_string_element_len(vector, row, cell->text, cell->length);
}

static int vch_write_list(vch_state_t *s, unsigned column, duckdb_vector vector, idx_t row, char *error,
                          size_t error_size) {
    int present;
    int64_t n = duckvep_vc_list_length(s->reader, column, &present, error, error_size);
    if (n < 0) return 0;
    if (!present) { duckdb_validity_set_row_invalid(duckdb_vector_get_validity(vector), row); return 1; }
    duckdb_list_entry *entry = (duckdb_list_entry *)duckdb_vector_get_data(vector) + row;
    if (!duckvep_list_extend(vector, (idx_t)n, entry)) {
        snprintf(error, error_size, VCH "output list allocation failed");
        return 0;
    }
    duckdb_validity_set_row_valid(duckdb_vector_get_validity(vector), row);
    duckdb_vector item = duckdb_list_vector_get_child(vector);
    duckdb_vector_ensure_validity_writable(item);
    uint64_t *item_validity = duckdb_vector_get_validity(item);
    unsigned fields = duckvep_vc_field_count(column);
    for (unsigned f = 0u; f < fields; f++) duckdb_vector_ensure_validity_writable(duckdb_struct_vector_get_child(item, f));
    for (int64_t k = 0; k < n; k++) {
        idx_t at = entry->offset + (idx_t)k;
        duckdb_validity_set_row_valid(item_validity, at);
        for (unsigned f = 0u; f < fields; f++) {
            duckvep_vc_cell_t cell;
            if (!duckvep_vc_list_cell(s->reader, column, (uint32_t)k, f, &cell, error, error_size)) return 0;
            vch_write(duckdb_struct_vector_get_child(item, f), at, duckvep_vc_field_type(column, f), &cell);
        }
    }
    return 1;
}

static void vch_scan(duckdb_function_info info, duckdb_data_chunk output) {
    vch_state_t *s = duckdb_function_get_init_data(info);
    char error[VCH_ERROR_SIZE] = {0};
    idx_t capacity = duckdb_vector_size(), rows = 0u;
    for (idx_t i = 0u; i < s->projected; i++) {
        duckdb_vector v = duckdb_data_chunk_get_vector(output, i);
        duckdb_vector_ensure_validity_writable(v);
        if (s->columns[i] != UINT32_MAX && duckvep_vc_column_type(s->columns[i]) == DUCKVEP_VC_LIST &&
            duckdb_list_vector_set_size(v, 0u) != DuckDBSuccess) {
            duckdb_function_set_error(info, VCH "cannot reset output list");
            return;
        }
    }
    while (rows < capacity) {
        int r = duckvep_vc_next(s->reader, error, sizeof error);
        if (r < 0) { duckdb_function_set_error(info, error); return; }
        if (r == 0) break;
        for (idx_t i = 0u; i < s->projected; i++) {
            duckdb_vector v = duckdb_data_chunk_get_vector(output, i);
            unsigned c = s->columns[i];
            if (c == UINT32_MAX) {
                duckdb_validity_set_row_invalid(duckdb_vector_get_validity(v), rows);
            } else if (duckvep_vc_column_type(c) == DUCKVEP_VC_LIST) {
                if (!vch_write_list(s, c, v, rows, error, sizeof error)) { duckdb_function_set_error(info, error); return; }
            } else {
                duckvep_vc_cell_t cell;
                if (!duckvep_vc_cell(s->reader, c, &cell, error, sizeof error)) { duckdb_function_set_error(info, error); return; }
                vch_write(v, rows, duckvep_vc_column_type(c), &cell);
            }
        }
        rows++;
    }
    duckdb_data_chunk_set_size(output, rows);
}

bool duckvep_register_vep_cache(duckdb_connection connection) {
    duckdb_table_function function = duckdb_create_table_function();
    duckdb_logical_type string = duckdb_create_logical_type(DUCKDB_TYPE_VARCHAR);
    duckdb_table_function_set_name(function, "duckvep_vep_cache_transcripts");
    duckdb_table_function_add_parameter(function, string);
    duckdb_table_function_add_named_parameter(function, "transcripts", string);
    duckdb_table_function_supports_projection_pushdown(function, true);
    duckdb_table_function_set_bind(function, vch_bind);
    duckdb_table_function_set_init(function, vch_init);
    duckdb_table_function_set_function(function, vch_scan);
    bool ok = duckdb_register_table_function(connection, function) == DuckDBSuccess;
    duckdb_destroy_table_function(&function);
    duckdb_destroy_logical_type(&string);
    return ok;
}
