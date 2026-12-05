#ifndef DUCKVEP_FS_HFILE_H
#define DUCKVEP_FS_HFILE_H

/*
 * htslib reads through the DuckDB file system, synchronized with DuckHTS 2.1.0.
 *
 * A route binds one client context (with its secrets, settings, and registered
 * file systems) to a scheme prefix
 *
 *     duckvepfs:<route id>:<path>
 *
 * that htslib opens through the hFILE scheme handler registered at extension
 * load. Derived sibling paths (.fai, .gzi, .tbi, .csi) keep the prefix and
 * read through the same connection. Routes are read-only (writes fail EROFS).
 */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "duckdb_extension.h"

typedef struct duckvep_fs_route duckvep_fs_route_t;

bool register_duckvep_fs_hfile_backend(void);

/* Takes ownership of context, also on failure. */
duckvep_fs_route_t *duckvep_fs_route_create(duckdb_client_context context);
void duckvep_fs_route_destroy(duckvep_fs_route_t *route);

/* Returns "duckvepfs:<id>:<path>" when route != NULL, else a copy of path.
 * Release with duckdb_free. */
char *duckvep_fs_route_path(const duckvep_fs_route_t *route, const char *path);

/* Copies DuckDB's error for the most recent failure on path, if any. */
bool duckvep_fs_route_error(duckvep_fs_route_t *route, const char *path,
                            char *message, size_t capacity);

/* Opens path through route's DuckDB file system and reports its byte size.
 * Returns true on success; on failure writes DuckDB's error into message. */
bool duckvep_fs_route_file_size(duckvep_fs_route_t *route, const char *path,
                                uint64_t *size_out, char *message, size_t capacity);

/* Opens path through route's DuckDB file system and reads all bytes into a
 * duckvep_budget_malloc(DUCKVEP_OWNER_MODEL, ...) buffer. */
bool duckvep_fs_route_read_all(duckvep_fs_route_t *route, const char *path,
                               void **bytes_out, size_t *length_out,
                               char *message, size_t capacity);

#endif
