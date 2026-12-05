#ifndef DUCKVEP_FILE_ACCESS_H
#define DUCKVEP_FILE_ACCESS_H

/*
 * File access settings and DuckDB VFS routing for DuckVEP, synchronized with
 * DuckHTS 2.1.0:
 *
 *   duckvep_file_system        'htslib' (default) or 'duckdb'
 *   duckvep_remote_block_size  0 (default) or 128 KiB..256 MiB
 *
 * Writers and local directory readers also honor DuckDB's
 * enable_external_access setting.
 */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "duckdb_extension.h"

#define DUCKVEP_FILE_SYSTEM_OPTION "duckvep_file_system"
#define DUCKVEP_REMOTE_BLOCK_SIZE_OPTION "duckvep_remote_block_size"

#define DUCKVEP_REMOTE_BLOCK_SIZE_MIN (128 * 1024)
#define DUCKVEP_REMOTE_BLOCK_SIZE_MAX (256 * 1024 * 1024)

typedef struct duckvep_file_access duckvep_file_access_t;

bool duckvep_register_file_access_options(duckdb_connection connection);

bool duckvep_file_access_bind(duckdb_bind_info info, const char *function_name,
                              duckvep_file_access_t **access_out);
bool duckvep_file_access_scalar_init(duckdb_init_info info, const char *function_name,
                                     duckvep_file_access_t **access_out);
void duckvep_file_access_destroy(duckvep_file_access_t *access);
void duckvep_file_access_delete(void *access);

/* Checks enable_external_access on the connection; sets bind/init error and
 * returns false when external access is disabled. */
bool duckvep_file_access_bind_external(duckdb_bind_info info, const char *function_name,
                                       const char *action_phrase);
bool duckvep_file_access_scalar_external(duckdb_init_info info, const char *function_name,
                                         const char *action_phrase);

bool duckvep_file_access_uses_duckdb(const duckvep_file_access_t *access);
int duckvep_file_access_remote_block_size(const duckvep_file_access_t *access);

/* Returns "duckvepfs:<id>:<path>" when access uses DuckDB VFS, else a copy of
 * path. Release with duckdb_free. */
char *duckvep_file_access_route_path(const duckvep_file_access_t *access, const char *path);

bool duckvep_file_access_error(const duckvep_file_access_t *access, const char *path,
                               char *message, size_t capacity);
bool duckvep_file_access_file_size(const duckvep_file_access_t *access, const char *path,
                                   uint64_t *size_out, char *message, size_t capacity);
bool duckvep_file_access_read_all(const duckvep_file_access_t *access, const char *path,
                                  void **bytes_out, size_t *length_out,
                                  char *message, size_t capacity);

struct duckvep_reference_vfs;
/* Populates *vfs_out when access uses DuckDB VFS and returns true; otherwise returns false. */
bool duckvep_file_access_reference_vfs(const duckvep_file_access_t *access,
                                       struct duckvep_reference_vfs *vfs_out);

#endif
