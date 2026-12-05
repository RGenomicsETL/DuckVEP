/*
 * File access settings and DuckDB VFS routing for DuckVEP.
 */
#include "duckvep_file_access.h"
#include "core/duckvep_core_model.h"
#include "duckvep_fs_hfile.h"

#include <stdio.h>
#include <string.h>

DUCKDB_EXTENSION_EXTERN

struct duckvep_file_access {
    duckvep_fs_route_t *route; /* NULL: htslib / local I/O */
    int remote_block_size;     /* bytes; 0 = default */
};

static bool register_option(duckdb_connection connection, const char *name, duckdb_type type,
                            duckdb_value default_value, const char *description) {
    duckdb_client_context context = NULL;
    duckdb_connection_get_client_context(connection, &context);
    duckdb_value existing = context ? duckdb_client_context_get_config_option(context, name, NULL) : NULL;
    duckdb_config_option option = duckdb_create_config_option();
    duckdb_logical_type logical_type = duckdb_create_logical_type(type);
    bool registered = existing != NULL;
    if (!registered && context && option && logical_type && default_value) {
        duckdb_config_option_set_name(option, name);
        duckdb_config_option_set_type(option, logical_type);
        duckdb_config_option_set_default_value(option, default_value);
        duckdb_config_option_set_default_scope(option, DUCKDB_CONFIG_OPTION_SCOPE_SESSION);
        duckdb_config_option_set_description(option, description);
        registered = duckdb_register_config_option(connection, option) == DuckDBSuccess;
    }
    duckdb_destroy_value(&existing);
    duckdb_destroy_value(&default_value);
    duckdb_destroy_logical_type(&logical_type);
    duckdb_destroy_config_option(&option);
    if (context) {
        duckdb_destroy_client_context(&context);
    }
    return registered;
}

bool duckvep_register_file_access_options(duckdb_connection connection) {
    return register_option(connection, DUCKVEP_FILE_SYSTEM_OPTION, DUCKDB_TYPE_VARCHAR,
                           duckdb_create_varchar("htslib"),
                           "File access for DuckVEP readers: 'htslib' (htslib/local I/O) or 'duckdb' "
                           "(the DuckDB file system of the connection, with its secrets and settings)") &&
           register_option(connection, DUCKVEP_REMOTE_BLOCK_SIZE_OPTION, DUCKDB_TYPE_BIGINT,
                           duckdb_create_int64(0),
                           "Bytes htslib asks for in each read of a remote file; 0 keeps the default");
}

static duckvep_file_access_t *capture(duckdb_client_context context, char *problem, size_t capacity) {
    if (!context) {
        snprintf(problem, capacity, "DuckDB provided no client context");
        return NULL;
    }

    duckdb_value block_setting =
        duckdb_client_context_get_config_option(context, DUCKVEP_REMOTE_BLOCK_SIZE_OPTION, NULL);
    const bool block_is_set = block_setting && !duckdb_is_null_value(block_setting);
    const int64_t block_bytes = block_is_set ? duckdb_get_int64(block_setting) : -1;
    duckdb_destroy_value(&block_setting);
    if (block_bytes != 0 &&
        (block_bytes < DUCKVEP_REMOTE_BLOCK_SIZE_MIN || block_bytes > DUCKVEP_REMOTE_BLOCK_SIZE_MAX)) {
        snprintf(problem, capacity, DUCKVEP_REMOTE_BLOCK_SIZE_OPTION " must be 0 or between %d and %d bytes",
                 DUCKVEP_REMOTE_BLOCK_SIZE_MIN, DUCKVEP_REMOTE_BLOCK_SIZE_MAX);
        duckdb_destroy_client_context(&context);
        return NULL;
    }

    duckdb_value system_setting =
        duckdb_client_context_get_config_option(context, DUCKVEP_FILE_SYSTEM_OPTION, NULL);
    char *choice = system_setting ? duckdb_get_varchar(system_setting) : NULL;
    duckdb_destroy_value(&system_setting);
    const bool use_htslib = choice && strcmp(choice, "htslib") == 0;
    const bool use_duckdb = choice && strcmp(choice, "duckdb") == 0;
    duckdb_free(choice);
    if (!use_htslib && !use_duckdb) {
        snprintf(problem, capacity, DUCKVEP_FILE_SYSTEM_OPTION " must be 'htslib' or 'duckdb'");
        duckdb_destroy_client_context(&context);
        return NULL;
    }

    duckvep_file_access_t *access = duckdb_malloc(sizeof(*access));
    if (!access) {
        snprintf(problem, capacity, "out of memory capturing the file access settings");
        duckdb_destroy_client_context(&context);
        return NULL;
    }
    access->route = NULL;
    access->remote_block_size = (int)block_bytes;
    if (use_htslib) {
        duckdb_destroy_client_context(&context);
        return access;
    }
    access->route = duckvep_fs_route_create(context);
    if (!access->route) {
        snprintf(problem, capacity, "out of memory routing reads through the DuckDB file system");
        duckdb_free(access);
        return NULL;
    }
    return access;
}

bool duckvep_file_access_bind(duckdb_bind_info info, const char *function_name,
                              duckvep_file_access_t **access_out) {
    char problem[160];
    char message[256];
    duckdb_client_context context = NULL;
    duckdb_table_function_get_client_context(info, &context);
    *access_out = capture(context, problem, sizeof(problem));
    if (!*access_out) {
        snprintf(message, sizeof(message), "%s: %s", function_name, problem);
        duckdb_bind_set_error(info, message);
    }
    return *access_out != NULL;
}

bool duckvep_file_access_scalar_init(duckdb_init_info info, const char *function_name,
                                     duckvep_file_access_t **access_out) {
    char problem[160];
    char message[256];
    duckdb_client_context context = NULL;
    duckdb_scalar_function_init_get_client_context(info, &context);
    *access_out = capture(context, problem, sizeof(problem));
    if (!*access_out) {
        snprintf(message, sizeof(message), "%s: %s", function_name, problem);
        duckdb_scalar_function_init_set_error(info, message);
    }
    return *access_out != NULL;
}

static bool check_external_access(duckdb_client_context context, const char *function_name,
                                  const char *action_phrase, char *message, size_t capacity) {
    if (!context) {
        snprintf(message, capacity, "%s: DuckDB provided no client context", function_name);
        return false;
    }
    duckdb_value setting = duckdb_client_context_get_config_option(context, "enable_external_access", NULL);
    duckdb_destroy_client_context(&context);
    if (!setting || duckdb_is_null_value(setting)) {
        if (setting) duckdb_destroy_value(&setting);
        snprintf(message, capacity, "%s: could not read enable_external_access", function_name);
        return false;
    }
    const bool allowed = duckdb_get_bool(setting);
    duckdb_destroy_value(&setting);
    if (!allowed) {
        snprintf(message, capacity, "%s: %s, which is disabled while enable_external_access is false",
                 function_name, action_phrase);
    }
    return allowed;
}

bool duckvep_file_access_bind_external(duckdb_bind_info info, const char *function_name,
                                       const char *action_phrase) {
    char message[256];
    duckdb_client_context context = NULL;
    duckdb_table_function_get_client_context(info, &context);
    if (!check_external_access(context, function_name, action_phrase, message, sizeof(message))) {
        duckdb_bind_set_error(info, message);
        return false;
    }
    return true;
}

bool duckvep_file_access_scalar_external(duckdb_init_info info, const char *function_name,
                                         const char *action_phrase) {
    char message[256];
    duckdb_client_context context = NULL;
    duckdb_scalar_function_init_get_client_context(info, &context);
    if (!check_external_access(context, function_name, action_phrase, message, sizeof(message))) {
        duckdb_scalar_function_init_set_error(info, message);
        return false;
    }
    return true;
}

void duckvep_file_access_destroy(duckvep_file_access_t *access) {
    if (!access) return;
    duckvep_fs_route_destroy(access->route);
    duckdb_free(access);
}

void duckvep_file_access_delete(void *access) {
    duckvep_file_access_destroy((duckvep_file_access_t *)access);
}

bool duckvep_file_access_uses_duckdb(const duckvep_file_access_t *access) {
    return access && access->route != NULL;
}

int duckvep_file_access_remote_block_size(const duckvep_file_access_t *access) {
    return access ? access->remote_block_size : 0;
}

char *duckvep_file_access_route_path(const duckvep_file_access_t *access, const char *path) {
    return duckvep_fs_route_path(access ? access->route : NULL, path);
}

bool duckvep_file_access_error(const duckvep_file_access_t *access, const char *path,
                               char *message, size_t capacity) {
    return duckvep_fs_route_error(access ? access->route : NULL, path, message, capacity);
}

bool duckvep_file_access_file_size(const duckvep_file_access_t *access, const char *path,
                                   uint64_t *size_out, char *message, size_t capacity) {
    return duckvep_fs_route_file_size(access ? access->route : NULL, path, size_out, message, capacity);
}

bool duckvep_file_access_read_all(const duckvep_file_access_t *access, const char *path,
                                  void **bytes_out, size_t *length_out,
                                  char *message, size_t capacity) {
    return duckvep_fs_route_read_all(access ? access->route : NULL, path, bytes_out, length_out,
                                     message, capacity);
}

static char *reference_vfs_route_path(const void *ctx, const char *path) {
    return duckvep_file_access_route_path((const duckvep_file_access_t *)ctx, path);
}

static void reference_vfs_free_path(const void *ctx, char *path) {
    (void)ctx;
    duckdb_free(path);
}

static int reference_vfs_file_size(const void *ctx, const char *path, uint64_t *size_out,
                                   char *error, size_t error_size) {
    return duckvep_file_access_file_size((const duckvep_file_access_t *)ctx, path, size_out,
                                         error, error_size) ? 1 : 0;
}

static int reference_vfs_last_error(const void *ctx, const char *path,
                                    char *error, size_t error_size) {
    return duckvep_file_access_error((const duckvep_file_access_t *)ctx, path,
                                     error, error_size) ? 1 : 0;
}

bool duckvep_file_access_reference_vfs(const duckvep_file_access_t *access,
                                       duckvep_reference_vfs_t *vfs_out) {
    if (!vfs_out) return false;
    memset(vfs_out, 0, sizeof(*vfs_out));
    if (!duckvep_file_access_uses_duckdb(access)) return false;
    vfs_out->ctx = access;
    vfs_out->route_path = reference_vfs_route_path;
    vfs_out->free_path = reference_vfs_free_path;
    vfs_out->file_size = reference_vfs_file_size;
    vfs_out->last_error = reference_vfs_last_error;
    return true;
}
