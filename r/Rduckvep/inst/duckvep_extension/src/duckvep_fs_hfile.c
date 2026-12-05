/*
 * htslib hFILE backend over the DuckDB file system.
 */
#include "duckvep_fs_hfile.h"
#include "kernel/src/duckvep_budget.h"

#include <errno.h>
#include <inttypes.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <sys/types.h>

#include "hfile_internal.h"
#include "htslib/hfile.h"

DUCKDB_EXTENSION_EXTERN

#define DUCKVEPFS_SCHEME "duckvepfs"
#define DUCKVEPFS_PREFIX DUCKVEPFS_SCHEME ":"

struct duckvep_fs_route {
    uint64_t id;
    duckdb_client_context context;
    /* Guarded by routes_lock. */
    size_t open_files;
    bool ended;
    char *error_path;
    char *error_message;
    struct duckvep_fs_route *next;
};

typedef struct {
    hFILE base;
    duckdb_file_handle handle;
    duckvep_fs_route_t *route;
    char *path;
} hFILE_duckvepfs;

static pthread_mutex_t routes_lock = PTHREAD_MUTEX_INITIALIZER;
static duckvep_fs_route_t *routes = NULL;
static uint64_t next_route_id = 1u;

static char *copy_text(const char *text) {
    const size_t length = strlen(text);
    char *copy = duckdb_malloc(length + 1u);
    if (copy) {
        memcpy(copy, text, length + 1u);
    }
    return copy;
}

static void route_free(duckvep_fs_route_t *route) {
    duckdb_destroy_client_context(&route->context);
    duckdb_free(route->error_path);
    duckdb_free(route->error_message);
    duckdb_free(route);
}

static duckvep_fs_route_t *route_acquire(uint64_t id) {
    duckvep_fs_route_t *found = NULL;
    pthread_mutex_lock(&routes_lock);
    for (duckvep_fs_route_t *route = routes; route; route = route->next) {
        if (route->id == id) {
            route->open_files++;
            found = route;
            break;
        }
    }
    pthread_mutex_unlock(&routes_lock);
    return found;
}

static void route_release(duckvep_fs_route_t *route) {
    pthread_mutex_lock(&routes_lock);
    route->open_files--;
    const bool unused = route->ended && route->open_files == 0u;
    pthread_mutex_unlock(&routes_lock);
    if (unused) {
        route_free(route);
    }
}

static void format_error_data(duckdb_error_data error, char *message, size_t capacity) {
    const char *text = error ? duckdb_error_data_message(error) : NULL;
    if (message && capacity > 0u) {
        snprintf(message, capacity, "%s",
                 (text && text[0]) ? text : "the DuckDB file system reported no detail");
    }
    if (error) {
        duckdb_destroy_error_data(&error);
    }
}

static void route_record_error(duckvep_fs_route_t *route, const char *path, duckdb_error_data error) {
    const char *text = error ? duckdb_error_data_message(error) : NULL;
    char *message = copy_text((text && text[0]) ? text : "the DuckDB file system reported no detail");
    char *failed_path = copy_text(path);
    if (error) {
        duckdb_destroy_error_data(&error);
    }
    if (!message || !failed_path) {
        duckdb_free(message);
        duckdb_free(failed_path);
        return;
    }
    pthread_mutex_lock(&routes_lock);
    char *old_message = route->error_message;
    char *old_path = route->error_path;
    route->error_message = message;
    route->error_path = failed_path;
    pthread_mutex_unlock(&routes_lock);
    duckdb_free(old_message);
    duckdb_free(old_path);
}

static ssize_t duckvepfs_read(hFILE *file, void *buffer, size_t nbytes) {
    hFILE_duckvepfs *fp = (hFILE_duckvepfs *)file;
    const int64_t wanted = nbytes > (size_t)INT64_MAX ? INT64_MAX : (int64_t)nbytes;
    const int64_t got = duckdb_file_handle_read(fp->handle, buffer, wanted);
    if (got < 0) {
        route_record_error(fp->route, fp->path, duckdb_file_handle_error_data(fp->handle));
        errno = EIO;
        return -1;
    }
    return (ssize_t)got;
}

static ssize_t duckvepfs_write(hFILE *file, const void *buffer, size_t nbytes) {
    (void)file;
    (void)buffer;
    (void)nbytes;
    errno = EROFS;
    return -1;
}

static off_t duckvepfs_seek(hFILE *file, off_t offset, int whence) {
    hFILE_duckvepfs *fp = (hFILE_duckvepfs *)file;
    int64_t origin = 0;
    if (whence == SEEK_CUR) {
        origin = duckdb_file_handle_tell(fp->handle);
    } else if (whence == SEEK_END) {
        origin = duckdb_file_handle_size(fp->handle);
    } else if (whence != SEEK_SET) {
        errno = EINVAL;
        return -1;
    }
    if (origin < 0) {
        route_record_error(fp->route, fp->path, duckdb_file_handle_error_data(fp->handle));
        errno = EIO;
        return -1;
    }
    const int64_t delta = (int64_t)offset;
    if ((delta > 0 && origin > INT64_MAX - delta) || (delta < 0 && origin < -delta)) {
        errno = EINVAL;
        return -1;
    }
    const int64_t target = origin + delta;
    if (duckdb_file_handle_seek(fp->handle, target) != DuckDBSuccess) {
        route_record_error(fp->route, fp->path, duckdb_file_handle_error_data(fp->handle));
        errno = EIO;
        return -1;
    }
    return (off_t)target;
}

static int duckvepfs_flush(hFILE *file) {
    (void)file;
    return 0;
}

static int duckvepfs_close(hFILE *file) {
    hFILE_duckvepfs *fp = (hFILE_duckvepfs *)file;
    int status = 0;
    if (duckdb_file_handle_close(fp->handle) != DuckDBSuccess) {
        route_record_error(fp->route, fp->path, duckdb_file_handle_error_data(fp->handle));
        status = -1;
    }
    duckdb_destroy_file_handle(&fp->handle);
    route_release(fp->route);
    duckdb_free(fp->path);
    if (status < 0) {
        errno = EIO;
    }
    return status;
}

static const struct hFILE_backend duckvepfs_backend = {
    duckvepfs_read, duckvepfs_write, duckvepfs_seek, duckvepfs_flush, duckvepfs_close,
};

static const char *parse_routed_name(const char *name, uint64_t *id) {
    const size_t prefix_length = sizeof(DUCKVEPFS_PREFIX) - 1u;
    if (strncmp(name, DUCKVEPFS_PREFIX, prefix_length) != 0) {
        return NULL;
    }
    const char *cursor = name + prefix_length;
    uint64_t value = 0u;
    if (*cursor < '0' || *cursor > '9') {
        return NULL;
    }
    for (; *cursor >= '0' && *cursor <= '9'; cursor++) {
        const uint64_t digit = (uint64_t)(*cursor - '0');
        if (value > (UINT64_MAX - digit) / 10u) {
            return NULL;
        }
        value = value * 10u + digit;
    }
    if (*cursor != ':' || cursor[1] == '\0') {
        return NULL;
    }
    *id = value;
    return cursor + 1;
}

static duckdb_file_handle open_duckdb_read_handle(duckvep_fs_route_t *route, const char *path,
                                                  char *message, size_t capacity) {
    duckdb_file_handle handle = NULL;
    duckdb_file_open_options options = duckdb_create_file_open_options();
    duckdb_file_system file_system = duckdb_client_context_get_file_system(route->context);
    if (!options || !file_system) {
        if (message && capacity > 0u) {
            snprintf(message, capacity, "out of memory opening file through DuckDB file system");
        }
    } else if (duckdb_file_open_options_set_flag(options, DUCKDB_FILE_FLAG_READ, true) != DuckDBSuccess) {
        if (message && capacity > 0u) {
            snprintf(message, capacity, "could not set DuckDB read flag");
        }
    } else if (duckdb_file_system_open(file_system, path, options, &handle) != DuckDBSuccess) {
        duckdb_error_data err = duckdb_file_system_error_data(file_system);
        if (message && capacity > 0u) {
            format_error_data(err, message, capacity);
        } else {
            route_record_error(route, path, err);
        }
        handle = NULL;
    }
    duckdb_destroy_file_open_options(&options);
    duckdb_destroy_file_system(&file_system);
    return handle;
}

static hFILE *duckvepfs_open(const char *name, const char *mode) {
    uint64_t id = 0u;
    const char *path = parse_routed_name(name, &id);
    if (!path) {
        errno = EINVAL;
        return NULL;
    }
    if (strchr(mode, 'w') || strchr(mode, 'a') || strchr(mode, '+')) {
        errno = EROFS;
        return NULL;
    }
    duckvep_fs_route_t *route = route_acquire(id);
    if (!route) {
        errno = ENOENT;
        return NULL;
    }

    int failure = EIO;
    char *path_copy = copy_text(path);
    duckdb_file_handle handle = NULL;
    if (!path_copy) {
        failure = ENOMEM;
    } else {
        handle = open_duckdb_read_handle(route, path, NULL, 0u);
    }

    hFILE_duckvepfs *fp = NULL;
    if (handle) {
        fp = (hFILE_duckvepfs *)hfile_init(sizeof(*fp), mode, 0u);
        if (!fp) {
            failure = ENOMEM;
            duckdb_file_handle_close(handle);
            duckdb_destroy_file_handle(&handle);
        }
    }
    if (!fp) {
        duckdb_free(path_copy);
        route_release(route);
        errno = failure;
        return NULL;
    }
    fp->handle = handle;
    fp->route = route;
    fp->path = path_copy;
    fp->base.backend = &duckvepfs_backend;
    return &fp->base;
}

static int duckvepfs_is_remote(const char *name) {
    (void)name;
    return 1;
}

static const struct hFILE_scheme_handler duckvepfs_handler = {
    duckvepfs_open, duckvepfs_is_remote, "DuckVEP DuckDB file system", 50, NULL,
};

bool register_duckvep_fs_hfile_backend(void) {
    const char *listed[1];
    int n_listed = 0;
    if (hfile_list_schemes(NULL, listed, &n_listed) < 0) {
        return false;
    }
    hfile_add_scheme_handler(DUCKVEPFS_SCHEME, &duckvepfs_handler);
    return true;
}

duckvep_fs_route_t *duckvep_fs_route_create(duckdb_client_context context) {
    duckvep_fs_route_t *created = duckdb_malloc(sizeof(*created));
    if (!created) {
        duckdb_destroy_client_context(&context);
        return NULL;
    }
    memset(created, 0, sizeof(*created));
    created->context = context;
    pthread_mutex_lock(&routes_lock);
    created->id = next_route_id++;
    created->next = routes;
    routes = created;
    pthread_mutex_unlock(&routes_lock);
    return created;
}

void duckvep_fs_route_destroy(duckvep_fs_route_t *route) {
    if (!route) {
        return;
    }
    pthread_mutex_lock(&routes_lock);
    for (duckvep_fs_route_t **link = &routes; *link; link = &(*link)->next) {
        if (*link == route) {
            *link = route->next;
            break;
        }
    }
    route->ended = true;
    const bool unused = route->open_files == 0u;
    pthread_mutex_unlock(&routes_lock);
    if (unused) {
        route_free(route);
    }
}

char *duckvep_fs_route_path(const duckvep_fs_route_t *route, const char *path) {
    if (!path) {
        return NULL;
    }
    if (!route) {
        return copy_text(path);
    }
    const size_t path_length = strlen(path);
    const size_t prefix_capacity = sizeof(DUCKVEPFS_PREFIX) + 21u;
    if (path_length > SIZE_MAX - prefix_capacity) {
        return NULL;
    }
    char *name = duckdb_malloc(prefix_capacity + path_length);
    if (name) {
        snprintf(name, prefix_capacity + path_length, DUCKVEPFS_PREFIX "%" PRIu64 ":%s",
                 route->id, path);
    }
    return name;
}

bool duckvep_fs_route_error(duckvep_fs_route_t *route, const char *path,
                            char *message, size_t capacity) {
    bool found = false;
    if (capacity > 0u) {
        message[0] = '\0';
    }
    if (!route || !path || capacity == 0u) {
        return false;
    }
    pthread_mutex_lock(&routes_lock);
    if (route->error_path && strcmp(route->error_path, path) == 0) {
        snprintf(message, capacity, "%s", route->error_message);
        found = true;
    }
    pthread_mutex_unlock(&routes_lock);
    return found;
}

bool duckvep_fs_route_file_size(duckvep_fs_route_t *route, const char *path,
                                uint64_t *size_out, char *message, size_t capacity) {
    if (size_out) *size_out = 0u;
    if (message && capacity > 0u) message[0] = '\0';
    if (!route || !path || !size_out) return false;
    duckdb_file_handle handle = open_duckdb_read_handle(route, path, message, capacity);
    if (!handle) return false;
    const int64_t size = duckdb_file_handle_size(handle);
    if (size < 0) {
        format_error_data(duckdb_file_handle_error_data(handle), message, capacity);
        duckdb_file_handle_close(handle);
        duckdb_destroy_file_handle(&handle);
        return false;
    }
    (void)duckdb_file_handle_close(handle);
    duckdb_destroy_file_handle(&handle);
    *size_out = (uint64_t)size;
    return true;
}

bool duckvep_fs_route_read_all(duckvep_fs_route_t *route, const char *path,
                               void **bytes_out, size_t *length_out,
                               char *message, size_t capacity) {
    if (bytes_out) *bytes_out = NULL;
    if (length_out) *length_out = 0u;
    if (message && capacity > 0u) message[0] = '\0';
    if (!route || !path || !bytes_out || !length_out) return false;

    duckdb_file_handle handle = open_duckdb_read_handle(route, path, message, capacity);
    if (!handle) return false;

    const int64_t size = duckdb_file_handle_size(handle);
    if (size < 0 || (uint64_t)size > SIZE_MAX) {
        format_error_data(duckdb_file_handle_error_data(handle), message, capacity);
        duckdb_file_handle_close(handle);
        duckdb_destroy_file_handle(&handle);
        return false;
    }
    const size_t total = (size_t)size;
    unsigned char *buffer = duckvep_budget_malloc(DUCKVEP_OWNER_MODEL, total ? total : 1u);
    if (!buffer) {
        if (message && capacity > 0u) {
            snprintf(message, capacity, "the file does not fit the native budget");
        }
        duckdb_file_handle_close(handle);
        duckdb_destroy_file_handle(&handle);
        return false;
    }

    size_t offset = 0u;
    while (offset < total) {
        size_t chunk = total - offset;
        if (chunk > (size_t)(64u * 1024u * 1024u)) {
            chunk = 64u * 1024u * 1024u;
        }
        const int64_t got = duckdb_file_handle_read(handle, buffer + offset, (int64_t)chunk);
        if (got <= 0) {
            if (got < 0) {
                format_error_data(duckdb_file_handle_error_data(handle), message, capacity);
            } else if (message && capacity > 0u) {
                snprintf(message, capacity, "unexpected end of file while reading through DuckDB file system");
            }
            duckvep_budget_free(buffer);
            duckdb_file_handle_close(handle);
            duckdb_destroy_file_handle(&handle);
            return false;
        }
        offset += (size_t)got;
    }

    if (duckdb_file_handle_close(handle) != DuckDBSuccess) {
        format_error_data(duckdb_file_handle_error_data(handle), message, capacity);
        duckvep_budget_free(buffer);
        duckdb_destroy_file_handle(&handle);
        return false;
    }
    duckdb_destroy_file_handle(&handle);
    *bytes_out = buffer;
    *length_out = total;
    return true;
}
