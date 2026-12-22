rduckvep_min_duckdb_version <- "v2.0.0"

rduckvep_session_dir <- function(name) {
  file.path(tempdir(), "rduckvep", name)
}

rduckvep_parse_duckdb_version <- function(version, what) {
  clean <- sub("^v", "", trimws(as.character(version)))
  clean <- sub("-.*$", "", clean)
  if (!grepl("^[0-9]+\\.[0-9]+\\.[0-9]+$", clean)) {
    stop("Cannot parse ", what, ": ", version, call. = FALSE)
  }
  numeric_version(clean)
}

rduckvep_current_setting <- function(con, name) {
  DBI::dbGetQuery(
    con,
    paste0("SELECT current_setting(", as.character(DBI::dbQuoteString(con, name)), ") AS value")
  )$value[[1L]]
}

rduckvep_assert_engine_has_repositories <- function(con) {
  engine <- DBI::dbGetQuery(con, "SELECT library_version FROM pragma_version()")$library_version[[1L]]
  if (rduckvep_parse_duckdb_version(engine, "DuckDB engine version") <
      rduckvep_parse_duckdb_version(rduckvep_min_duckdb_version, "minimum DuckDB version")) {
    stop(
      "Rduckvep loads its signed extension from a DuckDB extension repository, which needs DuckDB ",
      rduckvep_min_duckdb_version, " or later; this connection runs DuckDB ", engine, ".",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

rduckvep_repository_version_dir <- function(library_version, source_id) {
  if (grepl("-dev", library_version, fixed = TRUE)) {
    source_id
  } else {
    sub("^v?", "v", library_version)
  }
}

rduckvep_stage_repository <- function(con, extension_path) {
  version <- DBI::dbGetQuery(con, "SELECT library_version, source_id FROM pragma_version()")
  version_dir <- rduckvep_repository_version_dir(version$library_version[[1L]], version$source_id[[1L]])
  platform <- DBI::dbGetQuery(con, "PRAGMA platform")$platform[[1L]]
  dir.create(rduckvep_session_dir(""), recursive = TRUE, showWarnings = FALSE)
  prefix <- tempfile("repository-", tmpdir = rduckvep_session_dir(""))
  target_dir <- file.path(prefix, version_dir, platform)
  if (!dir.create(target_dir, recursive = TRUE, showWarnings = FALSE) ||
      !file.copy(extension_path, file.path(target_dir, "duckvep.duckdb_extension"))) {
    unlink(prefix, recursive = TRUE)
    stop("Failed to stage the Rduckvep extension repository under ", prefix, call. = FALSE)
  }
  normalizePath(prefix, mustWork = TRUE)
}

# duckdb-r 2.0.x classifies CREATE EXTENSION REPOSITORY as a LOAD statement
# and coerces its result row to a row count, warning "NAs introduced by coercion".
rduckvep_create_repository <- function(con, sql) {
  withCallingHandlers(
    DBI::dbExecute(con, sql),
    warning = function(w) {
      call <- conditionCall(w)
      if (identical(conditionMessage(w), "NAs introduced by coercion") &&
          is.call(call) && identical(call[[1L]], quote(duckdb_post_execute))) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

rduckvep_run_cleanup <- function(steps) {
  failure <- NULL
  for (step in steps) {
    result <- tryCatch({ step(); NULL }, error = function(e) e)
    if (is.null(failure)) failure <- result
  }
  if (!is.null(failure)) stop(failure)
  invisible(NULL)
}

rduckvep_read_public_key <- function(extension_path) {
  pub_path <- file.path(dirname(extension_path), "duckvep.pub")
  if (!file.exists(pub_path)) return(NULL)
  key <- readLines(pub_path, warn = FALSE)
  if (length(key) != 1L || !grepl("^[A-Za-z0-9+/]+=*$", key)) {
    stop("The installed Rduckvep public key is malformed: ", pub_path, call. = FALSE)
  }
  key
}

rduckvep_load_from_repository <- function(con, extension_path, public_key, home_registry = FALSE) {
  rduckvep_assert_engine_has_repositories(con)
  access <- rduckvep_current_setting(con, "allow_extension_repositories")
  if (access %in% c("forbidden", "hosts_only")) {
    stop(
      "This connection does not allow a local extension repository ",
      "(allow_extension_repositories = '", access, "'), ",
      "so Rduckvep cannot load its signed extension.",
      call. = FALSE
    )
  }
  if (!nzchar(rduckvep_current_setting(con, "extension_repository_directory")) && !isTRUE(home_registry)) {
    stop(
      "This connection keeps extension repository records in ~/.duckdb/extension_repositories. ",
      "Open it with duckdb::duckdb(config = rduckvep_duckdb_config()), or pass home_registry = TRUE ",
      "to let rduckvep_load() write a record there while loading the extension.",
      call. = FALSE
    )
  }
  if (!identical(access, "allowed")) {
    DBI::dbExecute(con, "SET allow_extension_repositories = 'allowed'")
  }

  prefix <- rduckvep_stage_repository(con, extension_path)
  repository <- gsub("[^a-z0-9_]", "_", tolower(paste0("rduckvep_", basename(prefix))))
  install_dir <- file.path(rduckvep_session_dir("extensions"), repository)
  dir.create(install_dir, recursive = TRUE, showWarnings = FALSE)
  extension_directory <- rduckvep_current_setting(con, "extension_directory")
  on.exit(rduckvep_run_cleanup(list(
    function() DBI::dbExecute(con, sprintf("DROP EXTENSION REPOSITORY IF EXISTS %s", repository)),
    function() DBI::dbExecute(con, paste("SET extension_directory =", as.character(DBI::dbQuoteString(con, extension_directory)))),
    function() unlink(prefix, recursive = TRUE),
    function() if (identical(.Platform$OS.type, "unix")) unlink(install_dir, recursive = TRUE)
  )), add = TRUE)

  rduckvep_create_repository(
    con,
    sprintf(
      "CREATE EXTENSION REPOSITORY %s WITH PREFIX %s USING PUBLIC KEY %s",
      repository,
      as.character(DBI::dbQuoteString(con, prefix)),
      as.character(DBI::dbQuoteString(con, public_key))
    )
  )
  DBI::dbExecute(con, paste("SET extension_directory =", as.character(DBI::dbQuoteString(con, install_dir))))
  DBI::dbExecute(con, sprintf("FORCE INSTALL duckvep FROM %s", repository))
  DBI::dbExecute(con, sprintf("LOAD duckvep FROM %s", repository))
  invisible(con)
}

rduckvep_load_artifact <- function(con, path, home_registry = FALSE) {
  pub_key <- rduckvep_read_public_key(path)
  if (!is.null(pub_key)) {
    return(rduckvep_load_from_repository(con, path, pub_key, home_registry = home_registry))
  }
  DBI::dbExecute(con, paste("LOAD", as.character(DBI::dbQuoteString(con, path))))
  invisible(con)
}

duckvep_stable_artifacts <- function(root, platform) {
  if (!nzchar(root) || !dir.exists(root)) return(character())
  paths <- file.path(list.dirs(root, recursive = FALSE), "duckvep.duckdb_extension")
  paths <- sort(paths[file.exists(paths)])
  stable <- vapply(paths, function(path) {
    footer <- tryCatch(duckvep_read_extension_footer(path), error = function(e) NULL)
    !is.null(footer) && identical(footer$platform, platform) &&
      identical(footer$abi_type, "C_STRUCT") &&
      grepl("^v1\\.[0-9]+\\.[0-9]+$", footer$duckdb_api_version)
  }, logical(1))
  paths[stable]
}

# The metadata fields of a DuckDB extension footer, or NULL when the file is
# shorter than the 512-byte footer or does not carry the footer magic.
duckvep_read_extension_footer <- function(path) {
  size <- file.size(path)
  if (is.na(size) || size < 512) return(NULL)
  con <- file(path, "rb")
  on.exit(close(con))
  seek(con, where = -512, origin = "end")
  footer <- readBin(con, "raw", n = 512L)
  if (length(footer) != 512L) return(NULL)
  field <- function(i) {
    bytes <- footer[seq.int((i - 1L) * 32L + 1L, i * 32L)]
    rawToChar(bytes[bytes != as.raw(0L)])
  }
  if (!identical(field(8L), "4")) return(NULL)
  list(extension_version = field(5L), duckdb_api_version = field(6L),
       platform = field(7L), abi_type = field(4L))
}

# The bundled artifact built for the installed duckdb version.
rduckvep_bundled_artifact <- function() {
  file.path(system.file("duckvep_extension", "artifacts", package = "Rduckvep"),
            paste0("v", as.character(utils::packageVersion("duckdb"))),
            "duckvep.duckdb_extension")
}

#' Identity of a DuckVEP extension artifact
#'
#' The bundled extension is signed when the package is installed, with a key
#' made for that installation. Two installations of the same source therefore
#' hold artifacts whose bytes differ in the 256-byte signature at the end of
#' the file. `content_sha256` is the SHA-256 of the artifact without that
#' signature: it is equal for equal builds, so it is the value to record as
#' the identity of the annotation code. `file_sha256` identifies one installed
#' file.
#'
#' @param extension_path Optional extension artifact. When `NULL`, the bundled
#'   artifact built for the installed duckdb version.
#' @return A list with `path`; `extension_version`, `duckdb_api_version`,
#'   `platform` and `abi_type` from the artifact footer; `signed`, `TRUE` when
#'   the public key of the installation is beside the artifact;
#'   `content_sha256`; and `file_sha256`.
#' @export
rduckvep_extension_info <- function(extension_path = NULL) {
  if (is.null(extension_path)) {
    extension_path <- rduckvep_bundled_artifact()
  } else {
    .duckvep_check_strings(extension_path = extension_path)
  }
  if (!file.exists(extension_path)) {
    stop("DuckVEP artifact for installed DuckDB is not available", call. = FALSE)
  }
  footer <- duckvep_read_extension_footer(extension_path)
  if (is.null(footer)) {
    stop("Not a DuckDB extension artifact: ", extension_path, call. = FALSE)
  }
  bytes <- readBin(extension_path, "raw", n = file.size(extension_path))
  sha256 <- function(x) paste(as.character(openssl::sha256(x)), collapse = "")
  c(
    list(path = normalizePath(extension_path, mustWork = TRUE)),
    footer,
    list(
      signed = !is.null(rduckvep_read_public_key(extension_path)),
      content_sha256 = sha256(bytes[seq_len(length(bytes) - 256L)]),
      file_sha256 = sha256(bytes)
    )
  )
}

#' DuckDB configuration for loading the signed Rduckvep extension
#'
#' Returns `config` with the settings required for [rduckvep_load()] to load
#' the installation-signed DuckVEP extension through a local DuckDB extension
#' repository under [tempdir()], without enabling unsigned extensions and
#' without writing to `~/.duckdb/extension_repositories`.
#'
#' @param config Optional named list of additional DuckDB configuration options.
#'   User-supplied entries are preserved.
#' @return A named list suitable for the `config` argument of [duckdb::duckdb()].
#' @export
rduckvep_duckdb_config <- function(config = list()) {
  if (!is.list(config) || (length(config) && (is.null(names(config)) || !all(nzchar(names(config)))))) {
    stop("config must be a named list", call. = FALSE)
  }
  defaults <- list(
    allow_extension_repositories = "allowed",
    extension_repository_directory = rduckvep_session_dir("registry"),
    autoinstall_known_extensions = "false",
    autoload_known_extensions = "false"
  )
  c(config, defaults[setdiff(names(defaults), names(config))])
}

#' Load the bundled DuckVEP extension
#' @param con An open DuckDB connection (for example opened with
#'   `duckdb::duckdb(config = rduckvep_duckdb_config())`).
#' @param extension_path Optional locally built extension artifact. When `NULL`,
#'   the installation-signed bundled extension is loaded through a local DuckDB
#'   extension repository with signature verification enabled.
#' @param home_registry `TRUE` to allow a temporary repository record below
#'   `~/.duckdb/extension_repositories` on a connection opened without
#'   [rduckvep_duckdb_config()].
#' @details If an exact-version artifact is unavailable, the loader tries bundled
#'   stable v1 artifacts for the same DuckDB platform. DuckDB checks their API
#'   compatibility. Version-locked artifacts are not used as fallbacks.
#' @return Invisibly, the connection.
#' @importFrom DBI dbConnect dbDisconnect dbExecute dbGetQuery dbQuoteIdentifier dbQuoteString dbExistsTable
#' @export
rduckvep_load <- function(con, extension_path = NULL, home_registry = FALSE) {
  if (!is.null(extension_path)) {
    if (length(extension_path) == 0L || !nzchar(extension_path) || !file.exists(extension_path)) {
      stop("DuckVEP artifact for installed DuckDB is not available", call. = FALSE)
    }
    return(rduckvep_load_artifact(con, extension_path, home_registry = home_registry))
  }
  root <- system.file("duckvep_extension", "artifacts", package = "Rduckvep")
  exact <- rduckvep_bundled_artifact()
  if (nzchar(root) && file.exists(exact)) {
    return(rduckvep_load_artifact(con, exact, home_registry = home_registry))
  }
  platform <- DBI::dbGetQuery(con, "PRAGMA platform")$platform[[1L]]
  candidates <- duckvep_stable_artifacts(root, platform)
  if (length(candidates) == 0L) {
    stop("DuckVEP artifact for installed DuckDB is not available", call. = FALSE)
  }
  for (candidate in candidates) {
    result <- tryCatch(
      rduckvep_load_artifact(con, candidate, home_registry = home_registry),
      error = identity
    )
    if (!inherits(result, "error")) return(invisible(con))
  }
  stop("No compatible stable DuckVEP artifact could be loaded: ", conditionMessage(result), call. = FALSE)
}

#' Open DuckDB with DuckVEP loaded
#' @param dbdir Database path, or `:memory:`.
#' @param extension_path Optional locally built extension artifact. When `NULL`,
#'   the bundled signed extension is loaded without enabling unsigned extensions.
#' @param config Optional named list of additional DuckDB configuration options,
#'   completed by [rduckvep_duckdb_config()]. For example
#'   `list(allow_unsigned_extensions = "true")` lets the same connection also
#'   load an unsigned extension, and `list(threads = "4")` bounds its threads.
#' @return A DBI connection. Disconnect with `shutdown = TRUE`.
#' @export
rduckvep_connect <- function(dbdir = ":memory:", extension_path = NULL, config = list()) {
  config <- rduckvep_duckdb_config(config)
  if (!is.null(extension_path) && is.null(rduckvep_read_public_key(extension_path))) {
    config$allow_unsigned_extensions <- "true"
  }
  args <- list(dbdir = dbdir, config = config)
  supported <- names(formals(duckdb::duckdb))
  if ("allow_extensions" %in% supported) args$allow_extensions <- TRUE
  if ("shared_home" %in% supported) args$shared_home <- FALSE
  con <- DBI::dbConnect(do.call(duckdb::duckdb, args))
  tryCatch(rduckvep_load(con, extension_path), error = function(error) {
    DBI::dbDisconnect(con, shutdown = TRUE)
    stop(error)
  })
  con
}
