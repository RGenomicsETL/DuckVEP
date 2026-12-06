# Canonical DuckDB extension metadata writer used by package configure and
# the retained command-line adapter in tools/append_extension_metadata.R.

duckvep_sign_extension_bytes <- function(raw_bytes) {
  n <- length(raw_bytes)
  if (n < 512L) {
    stop("Extension file is smaller than the 512-byte DuckDB metadata footer", call. = FALSE)
  }
  body <- raw_bytes[seq_len(n - 256L)]
  seg_size <- 1024L * 1024L
  starts <- seq.int(1L, length(body), by = seg_size)
  seg_digests <- unlist(lapply(starts, function(s) {
    e <- min(s + seg_size - 1L, length(body))
    as.raw(openssl::sha256(body[s:e]))
  }), use.names = FALSE)
  key <- openssl::rsa_keygen(2048L)
  sig <- openssl::signature_create(seg_digests, hash = openssl::sha256, key = key)
  if (length(sig) != 256L) {
    stop("Expected a 256-byte RSA-2048 signature", call. = FALSE)
  }
  pub_b64 <- openssl::base64_encode(openssl::write_der(as.list(key)$pubkey))
  list(bytes = c(body, sig), public_key = pub_b64)
}

duckvep_append_extension_metadata <- function(
  library_file,
  out_file,
  extension_name = "duckvep",
  duckdb_platform,
  duckdb_version,
  extension_version,
  abi_type = "C_STRUCT",
  public_key_file = NULL
) {
  required <- list(
    library_file = library_file,
    out_file = out_file,
    extension_name = extension_name,
    duckdb_platform = duckdb_platform,
    duckdb_version = duckdb_version,
    extension_version = extension_version,
    abi_type = abi_type
  )
  missing <- names(required)[vapply(
    required,
    function(x) {
      length(x) != 1L || is.na(x) || !nzchar(as.character(x))
    },
    logical(1)
  )]
  if (length(missing) > 0L) {
    stop(
      "Missing extension metadata value(s): ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  if (!file.exists(library_file)) {
    stop("Extension library not found: ", library_file, call. = FALSE)
  }

  pad32 <- function(value, name) {
    bytes <- charToRaw(as.character(value))
    if (length(bytes) > 32L) {
      stop(name, " exceeds the 32-byte extension metadata field", call. = FALSE)
    }
    c(bytes, raw(32L - length(bytes)))
  }

  out_tmp <- paste0(out_file, ".tmp")
  unlink(out_tmp)
  on.exit(unlink(out_tmp), add = TRUE)
  if (!file.copy(library_file, out_tmp, overwrite = TRUE)) {
    stop("Could not stage extension library: ", library_file, call. = FALSE)
  }

  con <- file(out_tmp, open = "ab")
  on.exit(try(close(con), silent = TRUE), add = TRUE)
  writeBin(as.raw(c(0x00, 0x93, 0x04, 0x10)), con, useBytes = TRUE)
  writeBin(charToRaw("duckdb_signature"), con, useBytes = TRUE)
  writeBin(as.raw(c(0x80, 0x04)), con, useBytes = TRUE)
  writeBin(pad32("", "field 8"), con, useBytes = TRUE)
  writeBin(pad32("", "field 7"), con, useBytes = TRUE)
  writeBin(pad32("", "field 6"), con, useBytes = TRUE)
  writeBin(pad32(abi_type, "ABI type"), con, useBytes = TRUE)
  writeBin(pad32(extension_version, "extension version"), con, useBytes = TRUE)
  writeBin(pad32(duckdb_version, "DuckDB API version"), con, useBytes = TRUE)
  writeBin(pad32(duckdb_platform, "DuckDB platform"), con, useBytes = TRUE)
  writeBin(pad32("4", "metadata magic"), con, useBytes = TRUE)
  writeBin(raw(256L), con, useBytes = TRUE)
  close(con)

  if (!is.null(public_key_file) && nzchar(public_key_file)) {
    unsigned_bytes <- readBin(out_tmp, "raw", n = file.info(out_tmp)$size)
    signed <- duckvep_sign_extension_bytes(unsigned_bytes)
    writeBin(signed$bytes, out_tmp, useBytes = TRUE)
    pub_tmp <- paste0(public_key_file, ".tmp")
    writeLines(signed$public_key, pub_tmp, useBytes = TRUE)
    if (file.exists(public_key_file)) unlink(public_key_file)
    if (!file.rename(pub_tmp, public_key_file)) {
      unlink(pub_tmp)
      stop("Could not publish extension public key: ", public_key_file, call. = FALSE)
    }
  }

  if (file.exists(out_file)) {
    unlink(out_file)
    if (file.exists(out_file)) {
      stop("Could not replace extension library: ", out_file, call. = FALSE)
    }
  }
  if (!file.rename(out_tmp, out_file)) {
    stop("Could not publish extension library: ", out_file, call. = FALSE)
  }
  invisible(out_file)
}
