library(tinytest)

info <- rduckvep_extension_info()
expect_true(file.exists(info$path))
expect_identical(
  info$extension_version,
  paste0("v", utils::packageDescription("Rduckvep")[["Config/DuckVEP/Version"]])
)
expect_identical(info$abi_type, "C_STRUCT")
expect_true(grepl("^v1\\.[0-9]+\\.[0-9]+$", info$duckdb_api_version))
expect_true(grepl("^[0-9a-f]{64}$", info$content_sha256))
expect_true(grepl("^[0-9a-f]{64}$", info$file_sha256))
expect_identical(info$signed, file.exists(file.path(dirname(info$path), "duckvep.pub")))

# A second signature of the same build changes the file, not its content identity.
bytes <- readBin(info$path, "raw", n = file.size(info$path))
scratch <- tempfile("duckvep-extension-info-")
dir.create(scratch)
resigned <- file.path(scratch, "resigned.duckdb_extension")
writeBin(Rduckvep:::duckvep_sign_extension_bytes(bytes)$bytes, resigned)
again <- rduckvep_extension_info(resigned)
footer_fields <- c("extension_version", "duckdb_api_version", "platform", "abi_type")
expect_identical(again[footer_fields], info[footer_fields])
expect_identical(again$content_sha256, info$content_sha256)
expect_false(identical(again$file_sha256, info$file_sha256))
expect_false(again$signed)

# One changed byte of the build changes the content identity.
edited <- file.path(scratch, "edited.duckdb_extension")
changed <- bytes
changed[[1L]] <- xor(changed[[1L]], as.raw(1L))
writeBin(changed, edited)
expect_false(identical(rduckvep_extension_info(edited)$content_sha256, info$content_sha256))

expect_error(rduckvep_extension_info(file.path(scratch, "missing")), "not available")
short <- file.path(scratch, "short.duckdb_extension")
writeBin(as.raw(1:4), short)
expect_error(rduckvep_extension_info(short), "Not a DuckDB extension artifact")
expect_error(rduckvep_extension_info(c(resigned, edited)), "extension_path must be one nonempty string")
unlink(scratch, recursive = TRUE)
