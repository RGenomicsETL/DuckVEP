# Installing and Building DuckVEP

## Signed extension repository (DuckDB 2.0+)

Prebuilt, signed binaries are published through the [`RGenomicsETL/duckdb-extensions`](https://rgenomicsetl.github.io/duckdb-extensions/) repository with no `-unsigned` flag required:

```sql
SET allow_extension_repositories = 'allowed';
CREATE EXTENSION REPOSITORY rgenomicsetl
  WITH PREFIX 'https://rgenomicsetl.github.io/duckdb-extensions/dev';
INSTALL AND LOAD duckvep FROM rgenomicsetl;
```

Use `https://rgenomicsetl.github.io/duckdb-extensions/stable` for tagged releases or `.../dev` for `main` snapshots.

## Building from source

DuckVEP builds with the DuckDB extension toolchain: a C11 compiler, CMake, Python 3 and Git. htslib and cgranges are vendored as submodules.

```sh
git clone --recurse-submodules https://github.com/RGenomicsETL/DuckVEP
cd DuckVEP
make configure release
```

The extension is `build/release/duckvep.duckdb_extension`. Load a local unsigned build with:

```sh
duckdb -unsigned -c "LOAD 'build/release/duckvep.duckdb_extension'"
```

`make test_release` runs the SQL tests against that build. `make test-duckvep-kernel` runs the kernel unit and property tests, which need no DuckDB.

The R package builds the same sources: `Rscript r/Rduckvep/bootstrap.R .` copies them into `r/Rduckvep/inst`, and `R CMD build r/Rduckvep` makes the source package.

[docs/v2-host.md](v2-host.md) describes the build for DuckDB 2.0.0's C API v2.
