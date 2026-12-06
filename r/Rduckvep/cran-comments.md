# Rduckvep 2.0.0.0.1.0 — CRAN submission comments

## Test environments

* local Ubuntu 24.04.3 LTS, R 4.6.2 (x86_64-pc-linux-gnu), R `duckdb` 2.0.1:
  `R CMD check --as-cran`, manual and remote incoming checks included (0 errors, 0 warnings, 1 note: New submission)
* win-builder R-release (R 4.6.2 ucrt): 0 errors, 0 warnings, 1 note (New submission)
* win-builder R-devel (2026-11-17 r90926 ucrt): 0 errors, 0 warnings, 1 note (New submission)
* mac-builder r-release-macosx-arm64 (Apple M1, R 4.6.1): OK (0 errors, 0 warnings, 0 notes)

## R CMD check results

```
Status: 1 NOTE
0 errors | 0 warnings | 1 note
```

```
* checking CRAN incoming feasibility ... NOTE
New submission
```

The version `2.0.0.0.1.0` is the bundled extension version followed by the
package revision.

## Notes for the reviewer

* **New submission.** Rduckvep is the R front end of the DuckVEP DuckDB
  extension; no reverse dependencies.
* **Installed size.** 10.8 Mb, of which 9.8 Mb is `duckvep_extension`,
  the bundled extension sources and build artifact. `configure` compiles the
  vendored sources during package installation. It performs no network access
  and installs no system software. `SystemRequirements: cmake, GNU make, zlib`.
* **Bundled third-party code.** HTSlib sources are vendored under
  `inst/duckvep_extension/third_party`; copyright and licences are recorded in
  `inst/COPYRIGHT`.
* **Suggests.** `Rduckhts` is on CRAN; `tinytest` runs the test suite.
* **Runs offline.** Examples and tests use a small bundled model and require no
  network, reference FASTA or Ensembl data.
* **Licence.** GPL (>= 2), matching the bundled DuckVEP extension.
