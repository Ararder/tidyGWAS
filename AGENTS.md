# AGENTS.md — tidyGWAS

## Overview

`tidyGWAS` is an R package for cleaning and harmonizing GWAS summary
statistics with minimal filtering. It validates and lifts variants
against Apache Arrow parquet references (`dbSNP155`, `dbSNP157_indels`,
`EAF_REF_1KG`, `refsnp-merged`, and `ancestry_data.parquet`), outputting
dual-build (GRCh37 + GRCh38) hive-partitioned Arrow datasets.

## Required Workflow

Run these checks before proposing or merging code changes (never edit
`man/*.Rd` manually):

``` bash
# Local R
Rscript -e "devtools::load_all()"
Rscript -e "devtools::document()"
Rscript -e "devtools::test()"
Rscript -e "devtools::check()"

# Inside Apptainer container (uses TIDYGWAS_SIF / gitignored .env.local if present)
./scripts/run_in_container.sh test            # full unit test suite
./scripts/run_in_container.sh test dbsnp      # filtered test file
./scripts/run_in_container.sh document        # devtools::document()
./scripts/run_in_container.sh check           # devtools::check()
./scripts/run_in_container.sh eval --smoke    # fixture evaluation scorecard
./scripts/run_in_container.sh eval --manifest <manifest.yml>
./scripts/run_in_container.sh refresh-sif     # pull docker://arvhar/tidygwas:latest
```

### Environment Variables (optional, or set in gitignored `.env.local`)

- `TIDYGWAS_FULL_DBSNP` — path to full ~25 GB `dbSNP155` directory
  (default in local tests: `~/Downloads/dbSNP155`).
- `TIDYGWAS_SIF` — path to Apptainer `.sif` built from
  `docker://arvhar/tidygwas:latest`.
- `TIDYGWAS_EVAL_DATA` / `TIDYGWAS_EVAL_OUT` — directories for real-data
  evaluation inputs and run scorecards.
- `TIDYGWAS_THREADS` — concurrency cap forwarded to `OMP_NUM_THREADS`,
  `OPENBLAS_NUM_THREADS`, `ARROW_NUM_THREADS`, and
  `R_DATATABLE_NUM_THREADS` (default: `8`).

## Testing & Evaluation (`testthat` 3e)

Follow *R Packages (2e)* and `testthat` 3rd Edition conventions:

1.  **File layout:**
    - Mirror source files 1:1: `R/<name>.R` ↔︎
      `tests/testthat/test-<name>.R`.
    - Put reusable test helpers, custom expectations, and `skip_if_*()`
      functions in `tests/testthat/helper-*.R` (sourced by both
      `devtools::load_all()` and `devtools::test()`).
    - Reserve `tests/testthat/setup.R` strictly for batch-test-only side
      effects (always paired with `withr::defer(..., teardown_env())`);
      do not add new mutable global variables there.
    - Store static test fixtures in `tests/testthat/fixtures/` alongside
      a reproducible `make-*.R` script and load them via
      `testthat::test_path("fixtures", ...)`.
2.  **Test hygiene & assertions:**
    - Keep every `test_that()` block self-contained with behavior-driven
      titles; manage temporary files, options, and env vars with
      [`withr::local_tempdir()`](https://withr.r-lib.org/reference/with_tempfile.html),
      [`withr::local_tempfile()`](https://withr.r-lib.org/reference/with_tempfile.html),
      [`withr::local_options()`](https://withr.r-lib.org/reference/with_options.html),
      and
      [`withr::local_envvar()`](https://withr.r-lib.org/reference/with_envvar.html)
      (avoid bare [`tempfile()`](https://rdrr.io/r/base/tempfile.html)).
    - Assert scientific invariants (exact surviving IDs/counts,
      allele–Beta–EAF alignment, row conservation
      `input == kept + logged removals`, output schema, no unintended
      row multiplication) using precise matchers (`expect_equal()`,
      `expect_identical()`, `expect_named()`,
      `expect_error(..., class = ...)`) — not merely
      `expect_no_error()`.
    - Use `expect_snapshot()` for complex `cli` errors, warnings, or
      formatted summaries.
3.  **Two-tier execution:**
    - **Tier 1 (fast unit & contract tests — CI + local):** Bundled ~27
      MB fixture (`tests/testthat/fixtures/dbSNP155`) plus minimal
      synthetic truth-table fixtures.
    - **Tier 2 (real-data integration & benchmark battery):** Enabled
      when `TIDYGWAS_FULL_DBSNP` points to the full ~25 GB `dbSNP155`
      dataset. Evaluates end-to-end
      [`tidyGWAS()`](https://ararder.github.io/tidyGWAS/reference/tidyGWAS.md)
      across curated real GWAS sumstats via `scripts/eval_pipeline.R`,
      reporting invariants, wall time, and peak RSS against baselines.
      Any intentional baseline shift must be justified in the PR
      description.

## Code Architecture

### Core Pipeline (`R/tidyGWAS.R`)

[`tidyGWAS()`](https://ararder.github.io/tidyGWAS/reference/tidyGWAS.md)
orchestrates: 1. Input parsing (`R/parse_input.R`, `R/gwas-catalog.R`,
`R/rewrite-gwas-catalog.R`, `R/rest-gwas-catalog.R`, `R/open-targets.R`)
2. Column name detection & standardization (`R/column_names.R`,
`R/guess-column-names.R`) 3. NA/duplication/indel detection & filtering
(`R/filters.R`, `R/indels.R`, `R/post-filters.R`) 4. Statistical column
validation (`R/column_validators.R`) 5. dbSNP alignment, merged RSID
updates, strand flipping, & dual-build liftover (`R/dbsnp.R`,
`R/infer_strand.R`, `R/tidyGWAS_helpers.R`) 6. Missing-stat imputation &
frequency/ancestry QC (`R/repair-stats.R`, `R/ancestry-comp.R`) 7.
Hive-style Arrow parquet output & metadata (`R/tidyGWAS_helpers.R`,
`R/sumstat_utils.R`)

### Downstream Analysis

- `R/meta-analysis.R` — fixed/random effects meta-analysis
- `R/reexports-ldsR.R` — LD score regression via `ldsR`

## Style & Package Conventions (Tidyverse / *R Packages 2e*)

- `snake_case` for functions and arguments; native pipe `|>` (never
  `%>%`); anonymous functions `\(x)`.
- Modern tidyverse idioms: `dplyr` 1.1+ (`.by`, `pick()`, `across()`),
  `tidyr::pivot_*()`, modern `rlang` (`{{ var }}` — never deprecated
  `quo()`, `UQ()`, `!!enquo()`, `spread()`, `gather()`).
- Dependencies: `pkg::fun()` syntax (or explicit `@importFrom`); never
  call [`library()`](https://rdrr.io/r/base/library.html) or
  [`require()`](https://rdrr.io/r/base/library.html) inside `R/`; keep
  `R/` free of top-level side effects. Guard `Suggests` packages with
  [`rlang::check_installed()`](https://rlang.r-lib.org/reference/is_installed.html).
- User-facing conditions: use
  [`cli::cli_abort()`](https://cli.r-lib.org/reference/cli_abort.html),
  [`cli::cli_warn()`](https://cli.r-lib.org/reference/cli_abort.html),
  and
  [`cli::cli_inform()`](https://cli.r-lib.org/reference/cli_abort.html)
  (never bare [`stop()`](https://rdrr.io/r/base/stop.html),
  [`warning()`](https://rdrr.io/r/base/warning.html),
  [`message()`](https://rdrr.io/r/base/message.html), or
  [`paste()`](https://rdrr.io/r/base/paste.html)). Forward
  `call = rlang::caller_env()` in internal validation helpers.
- Type stability: preserve consistent tibble schemas even on 0-row
  inputs.
- Prefer `dplyr` / `purrr` over `data.table` for new code unless
  benchmarking justifies `data.table`.
- Documentation: update only via `devtools::document()`; never hand-edit
  `man/*.Rd`.
- Git: all changes via branches/PRs; never include `Co-Authored-By`
  trailers in commits.

## GWAS Domain Invariants

- **EffectAllele vs. OtherAllele:** `B` (and `Z`) measures the effect of
  `EffectAllele` (positive `B` = trait/risk-increasing for
  `EffectAllele`); `EAF` is specifically the *effect allele* frequency
  (distinct from MAF). Never reverse allele semantics silently.
- **Dual build:** Output retains standardized `CHR`, `POS_37`, `POS_38`,
  `REF_37`, `REF_38`, `RSID`, `indel`, and `multi_allelic`.
- **Row identity (`rowid`):** Assigned at parse time and preserved
  across splits/joins; annotations (EAF, dbSNP, indels) must not
  multiply rows (including when `allow_duplications = TRUE`).
- **Removal accounting:** Every filtered row should be attributable to a
  logged removal reason.
