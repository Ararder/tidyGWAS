#!/usr/bin/env Rscript

# Manifest-driven evaluation & benchmark runner for tidyGWAS.
# Runs each evaluation case in an isolated child Rscript process so peak RSS
# (Linux VmHWM) and errors are captured cleanly per case.

suppressPackageStartupMessages({
  library(utils)
})

read_vm_hwm_mb <- function() {
  status_file <- "/proc/self/status"
  if (!file.exists(status_file)) {
    return(NA_real_)
  }
  lines <- readLines(status_file, warn = FALSE)
  hwm_line <- lines[startsWith(lines, "VmHWM:")]
  if (length(hwm_line) == 0L) {
    return(NA_real_)
  }
  kb <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", hwm_line[[1L]])))
  if (is.na(kb)) NA_real_ else round(kb / 1024, 1)
}

parse_cli_args <- function(args) {
  opts <- list(
    smoke = FALSE,
    manifest = NULL,
    dbsnp = Sys.getenv("TIDYGWAS_FULL_DBSNP", unset = ""),
    out = Sys.getenv("TIDYGWAS_EVAL_OUT", unset = ""),
    baseline = NULL,
    allow_drift = FALSE,
    threads = suppressWarnings(as.integer(Sys.getenv("TIDYGWAS_THREADS", unset = "8"))),
    run_case_json = NULL,
    result_json = NULL
  )
  if (is.na(opts$threads) || opts$threads < 1L) opts$threads <- 8L

  i <- 1L
  while (i <= length(args)) {
    arg <- args[[i]]
    if (arg == "--smoke") {
      opts$smoke <- TRUE
      i <- i + 1L
    } else if (arg == "--allow-drift") {
      opts$allow_drift <- TRUE
      i <- i + 1L
    } else if (arg %in% c("--manifest", "--dbsnp", "--out", "--baseline", "--threads", "--run-case-json", "--result-json")) {
      if (i == length(args)) stop(sprintf("Missing value for %s", arg), call. = FALSE)
      val <- args[[i + 1L]]
      key <- gsub("-", "_", sub("^--", "", arg))
      opts[[key]] <- if (key == "threads") as.integer(val) else val
      i <- i + 2L
    } else if (arg %in% c("-h", "--help")) {
      cat(paste(
        "Usage: Rscript scripts/eval_pipeline.R [options]",
        "",
        "Options:",
        "  --smoke                 Run built-in bundled-fixture battery",
        "  --manifest <file.yml>   Run cases defined in YAML manifest",
        "  --dbsnp <dir>           Path to dbSNP reference (overrides TIDYGWAS_FULL_DBSNP)",
        "  --out <dir>             Output directory for scorecard.json & summary.md",
        "  --baseline <file.json>  Compare against committed baseline scorecard.json",
        "  --allow-drift           Do not fail exit code on baseline count drift",
        "  --threads <int>         Arrow / data.table thread cap (default: 8)",
        sep = "\n"
      ), "\n")
      quit(save = "no", status = 0L)
    } else {
      stop(sprintf("Unknown argument: %s", arg), call. = FALSE)
    }
  }
  opts
}

expand_env_vars <- function(x) {
  if (!is.character(x) || length(x) != 1L || is.na(x)) return(x)
  matches <- gregexpr("\\$\\{?[A-Za-z_][A-Za-z0-9_]*\\}?", x, perl = TRUE)
  tokens <- regmatches(x, matches)[[1L]]
  if (length(tokens) == 0L) return(x)
  out <- x
  for (tok in unique(tokens)) {
    var <- gsub("^\\$\\{?|\\}$", "", tok)
    val <- Sys.getenv(var, unset = NA_character_)
    if (!is.na(val)) {
      out <- gsub(tok, val, out, fixed = TRUE)
    }
  }
  out
}

count_input_rows <- function(spec) {
  if (!is.null(spec$builtin_input)) {
    env <- new.env(parent = emptyenv())
    if (spec$builtin_input %in% c("test_sumstat", "test_sumstat_rsid_only", "test_sumstat_chrpos_only", "test_sumstat_extra_col")) {
      load("tests/testthat/data/test_sumstat.rds", envir = env)
      return(nrow(env$test_sumstat))
    }
    if (spec$builtin_input == "pval_as_char_df") {
      load("tests/testthat/data/b38_t1d_chr_pos_rsid_pvalue_as_character.rds", envir = env)
      return(nrow(env$pval_as_char_df))
    }
  }
  NA_integer_
}

load_case_input <- function(spec) {
  if (!is.null(spec$builtin_input)) {
    env <- new.env(parent = emptyenv())
    if (spec$builtin_input == "test_sumstat") {
      load("tests/testthat/data/test_sumstat.rds", envir = env)
      df <- dplyr::tibble(env$test_sumstat)
      df$CHR <- as.character(df$CHR)
      return(list(input = df, n_input = nrow(df)))
    }
    if (spec$builtin_input == "test_sumstat_rsid_only") {
      load("tests/testthat/data/test_sumstat.rds", envir = env)
      df <- dplyr::tibble(env$test_sumstat) |>
        dplyr::select(-CHR, -POS)
      return(list(input = df, n_input = nrow(df)))
    }
    if (spec$builtin_input == "test_sumstat_chrpos_only") {
      load("tests/testthat/data/test_sumstat.rds", envir = env)
      df <- dplyr::tibble(env$test_sumstat) |>
        dplyr::mutate(CHR = as.character(CHR)) |>
        dplyr::select(-RSID)
      return(list(input = df, n_input = nrow(df)))
    }
    if (spec$builtin_input == "test_sumstat_extra_col") {
      load("tests/testthat/data/test_sumstat.rds", envir = env)
      df <- dplyr::tibble(env$test_sumstat) |>
        dplyr::mutate(CHR = as.character(CHR), custom_score = seq_len(dplyr::n()) / 1000)
      return(list(input = df, n_input = nrow(df)))
    }
    if (spec$builtin_input == "pval_as_char_df") {
      load("tests/testthat/data/b38_t1d_chr_pos_rsid_pvalue_as_character.rds", envir = env)
      df <- dplyr::tibble(env$pval_as_char_df)
      return(list(input = df, n_input = nrow(df)))
    }
    stop(sprintf("Unknown builtin_input: %s", spec$builtin_input), call. = FALSE)
  }

  path <- expand_env_vars(spec$input)
  if (!file.exists(path)) {
    stop(sprintf("Input file not found: %s", path), call. = FALSE)
  }
  list(input = path, n_input = NA_integer_)
}

read_removed_counts <- function(case_out_dir) {
  info_dir <- file.path(case_out_dir, "pipeline_info")
  if (!dir.exists(info_dir)) return(list(total = 0L, by_file = list()))
  files <- list.files(info_dir, pattern = "^removed_.*\\.parquet$", full.names = TRUE)
  if (length(files) == 0L) return(list(total = 0L, by_file = list()))
  counts <- purrr::map_int(files, \(f) {
    nrow(arrow::read_parquet(f))
  })
  names(counts) <- basename(files)
  list(total = sum(counts), by_file = as.list(counts))
}

evaluate_invariants <- function(res, n_input, case_out_dir, case_spec) {
  checks <- list()
  expect_cfg <- case_spec$expect %||% list()
  args_cfg <- case_spec$args %||% list()
  allow_dups <- isTRUE(args_cfg$allow_duplications)
  allow_empty <- isTRUE(expect_cfg$allow_empty)

  checks$is_data_frame <- is.data.frame(res)
  n_out <- if (checks$is_data_frame) nrow(res) else 0L
  checks$non_empty <- allow_empty || n_out > 0L

  canonical <- c("CHR", "POS_37", "POS_38", "RSID", "EffectAllele", "OtherAllele", "REF_37", "REF_38", "indel", "multi_allelic")
  checks$canonical_cols_present <- all(canonical %in% colnames(res))

  if (all(c("CHR", "EffectAllele", "OtherAllele") %in% colnames(res)) && n_out > 0L) {
    checks$no_na_core_keys <- !anyNA(res$CHR) && !anyNA(res$EffectAllele) && !anyNA(res$OtherAllele)
  } else {
    checks$no_na_core_keys <- allow_empty && n_out == 0L
  }

  if (!allow_dups && "rowid" %in% colnames(res)) {
    checks$no_duplicate_rowid <- anyDuplicated(res$rowid) == 0L
  } else {
    checks$no_duplicate_rowid <- TRUE
  }

  if (!allow_dups && !is.na(n_input)) {
    checks$no_row_explosion <- n_out <= n_input
  } else {
    checks$no_row_explosion <- TRUE
  }

  numeric_ok <- TRUE
  if ("B" %in% colnames(res)) {
    v <- res$B[!is.na(res$B)]
    if (length(v) > 0L && any(!is.finite(v))) numeric_ok <- FALSE
  }
  if ("SE" %in% colnames(res)) {
    v <- res$SE[!is.na(res$SE)]
    if (length(v) > 0L && any(!is.finite(v) | v <= 0)) numeric_ok <- FALSE
  }
  if ("P" %in% colnames(res)) {
    v <- res$P[!is.na(res$P)]
    if (length(v) > 0L && any(!is.finite(v) | v < 0 | v > 1)) numeric_ok <- FALSE
  }
  if ("EAF" %in% colnames(res)) {
    v <- res$EAF[!is.na(res$EAF)]
    if (length(v) > 0L && any(!is.finite(v) | v < 0 | v > 1)) numeric_ok <- FALSE
  }
  checks$valid_numeric_ranges <- numeric_ok

  hive_dir <- file.path(case_out_dir, "tidyGWAS_hivestyle")
  if (dir.exists(hive_dir)) {
    hive_n <- tryCatch(
      nrow(arrow::open_dataset(hive_dir)),
      error = \(e) NA_integer_
    )
    checks$hivestyle_matches_return <- !is.na(hive_n) && identical(as.integer(hive_n), as.integer(n_out))
  } else {
    checks$hivestyle_matches_return <- TRUE
  }

  if (!is.null(expect_cfg$min_rows)) {
    checks$min_rows <- n_out >= as.integer(expect_cfg$min_rows)
  }
  if (!is.null(expect_cfg$max_rows)) {
    checks$max_rows <- n_out <= as.integer(expect_cfg$max_rows)
  }
  if (!is.null(expect_cfg$expected_cols)) {
    checks$expected_cols <- all(unlist(expect_cfg$expected_cols) %in% colnames(res))
  }

  checks
}

`%||%` <- function(a, b) if (is.null(a)) b else a

run_single_case_worker <- function(case_json_path, result_json_path, threads) {
  spec <- jsonlite::fromJSON(case_json_path, simplifyVector = FALSE)
  arrow::set_cpu_count(threads)
  data.table::setDTthreads(threads)

  pkgload::load_all(quiet = TRUE)

  case_out_dir <- spec$case_out_dir

  loaded <- load_case_input(spec)
  dbsnp_path <- expand_env_vars(spec$dbsnp)

  call_args <- c(
    list(
      tbl = loaded$input,
      dbsnp_path = dbsnp_path,
      output_dir = case_out_dir
    ),
    spec$args %||% list()
  )

  t0 <- proc.time()[["elapsed"]]
  err_msg <- NULL
  res <- tryCatch(
    do.call(tidyGWAS, call_args),
    error = \(e) {
      err_msg <<- conditionMessage(e)
      NULL
    }
  )
  elapsed_s <- round(proc.time()[["elapsed"]] - t0, 2)
  peak_rss_mb <- read_vm_hwm_mb()

  n_input <- loaded$n_input
  raw_pq <- file.path(case_out_dir, "raw_sumstats.parquet")
  if (is.na(n_input) && file.exists(raw_pq)) {
    n_input <- nrow(arrow::open_dataset(raw_pq))
  }

  removed <- read_removed_counts(case_out_dir)

  top_ancestry <- NULL
  anc_file <- file.path(case_out_dir, "ancestry_estimates.tsv")
  if (file.exists(anc_file)) {
    anc_tbl <- data.table::fread(anc_file)
    if (nrow(anc_tbl) > 0L && all(c("ancestry", "est") %in% colnames(anc_tbl))) {
      anc_tbl <- anc_tbl[order(-anc_tbl$est), ]
      top_ancestry <- list(
        ancestry = as.character(anc_tbl$ancestry[[1L]]),
        est = round(as.numeric(anc_tbl$est[[1L]]), 4)
      )
    }
  }

  if (!is.null(err_msg)) {
    out <- list(
      id = spec$id,
      status = "error",
      error = err_msg,
      elapsed_s = elapsed_s,
      peak_rss_mb = peak_rss_mb,
      n_input = n_input,
      n_output = NA_integer_,
      invariants = list(no_error = FALSE),
      all_invariants_passed = FALSE
    )
  } else {
    invariants <- evaluate_invariants(res, n_input, case_out_dir, spec)
    n_out <- nrow(res)
    n_indels <- if ("indel" %in% colnames(res)) sum(res$indel %in% TRUE) else NA_integer_
    n_multi <- if ("multi_allelic" %in% colnames(res)) sum(res$multi_allelic %in% TRUE) else NA_integer_
    accounting_gap <- if (!is.na(n_input)) as.integer((n_input - n_out) - removed$total) else NA_integer_

    out <- list(
      id = spec$id,
      status = if (all(unlist(invariants))) "pass" else "fail",
      error = NULL,
      elapsed_s = elapsed_s,
      peak_rss_mb = peak_rss_mb,
      n_input = as.integer(n_input),
      n_output = as.integer(n_out),
      n_indels = as.integer(n_indels),
      n_multi_allelic = as.integer(n_multi),
      n_removed_logged = as.integer(removed$total),
      removed_by_file = removed$by_file,
      accounting_gap = accounting_gap,
      n_cols = ncol(res),
      top_ancestry = top_ancestry,
      invariants = invariants,
      all_invariants_passed = all(unlist(invariants))
    )
  }

  jsonlite::write_json(out, result_json_path, auto_unbox = TRUE, pretty = TRUE, null = "null")
}

build_smoke_cases <- function() {
  fixture_dbsnp <- "tests/testthat/fixtures/dbSNP155"
  list(
    list(
      id = "smoke_standard_grch37",
      builtin_input = "test_sumstat",
      dbsnp = fixture_dbsnp,
      args = list(est_ancestry = TRUE, flag_discrep_freq = "AFR")
    ),
    list(
      id = "smoke_rsid_only",
      builtin_input = "test_sumstat_rsid_only",
      dbsnp = fixture_dbsnp,
      args = list()
    ),
    list(
      id = "smoke_chrpos_only",
      builtin_input = "test_sumstat_chrpos_only",
      dbsnp = fixture_dbsnp,
      args = list()
    ),
    list(
      id = "smoke_indels_keep",
      builtin_input = "pval_as_char_df",
      dbsnp = fixture_dbsnp,
      args = list(indel_strategy = "keep")
    ),
    list(
      id = "smoke_indels_qc",
      builtin_input = "pval_as_char_df",
      dbsnp = fixture_dbsnp,
      args = list(indel_strategy = "qc")
    ),
    list(
      id = "smoke_keep_columns",
      builtin_input = "test_sumstat_extra_col",
      dbsnp = fixture_dbsnp,
      args = list(keep_columns = TRUE),
      expect = list(expected_cols = list("custom_score"))
    )
  )
}

compare_with_baseline <- function(results, baseline_path) {
  base <- jsonlite::fromJSON(baseline_path, simplifyVector = FALSE)
  base_map <- purrr::set_names(base$cases, purrr::map_chr(base$cases, \(x) x$id))

  purrr::map(results, \(r) {
    b <- base_map[[r$id]]
    if (is.null(b)) {
      return(list(id = r$id, status = "new", drift = FALSE, details = "No baseline entry"))
    }
    fields <- c("n_output", "n_indels", "n_multi_allelic", "n_removed_logged")
    diffs <- purrr::keep(fields, \(f) !identical(r[[f]], b[[f]]))
    drift <- length(diffs) > 0L
    details <- if (!drift) {
      "exact match"
    } else {
      paste(purrr::map_chr(diffs, \(f) sprintf("%s: %s -> %s", f, b[[f]], r[[f]])), collapse = "; ")
    }
    list(
      id = r$id,
      status = if (drift) "drift" else "match",
      drift = drift,
      elapsed_delta_s = round((r$elapsed_s %||% NA_real_) - (b$elapsed_s %||% NA_real_), 2),
      rss_delta_mb = round((r$peak_rss_mb %||% NA_real_) - (b$peak_rss_mb %||% NA_real_), 1),
      details = details
    )
  })
}

format_summary_md <- function(scorecard, diffs = NULL) {
  lines <- c(
    sprintf("# tidyGWAS Evaluation Scorecard (%s)", scorecard$mode),
    "",
    sprintf("- **Timestamp:** %s", scorecard$timestamp_utc),
    sprintf("- **Git commit:** `%s` (branch: `%s`, dirty: `%s`)", scorecard$git_sha, scorecard$git_branch, scorecard$git_dirty),
    sprintf("- **Environment:** R %s | arrow %s | threads: %d", scorecard$r_version, scorecard$arrow_version, scorecard$threads),
    "",
    "| Case | Status | In | Out | Indels | Multi | Logged Rem | Gap | Time (s) | Peak RSS (MB) |",
    "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"
  )

  fmt_num <- function(x) if (is.null(x) || is.na(x)) "-" else as.character(x)

  for (r in scorecard$cases) {
    lines <- c(lines, sprintf(
      "| `%s` | %s | %s | %s | %s | %s | %s | %s | %s | %s |",
      r$id,
      toupper(r$status),
      fmt_num(r$n_input),
      fmt_num(r$n_output),
      fmt_num(r$n_indels),
      fmt_num(r$n_multi_allelic),
      fmt_num(r$n_removed_logged),
      fmt_num(r$accounting_gap),
      fmt_num(r$elapsed_s),
      fmt_num(r$peak_rss_mb)
    ))
  }

  failed_cases <- purrr::keep(scorecard$cases, \(r) r$status != "pass")
  if (length(failed_cases) > 0L) {
    lines <- c(lines, "", "## Failures")
    for (r in failed_cases) {
      bad_inv <- names(purrr::keep(r$invariants, \(v) !isTRUE(v)))
      lines <- c(lines, sprintf(
        "- `%s`: %s (failed invariants: %s)",
        r$id,
        r$error %||% "invariant failure",
        paste(bad_inv, collapse = ", ")
      ))
    }
  }

  if (!is.null(diffs)) {
    lines <- c(
      "",
      "## Baseline Comparison",
      "",
      "| Case | Baseline | Time delta (s) | RSS delta (MB) | Details |",
      "| :--- | :--- | ---: | ---: | :--- |"
    )
    for (d in diffs) {
      lines <- c(lines, sprintf(
        "| `%s` | %s | %s | %s | %s |",
        d$id,
        toupper(d$status),
        fmt_num(d$elapsed_delta_s),
        fmt_num(d$rss_delta_mb),
        d$details
      ))
    }
  }

  paste(lines, collapse = "\n")
}

main <- function() {
  opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))

  if (!is.null(opts$run_case_json)) {
    run_single_case_worker(opts$run_case_json, opts$result_json, opts$threads)
    quit(save = "no", status = 0L)
  }

  if (!opts$smoke && is.null(opts$manifest)) {
    opts$smoke <- TRUE
  }

  if (opts$smoke) {
    mode <- "smoke"
    cases <- build_smoke_cases()
  } else {
    mode <- basename(opts$manifest)
    cfg <- yaml::read_yaml(opts$manifest)
    default_dbsnp <- if (nzchar(opts$dbsnp)) opts$dbsnp else expand_env_vars(cfg$dbsnp %||% "")
    cases <- purrr::map(cfg$cases, \(c_spec) {
      if (is.null(c_spec$dbsnp) || !nzchar(c_spec$dbsnp)) {
        c_spec$dbsnp <- default_dbsnp
      }
      c_spec
    })
  }

  run_stamp <- format(Sys.time(), "%Y%m%d-%H%M%S", tz = "UTC")
  base_out <- if (nzchar(opts$out)) opts$out else file.path(tempdir(), "tidygwas_eval")
  run_dir <- file.path(base_out, paste0(run_stamp, "-", gsub("[^A-Za-z0-9_-]", "_", mode)))
  fs::dir_create(run_dir, recurse = TRUE)

  script_path <- "scripts/eval_pipeline.R"
  results <- purrr::map(cases, \(spec) {
    case_dir <- file.path(run_dir, spec$id)
    fs::dir_create(case_dir, recurse = TRUE)
    spec$case_out_dir <- file.path(case_dir, "output")
    spec_json <- file.path(case_dir, "spec.json")
    res_json <- file.path(case_dir, "result.json")
    log_file <- file.path(case_dir, "worker.log")
    jsonlite::write_json(spec, spec_json, auto_unbox = TRUE, pretty = TRUE)

    cli::cli_alert_info("Running case {.val {spec$id}} ...")
    status_code <- system2(
      "Rscript",
      args = c(
        script_path,
        "--run-case-json", spec_json,
        "--result-json", res_json,
        "--threads", as.character(opts$threads)
      ),
      stdout = log_file,
      stderr = log_file
    )

    if (status_code != 0L || !file.exists(res_json)) {
      list(
        id = spec$id,
        status = "error",
        error = sprintf("Worker exited with code %d (see %s)", status_code, log_file),
        elapsed_s = NA_real_,
        peak_rss_mb = NA_real_,
        n_input = NA_integer_,
        n_output = NA_integer_,
        invariants = list(worker_exit_zero = FALSE),
        all_invariants_passed = FALSE
      )
    } else {
      jsonlite::fromJSON(res_json, simplifyVector = FALSE)
    }
  })

  git_cmd <- function(args) {
    out <- tryCatch(system2("git", args, stdout = TRUE, stderr = FALSE), error = \(e) "")
    if (length(out) == 0L) "" else trimws(out[[1L]])
  }

  scorecard <- list(
    mode = mode,
    timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    git_sha = git_cmd(c("rev-parse", "--short", "HEAD")),
    git_branch = git_cmd(c("rev-parse", "--abbrev-ref", "HEAD")),
    git_dirty = nzchar(git_cmd(c("status", "--porcelain"))),
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    arrow_version = as.character(utils::packageVersion("arrow")),
    threads = opts$threads,
    run_dir = run_dir,
    cases = results
  )

  diffs <- if (!is.null(opts$baseline)) compare_with_baseline(results, opts$baseline) else NULL
  scorecard$baseline_diffs <- diffs

  scorecard_path <- file.path(run_dir, "scorecard.json")
  summary_path <- file.path(run_dir, "summary.md")
  jsonlite::write_json(scorecard, scorecard_path, auto_unbox = TRUE, pretty = TRUE, null = "null")
  summary_md <- format_summary_md(scorecard, diffs)
  writeLines(summary_md, summary_path)

  cat("\n", summary_md, "\n\n", sep = "")
  cat(sprintf("Scorecard written to: %s\n", scorecard_path))

  any_failed <- any(purrr::map_lgl(results, \(r) r$status != "pass"))
  any_drift <- !is.null(diffs) && any(purrr::map_lgl(diffs, \(d) isTRUE(d$drift)))

  if (any_failed) quit(save = "no", status = 1L)
  if (any_drift && !opts$allow_drift) quit(save = "no", status = 2L)
  quit(save = "no", status = 0L)
}

main()
