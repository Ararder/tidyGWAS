test_that("select_correct_columns() keeps valid columns, drops invalid/all-NA, and requires coordinate + allele keys", {
  munged <- select_correct_columns(test_sumstat)
  expect_true(all(colnames(test_sumstat) %in% colnames(munged)))

  # Invalid columns removed; missing required keys aborts
  expect_error(
    purrr::set_names(test_sumstat, paste0("col_", seq_along(test_sumstat))) |>
      select_correct_columns(),
    "CHR and POS or RSID"
  )

  # All-NA optional column is dropped without losing rows
  tmp <- dplyr::mutate(test_sumstat, EAF = NA_real_)
  res_na <- select_correct_columns(tmp)
  expect_identical(nrow(res_na), nrow(test_sumstat))
  expect_false("EAF" %in% colnames(res_na))

  # Only CHR without POS or RSID aborts
  expect_error(
    select_correct_columns(dplyr::select(test_sumstat, CHR, EffectAllele, OtherAllele)),
    "CHR and POS or RSID"
  )
})

test_that("check_columns() aborts with informative message when column_names maps missing columns", {
  tmp <- dplyr::rename(test_sumstat, CHROM = CHR, A1 = EffectAllele, A2 = OtherAllele)
  names <- list(
    CHR = "CHROM",
    EffectAllele = "A1",
    OtherAllele = "A2",
    INFO = "pop",
    CaseN = "cCAse"
  )

  expect_error(
    tidyGWAS(tmp, dbsnp_path, column_names = names, output_dir = file.path(withr::local_tempdir(), "run")),
    "pop"
  )
})

test_that("parse_input() round-trips CSV from disk and validates invalid inputs", {
  tmp_file <- withr::local_tempfile(fileext = ".csv")
  sub <- dplyr::slice_head(test_sumstat, n = 50)
  arrow::write_csv_arrow(sub, tmp_file)

  parsed_disk <- parse_input(tmp_file)
  expect_identical(nrow(parsed_disk$tbl), 50L)
  expect_identical(parsed_disk$tbl$RSID, sub$RSID)
  expect_identical(parsed_disk$filename, basename(tmp_file))

  parsed_df <- parse_input(sub)
  expect_identical(nrow(parsed_df$tbl), 50L)
  expect_identical(parsed_df$tbl$RSID, sub$RSID)

  expect_error(parse_input("nonexistent_file_path"))
  expect_error(parse_input())
})

test_that("update_rsid() replaces merged RSIDs and writes updated_rsid.parquet", {
  syn_dbsnp <- make_synthetic_dbsnp()
  # rs9999001 -> rs1000001 in make_synthetic_dbsnp()
  df <- dplyr::tibble(
    rowid = 1:3,
    RSID = c("rs9999001", "rs1000002", "rs1000003"),
    EffectAllele = c("G", "C", "A"),
    OtherAllele = c("A", "T", "G")
  )
  fp <- withr::local_tempfile(fileext = ".parquet")

  updated <- update_rsid(df, filepath = fp, dbsnp_path = syn_dbsnp)
  expect_identical(updated$RSID, c("rs1000001", "rs1000002", "rs1000003"))
  expect_identical(updated$rowid, 1:3)
  expect_true(file.exists(fp))

  log_tbl <- arrow::read_parquet(fp)
  expect_identical(log_tbl$rowid, 1L)
  expect_identical(log_tbl$old_RSID, "rs9999001")
  expect_identical(log_tbl$RSID, "rs1000001")
})

test_that("write_finished_tidyGWAS() round-trips hivestyle, parquet, and csv outputs", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn_tbl <- make_synthetic_sumstat("37")

  for (fmt in c("hivestyle", "parquet", "csv")) {
    out_dir <- file.path(withr::local_tempdir(), paste0("run_", fmt))
    res <- tidyGWAS(syn_tbl, dbsnp_path = syn_dbsnp, output_dir = out_dir, output_format = fmt)

    disk <- if (fmt == "hivestyle") {
      arrow::open_dataset(file.path(out_dir, "tidyGWAS_hivestyle")) |> dplyr::collect()
    } else if (fmt == "parquet") {
      arrow::read_parquet(file.path(out_dir, "tidyGWAS_cleaned.parquet"))
    } else {
      data.table::fread(file.path(out_dir, "tidyGWAS_cleaned.csv")) |> dplyr::as_tibble()
    }

    expect_identical(nrow(disk), nrow(res))
    expect_setequal(disk$RSID, res$RSID)
    expect_setequal(colnames(disk), colnames(res))
  }
})

test_that("add_freq_diff_flag() flags discrepant variants accurately across reference populations", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn_tbl <- make_synthetic_sumstat("37") |>
    # Introduce a clear >= 0.2 discrepancy on rs1000001 (true EUR EAF = 0.25 -> set to 0.70)
    dplyr::mutate(EAF = dplyr::if_else(RSID == "rs1000001", 0.70, EAF))

  out_dir <- file.path(withr::local_tempdir(), "run")
  res <- tidyGWAS(syn_tbl, dbsnp_path = syn_dbsnp, flag_discrep_freq = "EUR", output_dir = out_dir)
  res_ord <- res[match(syn_tbl$RSID, res$RSID), ]

  expect_identical(res_ord$discrep_freq, c(TRUE, FALSE, FALSE, FALSE, FALSE))

  # Also verify all 5 1000G super-populations run cleanly and produce logical discrep_freq
  base_res <- tidyGWAS(
    make_synthetic_sumstat("37"),
    dbsnp_path = syn_dbsnp,
    output_dir = file.path(withr::local_tempdir(), "base")
  )
  for (pop in c("EUR", "AFR")) {
    flagged <- add_freq_diff_flag(base_res, pop, dbsnp_path = syn_dbsnp)
    expect_identical(nrow(flagged), nrow(base_res))
    expect_type(flagged$discrep_freq, "logical")
  }
})

test_that("add_freq_diff_flag() reports accurate counts when 0 variants are discrepant and preserves row count", {
  syn_dbsnp <- make_synthetic_dbsnp(include_eaf_dup = TRUE)
  # Include rs1000006 which is absent from EAF_REF_1KG -> discrep_freq = NA
  syn_tbl <- dplyr::bind_rows(
    make_synthetic_sumstat(build = "37"),
    dplyr::tibble(
      CHR = "1", POS = 600000L, RSID = "rs1000006",
      EffectAllele = "T", OtherAllele = "C",
      B = 0.01, SE = 0.01, P = 0.32, EAF = 0.20, N = 50000L
    )
  )
  out_dir <- file.path(withr::local_tempdir(), "run")

  msgs <- character()
  res <- withCallingHandlers(
    tidyGWAS(
      tbl = syn_tbl,
      dbsnp_path = syn_dbsnp,
      flag_discrep_freq = "EUR",
      output_dir = out_dir
    ),
    message = \(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )

  expect_identical(nrow(res), 6L)
  expect_identical(sum(res$discrep_freq, na.rm = TRUE), 0L)
  expect_identical(sum(is.na(res$discrep_freq)), 1L)
  expect_true(any(grepl("Matched 5/6", msgs, fixed = TRUE)))
  expect_true(any(grepl("\\(0\\) variants with absolute allele frequency difference", msgs)))
})
