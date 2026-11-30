test_that("tidyGWAS() return value matches written parquet column order and types", {
  out_dir <- withr::local_tempdir()
  run_dir <- file.path(out_dir, "run")

  res <- tidyGWAS(
    tbl = dplyr::slice_head(test_sumstat, n = 500),
    dbsnp_path = dbsnp_path,
    output_dir = run_dir,
    output_format = "parquet"
  )

  written <- arrow::read_parquet(file.path(run_dir, "tidyGWAS_cleaned.parquet"))

  expect_identical(colnames(res), colnames(written))
  expect_identical(nrow(res), nrow(written))
  expect_identical(
    vapply(res, \(x) class(x)[[1L]], character(1L)),
    vapply(written, \(x) class(x)[[1L]], character(1L))
  )
})

test_that("select_correct_columns() rounds EffectiveN calculated from CaseN and ControlN", {
  df <- dplyr::tibble(
    CHR = "1",
    POS = 1000L,
    EffectAllele = "A",
    OtherAllele = "G",
    CaseN = 1001,
    ControlN = 2003,
    rowid = 1L
  )

  res <- select_correct_columns(df)
  expected <- round(4 / (1 / 2003 + 1 / 1001))

  expect_identical(res$EffectiveN, expected)
  expect_identical(res$EffectiveN %% 1, 0)
})

test_that("RSID branch keeps separate removal files for valid RSIDs and CHR:POS entries", {
  out_dir <- withr::local_tempdir()
  run_dir <- file.path(out_dir, "run")

  sub <- dplyr::slice_head(test_sumstat, n = 200) |>
    dplyr::mutate(
      # Make one valid RSID row fail SE validation
      SE = dplyr::if_else(dplyr::row_number() == 1L, -1, SE),
      # Convert two rows to CHR:POS in RSID and make one fail SE validation
      RSID = dplyr::if_else(
        dplyr::row_number() %in% c(2L, 3L),
        paste0(CHR, ":", POS),
        RSID
      ),
      SE = dplyr::if_else(dplyr::row_number() == 2L, -1, SE)
    ) |>
    dplyr::select(-CHR, -POS)

  res <- tidyGWAS(
    tbl = sub,
    dbsnp_path = dbsnp_path,
    output_dir = run_dir
  )

  rsid_rem <- file.path(run_dir, "pipeline_info", "removed_validate_rsid_path.parquet.parquet")
  without_rem <- file.path(run_dir, "pipeline_info", "removed_without_rsid.parquet.parquet")

  expect_true(file.exists(rsid_rem))
  expect_true(file.exists(without_rem))
  expect_identical(nrow(arrow::read_parquet(rsid_rem)), 1L)
  expect_identical(nrow(arrow::read_parquet(without_rem)), 1L)
  expect_false(1L %in% res$rowid)
  expect_false(2L %in% res$rowid)
})

test_that("tidyGWAS() validates existence of impute_freq_file rather than impute_freq", {
  expect_error(
    tidyGWAS(
      tbl = dplyr::slice_head(test_sumstat, n = 10),
      dbsnp_path = dbsnp_path,
      impute_freq = "None",
      impute_freq_file = "/path/that/does/not/exist.parquet"
    ),
    "impute_freq_file"
  )
})
