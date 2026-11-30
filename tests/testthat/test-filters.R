test_that("remove_duplicates() removes duplicate variants, keeps lowest numeric P, and logs removed rows", {
  fp_clean <- withr::local_tempfile(fileext = ".parquet")
  clean <- make_synthetic_sumstat(build = "37") |>
    dplyr::mutate(rowid = seq_len(dplyr::n()))

  res_clean <- remove_duplicates(tbl = clean, filepath = fp_clean)
  expect_identical(nrow(res_clean), nrow(clean))
  expect_false(file.exists(fp_clean))

  # Add duplicate of row 1 with worse (larger) P and row 2 with better (smaller) P
  dup1 <- dplyr::slice(clean, 1L) |>
    dplyr::mutate(rowid = 6L, P = 0.5, B = 0.001)
  dup2 <- dplyr::slice(clean, 2L) |>
    dplyr::mutate(rowid = 7L, P = 1e-12, B = -0.25)
  with_dups <- dplyr::bind_rows(clean, dup1, dup2)

  fp_dups <- withr::local_tempfile(fileext = ".parquet")
  res_dups <- remove_duplicates(tbl = with_dups, filepath = fp_dups)

  expect_identical(nrow(res_dups), nrow(clean))
  expect_true(file.exists(fp_dups))
  removed <- arrow::read_parquet(fp_dups)
  expect_identical(sort(removed$rowid), c(2L, 6L))

  # Row 1 keeps original (P = 5.7e-7 < 0.5); row 2 keeps dup2 (P = 1e-12 < 0.0455)
  r1 <- dplyr::filter(res_dups, RSID == "rs1000001")
  r2 <- dplyr::filter(res_dups, RSID == "rs1000002")
  expect_identical(r1$rowid, 1L)
  expect_identical(r2$rowid, 7L)
  expect_equal(r2$B, -0.25)
})

test_that("remove_duplicates() works on test_sumstat with injected duplicates", {
  fp <- withr::local_tempfile(fileext = ".parquet")
  tmp <- dplyr::bind_rows(test_sumstat[1:10, ], test_sumstat)
  tmp$rowid <- seq_len(nrow(tmp))

  res <- remove_duplicates(tbl = tmp, filepath = fp)
  expect_true(file.exists(fp))
  expect_identical(nrow(arrow::read_parquet(fp)), 10L)
  expect_identical(nrow(res), nrow(test_sumstat))
})

test_that("remove_rows_with_na() drops rows with NA in critical columns and logs exact rowids", {
  df <- make_synthetic_sumstat(build = "37") |>
    dplyr::mutate(rowid = seq_len(dplyr::n()))

  fp_clean <- withr::local_tempfile(fileext = ".parquet")
  res_clean <- remove_rows_with_na(df, columns = c("CHR", "POS", "EffectAllele", "OtherAllele"), filepath = fp_clean)
  expect_identical(nrow(res_clean), nrow(df))
  expect_false(file.exists(fp_clean))

  df_na <- df |>
    dplyr::mutate(
      CHR = dplyr::if_else(rowid == 2L, NA_character_, CHR),
      EffectAllele = dplyr::if_else(rowid == 4L, NA_character_, EffectAllele)
    )
  fp_na <- withr::local_tempfile(fileext = ".parquet")
  res_na <- remove_rows_with_na(df_na, columns = c("CHR", "POS", "EffectAllele", "OtherAllele"), filepath = fp_na)

  expect_identical(res_na$rowid, c(1L, 3L, 5L))
  expect_true(file.exists(fp_na))
  expect_identical(sort(arrow::read_parquet(fp_na)$rowid), c(2L, 4L))
})

test_that("remove_duplicates() keeps the smaller numeric P-value when P is a character column", {
  syn_dbsnp <- make_synthetic_dbsnp()
  base <- make_synthetic_sumstat(build = "37") |>
    dplyr::mutate(P = as.character(P))
  # Lexicographically "1e-2" < "5e-10", but numerically 5e-10 < 1e-2
  dup_row <- dplyr::slice(base, 1L) |>
    dplyr::mutate(P = "1e-2", B = 0.01)
  base$P[1L] <- "5e-10"
  base$B[1L] <- 0.09
  tbl_in <- dplyr::bind_rows(dup_row, base)
  out_dir <- file.path(withr::local_tempdir(), "run")

  res <- tidyGWAS(tbl = tbl_in, dbsnp_path = syn_dbsnp, output_dir = out_dir)
  row1 <- dplyr::filter(res, RSID == "rs1000001")

  expect_identical(nrow(row1), 1L)
  expect_equal(row1$P, 5e-10)
  expect_equal(row1$B, 0.09)
})

test_that("filter_min_eaf() compares character EAF values numerically, not lexicographically", {
  syn_dbsnp <- make_synthetic_dbsnp()
  df <- make_synthetic_sumstat("37") |>
    dplyr::mutate(EAF = as.character(EAF))
  df$EAF[1L] <- "0.5e-3" # numerically 0.0005 < 0.20, but lexicographically between "0.2" and "0.8"
  df$EAF[3L] <- "."

  res <- tidyGWAS(
    df,
    dbsnp_path = syn_dbsnp,
    min_EAF = 0.20,
    output_dir = file.path(withr::local_tempdir(), "mineaf_char")
  )
  expect_false("rs1000001" %in% res$RSID)
  expect_false("rs1000003" %in% res$RSID)
  expect_identical(nrow(res), 3L)
})
