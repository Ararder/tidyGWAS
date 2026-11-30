test_that("parse_input() handles data frames, adds missing rowid, and preserves existing rowid", {
  df <- dplyr::tibble(CHR = c("1", "2"), POS = c(100L, 200L))
  res <- parse_input(df)

  expect_identical(res$filename, "raw")
  expect_null(res$md5)
  expect_s3_class(res$tbl, "tbl_df")
  expect_identical(res$tbl$rowid, c(1L, 2L))

  df_with_id <- dplyr::mutate(df, rowid = c(10L, 20L))
  res2 <- parse_input(df_with_id)
  expect_identical(res2$tbl$rowid, c(10L, 20L))
})

test_that("parse_input() reads local CSV, TSV, and gzipped TSV files with filename and md5", {
  df <- make_synthetic_sumstat(build = "37")

  csv_path <- withr::local_tempfile(fileext = ".csv")
  arrow::write_csv_arrow(df, csv_path)
  res_csv <- parse_input(csv_path)
  expect_identical(res_csv$filename, basename(csv_path))
  expect_identical(unname(res_csv$md5), unname(tools::md5sum(csv_path)))
  expect_identical(nrow(res_csv$tbl), nrow(df))
  expect_identical(res_csv$tbl$RSID, df$RSID)
  expect_identical(res_csv$tbl$rowid, seq_len(nrow(df)))

  tsv_gz_path <- withr::local_tempfile(fileext = ".tsv.gz")
  data.table::fwrite(df, tsv_gz_path, sep = "\t")
  res_gz <- parse_input(tsv_gz_path)
  expect_identical(res_gz$filename, basename(tsv_gz_path))
  expect_identical(nrow(res_gz$tbl), nrow(df))
  expect_equal(res_gz$tbl$B, df$B)
})

test_that("parse_input() warns when superseded delim argument is supplied", {
  df <- make_synthetic_sumstat(build = "37")
  expect_message(
    parse_input(df, delim = "\t"),
    regexp = "superceded"
  )
})

test_that("is_gwas_catalog() and is_url() classify input strings accurately", {
  expect_identical(
    is_gwas_catalog(c("GCST90475332", "GCST000001", "gcst123", "GCST12a", "path/to/file.tsv")),
    c(TRUE, TRUE, FALSE, FALSE, FALSE)
  )

  expect_identical(
    is_url(c(
      "https://example.org/data/gwas.tsv.gz",
      "http://ftp.ebi.ac.uk/pub/file.txt",
      "ftp://example.com:21/file",
      "/local/path/file.tsv",
      "",
      NA_character_
    )),
    c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)
  )
})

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

test_that("parse_input() validates invalid inputs", {
  expect_error(parse_input("nonexistent_file_path"))
  expect_error(parse_input())
})

test_that("parse_input() handles 0-row data frames cleanly", {
  empty_df <- dplyr::slice(make_synthetic_sumstat("37"), 0L)
  res <- parse_input(empty_df)
  expect_identical(nrow(res$tbl), 0L)
  expect_identical(res$tbl$rowid, integer())
})

test_that("prepare_input_columns() warns when column_names overrides existing columns and preserves swaps", {
  df <- make_synthetic_sumstat("37") |>
    dplyr::mutate(rowid = seq_len(dplyr::n()), BETA = B * 2, SAMPLE_N = N + 1L)

  expect_warning(
    prep <- prepare_input_columns(df, column_names = list(B = "BETA", N = "SAMPLE_N")),
    regexp = "Dropping existing column"
  )
  expect_equal(prep$tbl$B, df$BETA)
  expect_identical(prep$tbl$N, df$SAMPLE_N)

  # Swapping two existing columns succeeds without warning
  syn_with_id <- make_synthetic_sumstat("37") |>
    dplyr::mutate(rowid = seq_len(dplyr::n()))
  expect_no_warning(
    prep_swap <- prepare_input_columns(
      syn_with_id,
      column_names = list(EffectAllele = "OtherAllele", OtherAllele = "EffectAllele")
    )
  )
  expect_identical(prep_swap$tbl$EffectAllele, syn_with_id$OtherAllele)
  expect_identical(prep_swap$tbl$OtherAllele, syn_with_id$EffectAllele)
})

test_that("select_correct_columns() safely handles character OR and character CaseN/ControlN", {
  df_or <- make_synthetic_sumstat("37") |>
    dplyr::mutate(OR = as.character(exp(B))) |>
    dplyr::select(-B)
  df_or$OR[1L] <- "."
  df_or$OR[2L] <- "-1.5"

  res_or <- select_correct_columns(df_or)
  expect_true(is.na(res_or$B[1L]) && !is.nan(res_or$B[1L]))
  expect_true(is.na(res_or$B[2L]) && !is.nan(res_or$B[2L]))
  expect_equal(res_or$B[3:5], make_synthetic_sumstat("37")$B[3:5], tolerance = 1e-6)

  df_n <- make_synthetic_sumstat("37") |>
    dplyr::select(-N) |>
    dplyr::mutate(CaseN = as.character(10000L), ControlN = as.character(20000L))
  df_n$CaseN[1L] <- "."
  res_n <- select_correct_columns(df_n)
  expect_true(is.na(res_n$N[1L]))
  expect_true(is.na(res_n$EffectiveN[1L]))
  expect_equal(res_n$N[2:5], rep(30000, 4))
})

test_that("prepare_input_columns() rejects unnamed, duplicate-target, and duplicate-source column_names", {
  df <- make_synthetic_sumstat("37") |>
    dplyr::mutate(rowid = seq_len(dplyr::n()), BETA = B)

  expect_error(
    prepare_input_columns(df, column_names = list("BETA")),
    regexp = "must be named"
  )
  expect_error(
    prepare_input_columns(df, column_names = list(B = "BETA", B = "SE")),
    regexp = "duplicate target"
  )
  expect_error(
    prepare_input_columns(df, column_names = list(B = "BETA", Z = "BETA")),
    regexp = "same source column"
  )
})
