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
