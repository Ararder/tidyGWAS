test_that("flag_indels() detects multi-base and D/I/R alleles case-insensitively", {
  df <- dplyr::tibble(
    EffectAllele = c("A", "at", "D", "i", "R", "g"),
    OtherAllele  = c("G", "A",  "I", "A", "A", "c")
  )
  res <- flag_indels(df)
  expect_identical(res$indel, c(FALSE, TRUE, TRUE, TRUE, TRUE, FALSE))
  expect_identical(res$EffectAllele, c("A", "AT", "D", "I", "R", "G"))
  expect_identical(res$OtherAllele, c("G", "A", "I", "A", "A", "C"))

  n_indels <- flag_indels(pval_as_char_df) |>
    dplyr::filter(indel) |>
    nrow()
  expect_identical(n_indels, 1839L)
})

test_that("flag_invalid_rsid() detects valid and invalid RSID formats", {
  valid_rsids <- c("rs2321", "rs12331230", "Rs100", "rS94", "RS12313")
  not_valid_rsids <- c(
    "ss12313", "X:123213:A:C", "Y_12123123_A_T",
    "14:043824", "rs12331230_A_C", "14:043824:rs12331230"
  )
  examples <- rep(c(valid_rsids, not_valid_rsids), length.out = 27715)

  detected <- dplyr::mutate(pval_as_char_df, RSID = examples) |>
    flag_invalid_rsid() |>
    dplyr::filter(!invalid_rsid) |>
    dplyr::count(RSID) |>
    dplyr::pull(RSID)

  expect_setequal(detected, valid_rsids)
})

test_that("split_rsid_by_regex() parses valid CHR:POS formats and ignores malformed strings", {
  valid <- c("Y:10050_T_A", "X:10050_T_A", "14_96458_C_G", "14:96458:C:G", "13-1400000", "chr1:12345")
  not_valid <- c(
    "ss12313", "X:123XY13:A:C", "LL_12123123_A_T",
    "14:043824YXZ", "rs12331230_A_C", "14:043824:rs12331230", "."
  )
  df <- dplyr::tibble(
    rowid = seq_along(c(valid, not_valid)),
    RSID = c(valid, not_valid)
  )

  parsed <- split_rsid_by_regex(df)
  expect_setequal(parsed$RSID, valid)
  expect_false(any(not_valid %in% parsed$RSID))

  # 0-match case returns 0-row tibble with consistent schema
  empty_parsed <- split_rsid_by_regex(dplyr::tibble(rowid = 1L, RSID = "."))
  expect_identical(nrow(empty_parsed), 0L)
  expect_true(all(c("rowid", "RSID", "CHR", "POS", "EffectAllele", "OtherAllele") %in% colnames(empty_parsed)))
})

test_that("strand_flip() complements single-base ACGT alleles and leaves indels intact", {
  df <- dplyr::tibble(
    EffectAllele = c("A", "T", "G", "C", "AT"),
    OtherAllele  = c("G", "C", "A", "T", "A")
  )
  flipped <- strand_flip(df)
  expect_identical(flipped$EffectAllele, c("T", "A", "C", "G", "AT"))
  expect_identical(flipped$OtherAllele, c("C", "G", "T", "A", "T"))

  # Double flip is identity
  expect_identical(strand_flip(strand_flip(df)), df)
})

test_that("flag_duplicates() marks all rows in duplicate sets across all four key modes", {
  df <- dplyr::tibble(
    CHR = c("1", "1", "1", "2"),
    POS = c(100L, 100L, 100L, 200L),
    RSID = c("rs1", "rs1", "rs2", "rs3"),
    EffectAllele = c("A", "A", "G", "C"),
    OtherAllele = c("G", "T", "A", "T")
  )

  expect_identical(flag_duplicates(df, "rsid")$dup_rsid, c(TRUE, TRUE, FALSE, FALSE))
  expect_identical(flag_duplicates(df, "chr_pos")$dup_chr_pos, c(TRUE, TRUE, TRUE, FALSE))
  expect_identical(flag_duplicates(df, "rsid_ref_alt")$dup_rsid_ref_alt, c(FALSE, FALSE, FALSE, FALSE))

  df_exact <- dplyr::bind_rows(df, dplyr::slice(df, 1L))
  expect_identical(flag_duplicates(df_exact, "chr_pos_ref_alt")$dup_chr_pos_ref_alt, c(TRUE, FALSE, FALSE, FALSE, TRUE))
  expect_identical(flag_duplicates(df_exact, "rsid_ref_alt")$dup_rsid_ref_alt, c(TRUE, FALSE, FALSE, FALSE, TRUE))
  expect_error(flag_duplicates(dplyr::select(df, -RSID), "rsid"), "RSID")
})

test_that("flag_invalid_rsid() rejects malformed 'r<digits>' without 's'", {
  syn_dbsnp <- make_synthetic_dbsnp()
  df <- dplyr::tibble(RSID = c("rs1000001", "Rs1000002", "r1000001", "R1000001"))
  flagged <- flag_invalid_rsid(df)
  expect_identical(flagged$invalid_rsid, c(FALSE, FALSE, TRUE, TRUE))

  syn_tbl <- make_synthetic_sumstat(build = "37") |>
    dplyr::select(-CHR, -POS) |>
    dplyr::mutate(RSID = dplyr::if_else(RSID == "rs1000001", "r1000001", RSID))
  out_dir <- file.path(withr::local_tempdir(), "run")

  res <- tidyGWAS(tbl = syn_tbl, dbsnp_path = syn_dbsnp, output_dir = out_dir)
  inv_file <- file.path(out_dir, "pipeline_info", "removed_invalid_rsid.parquet")
  expect_true(file.exists(inv_file))
  expect_identical(nrow(res), 4L)
})
