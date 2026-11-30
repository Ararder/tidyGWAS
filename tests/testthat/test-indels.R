test_that("detect_indels() separates indels cleanly across remove, keep, and qc strategies", {
  syn_dbsnp <- make_synthetic_dbsnp()
  # ALT-effect indels matching make_synthetic_dbsnp() + 1 unmatched indel
  indels_in <- dplyr::tibble(
    CHR = c("1", "1", "21", "1"),
    POS = c(700000L, 800000L, 16000000L, 999999L),
    RSID = c("rs3000001", "rs3000002", "rs3000003", "rs_unmatched"),
    EffectAllele = c("AT", "C", "TGA", "GG"),
    OtherAllele = c("A", "CG", "T", "G"),
    B = c(0.03, -0.02, 0.04, 0.01),
    SE = c(0.01, 0.01, 0.01, -0.5),
    P = c(0.0027, 0.0455, 6.3e-5, 0.5),
    EAF = c(0.20, 0.30, 0.20, 0.25),
    N = c(50000L, 50000L, 50000L, 50000L)
  )
  full_in <- dplyr::bind_rows(make_synthetic_sumstat("37"), indels_in) |>
    dplyr::mutate(rowid = seq_len(dplyr::n()))

  # Strategy: remove
  fp_rm <- setup_pipeline_paths(file.path(withr::local_tempdir(), "rm"))
  res_rm <- detect_indels(full_in, indel_strategy = "remove", filepaths = fp_rm, convert_p = 1e-300, dbsnp_path = syn_dbsnp)
  expect_identical(nrow(res_rm$main), 5L)
  expect_identical(nrow(res_rm$indels), 0L)
  expect_true(file.exists(fp_rm$removed_indels))
  expect_identical(sort(arrow::read_parquet(fp_rm$removed_indels)$rowid), 6:9)

  # Strategy: keep (validates stats so row 9 with SE = -0.5 is removed)
  fp_keep <- setup_pipeline_paths(file.path(withr::local_tempdir(), "keep"))
  res_keep <- detect_indels(full_in, indel_strategy = "keep", filepaths = fp_keep, convert_p = 1e-300, dbsnp_path = syn_dbsnp)
  expect_identical(nrow(res_keep$main), 5L)
  expect_identical(sort(res_keep$indels$rowid), 6:8)

  # Strategy: qc (aligns valid indels to GRCh37 + GRCh38, logs unmatched)
  indels_valid_stats <- dplyr::mutate(full_in, SE = abs(SE))
  fp_qc <- setup_pipeline_paths(file.path(withr::local_tempdir(), "qc"))
  res_qc <- detect_indels(indels_valid_stats, indel_strategy = "qc", filepaths = fp_qc, convert_p = 1e-300, dbsnp_path = syn_dbsnp)
  expect_identical(nrow(res_qc$main), 5L)
  expect_identical(sort(res_qc$indels$RSID), c("rs3000001", "rs3000002", "rs3000003"))
  qc_ord <- res_qc$indels[match(c("rs3000001", "rs3000002", "rs3000003"), res_qc$indels$RSID), ]
  expect_identical(qc_ord$POS_37, c(700000L, 800000L, 16000000L))
  expect_identical(qc_ord$POS_38, c(710000L, 810000L, 16100000L))
  expect_identical(arrow::read_parquet(fp_qc$removed_indels)$rowid, 9L)
})

test_that("detect_indels() handles pval_as_char_df and indel-free inputs with qc strategy", {
  fp1 <- setup_pipeline_paths(file.path(withr::local_tempdir(), "pval"))
  res1 <- detect_indels(
    tbl = pval_as_char_df,
    indel_strategy = "qc",
    filepaths = fp1,
    convert_p = 0,
    dbsnp_path = dbsnp_path
  )
  expect_identical(nrow(res1$indels), 1689L)
  expect_true(all(c("POS_37", "POS_38", "REF_37", "REF_38", "RSID") %in% colnames(res1$indels)))

  fp2 <- setup_pipeline_paths(file.path(withr::local_tempdir(), "no_indels"))
  res2 <- detect_indels(
    tbl = tbl,
    indel_strategy = "qc",
    filepaths = fp2,
    convert_p = 0,
    dbsnp_path = dbsnp_path
  )
  expect_identical(nrow(res2$indels), 0L)
  expect_identical(nrow(res2$main), nrow(tbl))
})

test_that("indel_strategy = 'qc' retains indels in both ALT-effect and REF-effect orientations", {
  syn_dbsnp <- make_synthetic_dbsnp()
  indels <- dplyr::tibble(
    CHR = c("1", "1", "21"),
    POS = c(700000L, 800000L, 16000000L),
    RSID = c("rs3000001", "rs3000002", "rs3000003"),
    EffectAllele = c("AT", "C", "T"),
    OtherAllele = c("A", "CG", "TGA"),
    B = c(0.03, -0.02, 0.04),
    SE = c(0.01, 0.01, 0.01),
    P = c(0.0027, 0.0455, 6.3e-5),
    EAF = c(0.20, 0.30, 0.80),
    N = c(50000L, 50000L, 50000L)
  )
  tbl_in <- dplyr::bind_rows(make_synthetic_sumstat(build = "37"), indels)
  out_dir <- file.path(withr::local_tempdir(), "run")

  res <- tidyGWAS(
    tbl = tbl_in,
    dbsnp_path = syn_dbsnp,
    indel_strategy = "qc",
    output_dir = out_dir
  )

  kept_indels <- dplyr::filter(res, indel)
  expect_identical(nrow(kept_indels), 3L)
  expect_true("rs3000003" %in% kept_indels$RSID)
})

test_that("indel_strategy = 'keep' does not mark distinct indels at different loci as multi_allelic", {
  syn_dbsnp <- make_synthetic_dbsnp()
  indels <- dplyr::tibble(
    CHR = c("1", "21"),
    POS = c(700000L, 16000000L),
    RSID = c("rs3000001", "rs3000003"),
    EffectAllele = c("AT", "TGA"),
    OtherAllele = c("A", "T"),
    B = c(0.03, 0.04),
    SE = c(0.01, 0.01),
    P = c(0.0027, 6.3e-5),
    EAF = c(0.20, 0.20),
    N = c(50000L, 50000L)
  )
  tbl_in <- dplyr::bind_rows(make_synthetic_sumstat(build = "37"), indels)
  out_dir <- file.path(withr::local_tempdir(), "run")

  res <- tidyGWAS(
    tbl = tbl_in,
    dbsnp_path = syn_dbsnp,
    indel_strategy = "keep",
    output_dir = out_dir
  )

  kept_indels <- dplyr::filter(res, indel)
  expect_identical(nrow(kept_indels), 2L)
  expect_false(any(kept_indels$multi_allelic))
})
