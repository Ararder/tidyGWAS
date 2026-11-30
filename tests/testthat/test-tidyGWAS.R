# tidyGWAS end-to-end integration & contract tests ----------------------------

test_that("tidyGWAS() parses file from disk with custom column_names and preserves values", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn_tbl <- make_synthetic_sumstat("37") |>
    dplyr::rename(
      chrom = CHR,
      position = POS,
      SNP = RSID,
      A1 = EffectAllele,
      A2 = OtherAllele
    )
  column_map <- list(
    CHR = "chrom",
    POS = "position",
    RSID = "SNP",
    EffectAllele = "A1",
    OtherAllele = "A2"
  )

  file <- withr::local_tempfile(fileext = ".csv")
  arrow::write_csv_arrow(syn_tbl, file)
  out_dir <- file.path(withr::local_tempdir(), "run")

  res <- tidyGWAS(
    tbl = file,
    dbsnp_path = syn_dbsnp,
    column_names = column_map,
    output_dir = out_dir,
    output_format = "parquet"
  )

  expect_identical(nrow(res), nrow(syn_tbl))
  expect_identical(sort(res$RSID), sort(syn_tbl$SNP))
  expect_true(file.exists(file.path(out_dir, "metadata.yaml")))
  meta <- yaml::read_yaml(file.path(out_dir, "metadata.yaml"))
  expect_identical(meta$rows_start, nrow(syn_tbl))
  expect_identical(meta$rows_end, nrow(res))
  expect_identical(meta$inferred_build, "37")
})

test_that("tidyGWAS() lifts GRCh38 inputs to GRCh37, handles merged RSIDs, and respects options", {
  syn_dbsnp <- make_synthetic_dbsnp()

  # GRCh38 input -> inferred build "38", exact POS_37 liftover
  syn_38 <- make_synthetic_sumstat("38")
  res_38 <- tidyGWAS(
    tbl = syn_38,
    dbsnp_path = syn_dbsnp,
    output_dir = file.path(withr::local_tempdir(), "b38")
  )
  ord_38 <- res_38[match(syn_38$RSID, res_38$RSID), ]
  expect_identical(ord_38$POS_37, make_synthetic_sumstat("37")$POS)
  expect_identical(ord_38$POS_38, syn_38$POS)

  # RSID-only mode updates merged rs9999001 -> rs1000001
  merged_tbl <- make_synthetic_sumstat("37") |>
    dplyr::select(-CHR, -POS) |>
    dplyr::mutate(RSID = dplyr::if_else(RSID == "rs1000001", "rs9999001", RSID))
  merged_dir <- file.path(withr::local_tempdir(), "merged")
  res_merged <- tidyGWAS(merged_tbl, dbsnp_path = syn_dbsnp, output_dir = merged_dir)
  expect_true("rs1000001" %in% res_merged$RSID)
  expect_false("rs9999001" %in% res_merged$RSID)
  expect_true(file.exists(file.path(merged_dir, "pipeline_info", "updated_rsid.parquet")))

  # convert_p replaces P == 0; repair_cols = FALSE skips Z imputation; N/CaseN/ControlN overrides
  opts_tbl <- make_synthetic_sumstat("37") |>
    dplyr::select(-N) |>
    dplyr::mutate(P = dplyr::if_else(dplyr::row_number() == 1L, 0, P))
  res_opts <- tidyGWAS(
    tbl = opts_tbl,
    dbsnp_path = syn_dbsnp,
    CaseN = 10000L,
    ControlN = 20000L,
    convert_p = 1e-250,
    repair_cols = FALSE,
    logfile = TRUE,
    output_dir = file.path(withr::local_tempdir(), "opts")
  )
  expect_false("Z" %in% colnames(res_opts))
  expect_identical(res_opts$N[1L], 30000L)
  expect_identical(res_opts$EffectiveN[1L], as.integer(round(4 / (1 / 10000 + 1 / 20000))))
  expect_equal(res_opts$P[match("rs1000001", res_opts$RSID)], 1e-250)
})

test_that("tidyGWAS() handles allow_duplications = TRUE without dropping duplicate variants", {
  syn_dbsnp <- make_synthetic_dbsnp()
  base <- make_synthetic_sumstat("37")
  dup_tbl <- dplyr::bind_rows(base, dplyr::slice(base, 1:2))

  res <- tidyGWAS(
    tbl = dup_tbl,
    dbsnp_path = syn_dbsnp,
    allow_duplications = TRUE,
    output_dir = file.path(withr::local_tempdir(), "dup")
  )

  expect_identical(nrow(res), nrow(dup_tbl))
  expect_identical(sort(res$rowid), seq_len(nrow(dup_tbl)))
})

test_that("tidyGWAS() handles indel strategies on pval_as_char_df with exact regression counts", {
  cleaned_rm <- tidyGWAS(
    tbl = pval_as_char_df,
    dbsnp_path = dbsnp_path,
    indel_strategy = "remove",
    output_dir = file.path(withr::local_tempdir(), "rm")
  )
  expect_identical(sum(cleaned_rm$indel), 0L)
  expect_true(nrow(cleaned_rm) < nrow(pval_as_char_df) - 1500L)

  cleaned_keep <- tidyGWAS(
    tbl = pval_as_char_df,
    dbsnp_path = dbsnp_path,
    indel_strategy = "keep",
    output_dir = file.path(withr::local_tempdir(), "keep")
  )
  expect_identical(nrow(cleaned_keep), nrow(pval_as_char_df) - 161L)
  expect_identical(sum(cleaned_keep$indel), 1835L)
  expect_false("POS" %in% colnames(cleaned_keep))

  cleaned_qc <- tidyGWAS(
    tbl = pval_as_char_df,
    dbsnp_path = dbsnp_path,
    indel_strategy = "qc",
    output_dir = file.path(withr::local_tempdir(), "qc")
  )
  expect_identical(nrow(cleaned_qc), 27408L)
  expect_identical(sum(cleaned_qc$indel), 1689L)
})

test_that("tidyGWAS() handles RSID-only, CHR:POS-only, and CHR:POS duplicates in RSID", {
  # Standard CHR+POS+RSID regression count
  cleaned <- tidyGWAS(
    tbl = test_sumstat,
    dbsnp_path = dbsnp_path,
    output_dir = file.path(withr::local_tempdir(), "std")
  )
  expect_identical(nrow(cleaned), 99979L)

  # CHR+POS without RSID matches identical row count
  cleaned_chrpos <- tidyGWAS(
    tbl = dplyr::select(test_sumstat, -RSID),
    dbsnp_path = dbsnp_path,
    output_dir = file.path(withr::local_tempdir(), "chrpos")
  )
  expect_identical(nrow(cleaned_chrpos), 99979L)

  # RSID-only (with both rs* and CHR:POS entries)
  cleaned_rsid <- tidyGWAS(
    tbl = dplyr::select(test_sumstat, -CHR, -POS),
    dbsnp_path = dbsnp_path,
    output_dir = file.path(withr::local_tempdir(), "rsid")
  )
  expect_identical(nrow(cleaned_rsid), 99977L)

  # Duplicate CHR:POS inside RSID column deduplicates against existing RSID row
  syn_dbsnp <- make_synthetic_dbsnp()
  syn_base <- make_synthetic_sumstat("37")
  dup_chrpos <- dplyr::slice(syn_base, 1L) |>
    dplyr::mutate(RSID = paste0(CHR, ":", POS), P = 0.9)
  rsid_with_dup <- dplyr::bind_rows(syn_base, dup_chrpos) |>
    dplyr::select(-CHR, -POS)
  res_dedup <- tidyGWAS(
    tbl = rsid_with_dup,
    dbsnp_path = syn_dbsnp,
    output_dir = file.path(withr::local_tempdir(), "dedup")
  )
  expect_identical(nrow(res_dedup), nrow(syn_base))
})

test_that("tidyGWAS() enforces minimum required columns", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn_tbl <- make_synthetic_sumstat("37")

  res_rsid <- tidyGWAS(
    tbl = dplyr::select(syn_tbl, RSID, EffectAllele, OtherAllele),
    dbsnp_path = syn_dbsnp,
    output_dir = file.path(withr::local_tempdir(), "min_rsid")
  )
  expect_identical(nrow(res_rsid), nrow(syn_tbl))

  res_chrpos <- tidyGWAS(
    tbl = dplyr::select(syn_tbl, CHR, POS, EffectAllele, OtherAllele),
    dbsnp_path = syn_dbsnp,
    output_dir = file.path(withr::local_tempdir(), "min_chrpos")
  )
  expect_identical(nrow(res_chrpos), nrow(syn_tbl))

  expect_error(
    tidyGWAS(
      tbl = dplyr::select(syn_tbl, CHR, EffectAllele, OtherAllele),
      dbsnp_path = syn_dbsnp,
      output_dir = file.path(withr::local_tempdir(), "min_err")
    ),
    "CHR and POS or RSID"
  )
})

test_that("tidyGWAS() imputes allele frequencies end-to-end for EUR and AFR", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn_no_eaf <- make_synthetic_sumstat("37") |>
    dplyr::select(-EAF)

  res_eur <- tidyGWAS(
    tbl = syn_no_eaf,
    dbsnp_path = syn_dbsnp,
    impute_freq = "EUR",
    output_dir = file.path(withr::local_tempdir(), "eur")
  )
  expect_equal(
    res_eur$EAF[match(syn_no_eaf$RSID, res_eur$RSID)],
    c(0.25, 0.70, 0.15, 0.40, 0.65)
  )

  res_afr <- tidyGWAS(
    tbl = syn_no_eaf,
    dbsnp_path = syn_dbsnp,
    impute_freq = "AFR",
    output_dir = file.path(withr::local_tempdir(), "afr")
  )
  expect_equal(
    res_afr$EAF[match(syn_no_eaf$RSID, res_afr$RSID)],
    c(0.45, 0.90, 0.50, 0.20, 0.40)
  )
})

test_that("tidyGWAS() writes discrep_freq flag and respects min_EAF threshold", {
  out_discrep <- file.path(withr::local_tempdir(), "discrep")
  main <- tidyGWAS(
    tbl = test_sumstat,
    dbsnp_path = dbsnp_path,
    flag_discrep_freq = "AFR",
    output_dir = out_discrep
  )
  disk <- arrow::open_dataset(file.path(out_discrep, "tidyGWAS_hivestyle")) |> dplyr::collect()
  expect_true("discrep_freq" %in% colnames(disk))
  expect_identical(nrow(disk), nrow(main))

  res_eaf <- tidyGWAS(
    tbl = make_synthetic_sumstat("37"),
    dbsnp_path = make_synthetic_dbsnp(),
    min_EAF = 0.20,
    output_dir = file.path(withr::local_tempdir(), "mineaf")
  )
  expect_true(all(res_eaf$EAF >= 0.20 & res_eaf$EAF <= 0.80))
  expect_identical(nrow(res_eaf), 4L)
})

test_that("tidyGWAS() estimates ancestry composition and writes ancestry_estimates.tsv", {
  output_dir <- file.path(withr::local_tempdir(), "anc")
  res <- tidyGWAS(tbl, dbsnp_path = dbsnp_path, est_ancestry = TRUE, output_dir = output_dir)

  anc_path <- fs::path(output_dir, "ancestry_estimates.tsv")
  expect_true(file.exists(anc_path))
  anc <- data.table::fread(anc_path)
  expect_true(all(c("ancestry", "est") %in% colnames(anc)))
  expect_equal(sum(anc$est), 1, tolerance = 1e-4)
  expect_identical(nrow(res), 99979L)
})

test_that("min_EAF logs removed rows so identify_removed_rows() accounts for them", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn_tbl <- make_synthetic_sumstat(build = "37")
  out_dir <- file.path(withr::local_tempdir(), "run")

  msgs <- character()
  res <- withCallingHandlers(
    tidyGWAS(
      tbl = syn_tbl,
      dbsnp_path = syn_dbsnp,
      min_EAF = 0.20,
      output_dir = out_dir
    ),
    message = \(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )

  expect_identical(nrow(res), 4L)
  expect_false("rs1000003" %in% res$RSID)
  expect_false(any(grepl("Could not track why some rows were removed", msgs, fixed = TRUE)))
  rem_file <- file.path(out_dir, "pipeline_info", "removed_min_eaf.parquet")
  expect_true(file.exists(rem_file))
  expect_identical(arrow::read_parquet(rem_file)$rowid, 3L)
})

test_that("tidyGWAS() handles empty SNP/main tracks cleanly (0-row, indel-only, all-filtered)", {
  syn_dbsnp <- make_synthetic_dbsnp()
  base_snps <- make_synthetic_sumstat("37")
  base_indels <- dplyr::tibble(
    CHR = c("1", "1", "21"),
    POS = c(700000L, 800000L, 16000000L),
    RSID = c("rs3000001", "rs3000002", "rs3000003"),
    EffectAllele = c("AT", "C", "TGA"),
    OtherAllele = c("A", "CG", "T"),
    B = c(0.03, -0.02, 0.04),
    SE = c(0.01, 0.01, 0.01),
    P = c(0.0027, 0.0455, 6.3e-5),
    EAF = c(0.20, 0.30, 0.20),
    N = c(50000L, 50000L, 50000L)
  )

  # 0-row input
  res_0 <- tidyGWAS(dplyr::slice(base_snps, 0L), dbsnp_path = syn_dbsnp, output_dir = file.path(withr::local_tempdir(), "zero"))
  expect_identical(nrow(res_0), 0L)

  # Indel-only input under keep, qc, and remove
  res_ik <- tidyGWAS(base_indels, dbsnp_path = syn_dbsnp, indel_strategy = "keep", output_dir = file.path(withr::local_tempdir(), "ik"))
  expect_identical(nrow(res_ik), 3L)
  expect_true(all(res_ik$indel))

  res_iq <- tidyGWAS(base_indels, dbsnp_path = syn_dbsnp, indel_strategy = "qc", output_dir = file.path(withr::local_tempdir(), "iq"))
  expect_identical(nrow(res_iq), 3L)
  expect_setequal(res_iq$RSID, base_indels$RSID)

  res_ir <- tidyGWAS(base_indels, dbsnp_path = syn_dbsnp, indel_strategy = "remove", output_dir = file.path(withr::local_tempdir(), "ir"))
  expect_identical(nrow(res_ir), 0L)

  # All rows filtered by min_EAF, validation, and mixed critical NAs
  res_meaf <- tidyGWAS(dplyr::mutate(base_snps, EAF = 0.01), dbsnp_path = syn_dbsnp, min_EAF = 0.20, output_dir = file.path(withr::local_tempdir(), "meaf"))
  expect_identical(nrow(res_meaf), 0L)

  res_badse <- tidyGWAS(dplyr::mutate(base_snps, SE = -1), dbsnp_path = syn_dbsnp, output_dir = file.path(withr::local_tempdir(), "badse"))
  expect_identical(nrow(res_badse), 0L)

  mixed_na <- dplyr::slice(base_snps, 1:2)
  mixed_na$CHR[1L] <- NA_character_
  mixed_na$POS[2L] <- NA_integer_
  res_na <- tidyGWAS(mixed_na, dbsnp_path = syn_dbsnp, output_dir = file.path(withr::local_tempdir(), "mna"))
  expect_identical(nrow(res_na), 0L)
})

test_that("tidyGWAS() validates convert_p bounds and EAF requirements for est_ancestry and flag_discrep_freq", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn_tbl <- make_synthetic_sumstat("37")

  expect_error(
    tidyGWAS(syn_tbl, dbsnp_path = syn_dbsnp, convert_p = -1, output_dir = file.path(withr::local_tempdir(), "negp")),
    regexp = "convert_p"
  )
  # Integer 0L is accepted cleanly
  res_0l <- tidyGWAS(syn_tbl, dbsnp_path = syn_dbsnp, convert_p = 0L, output_dir = file.path(withr::local_tempdir(), "intp"))
  expect_identical(nrow(res_0l), 5L)

  no_eaf <- dplyr::select(syn_tbl, -EAF)
  expect_error(
    tidyGWAS(no_eaf, dbsnp_path = syn_dbsnp, est_ancestry = TRUE, output_dir = file.path(withr::local_tempdir(), "noeaf_anc")),
    regexp = "EAF"
  )
  expect_error(
    tidyGWAS(no_eaf, dbsnp_path = syn_dbsnp, flag_discrep_freq = "EUR", output_dir = file.path(withr::local_tempdir(), "noeaf_fl")),
    regexp = "EAF"
  )

  # 0 surviving variants with est_ancestry = TRUE warns and skips cleanly
  no_match <- dplyr::mutate(syn_tbl, POS = POS + 777L)
  expect_warning(
    res_anc0 <- tidyGWAS(no_match, dbsnp_path = syn_dbsnp, build = "37", est_ancestry = TRUE, output_dir = file.path(withr::local_tempdir(), "anc0")),
    regexp = "0 variants survived"
  )
  expect_identical(nrow(res_anc0), 0L)
})
