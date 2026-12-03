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

test_that("tidyGWAS() preserves full schema and invariants across all empty/0-row exit stages", {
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

  # Reference non-empty run defines the canonical output schema
  ref_dir <- file.path(withr::local_tempdir(), "ref")
  ref_res <- tidyGWAS(base_snps, dbsnp_path = syn_dbsnp, output_dir = ref_dir)
  expect_valid_tidygwas_output(ref_res, out_dir = ref_dir, input_nrow = 5L)

  # All-stage 0-row matrix: every exit stage must match ref_res schema & types exactly
  zero_dir <- file.path(withr::local_tempdir(), "zero")
  res_0 <- tidyGWAS(dplyr::slice(base_snps, 0L), dbsnp_path = syn_dbsnp, output_dir = zero_dir)
  expect_identical(nrow(res_0), 0L)
  expect_valid_tidygwas_output(res_0, out_dir = zero_dir, input_nrow = 0L, reference_schema = ref_res)

  # 0-row input with character stat columns (validate_sumstat returns early) must still coerce types
  char_0 <- dplyr::slice(base_snps, 0L) |>
    dplyr::mutate(B = character(), SE = character(), P = character(), EAF = character(), N = character())
  char0_dir <- file.path(withr::local_tempdir(), "char0")
  res_char0 <- tidyGWAS(char_0, dbsnp_path = syn_dbsnp, output_dir = char0_dir)
  expect_identical(nrow(res_char0), 0L)
  expect_valid_tidygwas_output(res_char0, out_dir = char0_dir, input_nrow = 0L, reference_schema = ref_res)

  # Indel-only input under keep, qc, and remove
  ik_dir <- file.path(withr::local_tempdir(), "ik")
  res_ik <- tidyGWAS(base_indels, dbsnp_path = syn_dbsnp, indel_strategy = "keep", output_dir = ik_dir)
  expect_identical(nrow(res_ik), 3L)
  expect_true(all(res_ik$indel))
  expect_valid_tidygwas_output(res_ik, out_dir = ik_dir, input_nrow = 3L, reference_schema = ref_res)

  iq_dir <- file.path(withr::local_tempdir(), "iq")
  res_iq <- tidyGWAS(base_indels, dbsnp_path = syn_dbsnp, indel_strategy = "qc", output_dir = iq_dir)
  expect_identical(nrow(res_iq), 3L)
  expect_setequal(res_iq$RSID, base_indels$RSID)
  expect_valid_tidygwas_output(res_iq, out_dir = iq_dir, input_nrow = 3L, reference_schema = ref_res)

  ir_dir <- file.path(withr::local_tempdir(), "ir")
  res_ir <- tidyGWAS(base_indels, dbsnp_path = syn_dbsnp, indel_strategy = "remove", output_dir = ir_dir)
  expect_identical(nrow(res_ir), 0L)
  expect_valid_tidygwas_output(res_ir, out_dir = ir_dir, input_nrow = 3L, reference_schema = ref_res)

  # All rows filtered by min_EAF, validation (SE = -1), mixed critical NAs, and RSID-only validation
  meaf_dir <- file.path(withr::local_tempdir(), "meaf")
  res_meaf <- tidyGWAS(dplyr::mutate(base_snps, EAF = 0.01), dbsnp_path = syn_dbsnp, min_EAF = 0.20, output_dir = meaf_dir)
  expect_identical(nrow(res_meaf), 0L)
  expect_valid_tidygwas_output(res_meaf, out_dir = meaf_dir, input_nrow = 5L, reference_schema = ref_res)

  badse_dir <- file.path(withr::local_tempdir(), "badse")
  res_badse <- tidyGWAS(dplyr::mutate(base_snps, SE = -1), dbsnp_path = syn_dbsnp, output_dir = badse_dir)
  expect_identical(nrow(res_badse), 0L)
  expect_valid_tidygwas_output(res_badse, out_dir = badse_dir, input_nrow = 5L, reference_schema = ref_res)

  mixed_na <- dplyr::slice(base_snps, 1:2)
  mixed_na$CHR[1L] <- NA_character_
  mixed_na$POS[2L] <- NA_integer_
  mna_dir <- file.path(withr::local_tempdir(), "mna")
  res_na <- tidyGWAS(mixed_na, dbsnp_path = syn_dbsnp, output_dir = mna_dir)
  expect_identical(nrow(res_na), 0L)
  expect_valid_tidygwas_output(res_na, out_dir = mna_dir, input_nrow = 2L, reference_schema = ref_res)

  rsid_badse_dir <- file.path(withr::local_tempdir(), "rsid_badse")
  rsid_badse <- dplyr::select(base_snps, -CHR, -POS) |> dplyr::mutate(SE = -1)
  res_rsid0 <- tidyGWAS(rsid_badse, dbsnp_path = syn_dbsnp, output_dir = rsid_badse_dir)
  expect_identical(nrow(res_rsid0), 0L)
  expect_valid_tidygwas_output(res_rsid0, out_dir = rsid_badse_dir, input_nrow = 5L, reference_schema = ref_res)

  # Early 0-row exit (SE = -1, before repair_ids) must work cleanly with est_ancestry = TRUE & flag_discrep_freq
  ref_fl_dir <- file.path(withr::local_tempdir(), "ref_fl")
  ref_fl <- tidyGWAS(base_snps, dbsnp_path = syn_dbsnp, flag_discrep_freq = "EUR", output_dir = ref_fl_dir)
  anc_early_dir <- file.path(withr::local_tempdir(), "anc_early")
  expect_warning(
    res_anc_early <- tidyGWAS(
      dplyr::mutate(base_snps, SE = -1),
      dbsnp_path = syn_dbsnp,
      build = "37",
      est_ancestry = TRUE,
      flag_discrep_freq = "EUR",
      output_dir = anc_early_dir
    ),
    regexp = "0 variants survived"
  )
  expect_identical(nrow(res_anc_early), 0L)
  expect_valid_tidygwas_output(res_anc_early, out_dir = anc_early_dir, input_nrow = 5L, reference_schema = ref_fl)
})

test_that("tidyGWAS() validates convert_p, min_EAF, and EAF requirements for est_ancestry and flag_discrep_freq", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn_tbl <- make_synthetic_sumstat("37")

  expect_error(
    tidyGWAS(syn_tbl, dbsnp_path = syn_dbsnp, convert_p = -1, output_dir = file.path(withr::local_tempdir(), "negp")),
    regexp = "convert_p"
  )
  expect_error(
    tidyGWAS(syn_tbl, dbsnp_path = syn_dbsnp, min_EAF = NA_real_, output_dir = file.path(withr::local_tempdir(), "naeaf")),
    regexp = "min_EAF"
  )
  expect_error(
    tidyGWAS(syn_tbl, dbsnp_path = syn_dbsnp, min_EAF = NaN, output_dir = file.path(withr::local_tempdir(), "naneaf")),
    regexp = "min_EAF"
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

  # 0 surviving variants at dbSNP with est_ancestry = TRUE warns and skips cleanly
  no_match <- dplyr::mutate(syn_tbl, POS = POS + 777L)
  expect_warning(
    res_anc0 <- tidyGWAS(no_match, dbsnp_path = syn_dbsnp, build = "37", est_ancestry = TRUE, output_dir = file.path(withr::local_tempdir(), "anc0")),
    regexp = "0 variants survived"
  )
  expect_identical(nrow(res_anc0), 0L)
})

test_that("tidyGWAS() deduplicates ChrPos variants that only become duplicates after normalization", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn <- make_synthetic_sumstat("37")
  dup_row <- dplyr::slice(syn, 1L) |>
    dplyr::mutate(CHR = "chr1", EffectAllele = " g ", OtherAllele = " a ", P = 0.5)
  tbl_in <- dplyr::bind_rows(syn, dup_row)

  out_dir <- file.path(withr::local_tempdir(), "post_norm_dup")
  res <- tidyGWAS(tbl_in, dbsnp_path = syn_dbsnp, allow_duplications = FALSE, output_dir = out_dir)
  expect_valid_tidygwas_output(res, out_dir = out_dir, input_nrow = 6L)
  expect_identical(nrow(res), 5L)
  expect_identical(sum(res$RSID == "rs1000001"), 1L)
  expect_false(any(res$multi_allelic))
})

test_that("tidyGWAS() handles RSID-only integer RSIDs with indels and all-invalid indels under qc", {
  syn_dbsnp <- make_synthetic_dbsnp()
  # All indels fail validation (SE = -1) under indel_strategy = 'qc' -> skips map_indels_dbsnp cleanly
  bad_indels <- dplyr::tibble(
    CHR = "1", POS = 700000L, RSID = "rs3000001",
    EffectAllele = "AT", OtherAllele = "A",
    B = 0.03, SE = -1, P = 0.01, EAF = 0.20, N = 50000L
  )
  tbl_mix <- dplyr::bind_rows(make_synthetic_sumstat("37"), bad_indels)
  out_qc <- file.path(withr::local_tempdir(), "bad_indel_qc")
  res_qc <- tidyGWAS(tbl_mix, dbsnp_path = syn_dbsnp, indel_strategy = "qc", output_dir = out_qc)
  expect_valid_tidygwas_output(res_qc, out_dir = out_qc, input_nrow = 6L)
  expect_identical(nrow(res_qc), 5L)
  expect_false(any(res_qc$indel))

  # RSID-only with integer RSID and kept indel does not crash bind_rows on RSID type
  rsid_int <- dplyr::tibble(
    RSID = c(1000001L, 3000001L),
    EffectAllele = c("G", "AT"),
    OtherAllele = c("A", "A"),
    B = c(0.05, 0.03),
    SE = c(0.01, 0.01),
    P = c(5.7e-7, 0.01)
  )
  out_int <- file.path(withr::local_tempdir(), "rsid_int_indel")
  res_int <- tidyGWAS(rsid_int, dbsnp_path = syn_dbsnp, indel_strategy = "keep", output_dir = out_int)
  expect_valid_tidygwas_output(res_int, out_dir = out_int, input_nrow = 2L)
  expect_identical(nrow(res_int), 1L)
  expect_true(res_int$indel)
})

test_that("tidyGWAS() supports save_raw = FALSE while preserving full removal accounting", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn <- make_synthetic_sumstat("37")
  syn$SE[2L] <- -1

  out_false <- file.path(withr::local_tempdir(), "no_raw")
  res_false <- tidyGWAS(syn, dbsnp_path = syn_dbsnp, save_raw = FALSE, output_dir = out_false)
  expect_valid_tidygwas_output(res_false, out_dir = out_false, input_nrow = 5L)
  expect_identical(nrow(res_false), 4L)
  expect_false(dir.exists(file.path(out_false, "raw")))
  meta <- yaml::read_yaml(file.path(out_false, "metadata.yaml"))
  expect_false(meta$save_raw)

  out_true <- file.path(withr::local_tempdir(), "with_raw")
  res_true <- tidyGWAS(syn, dbsnp_path = syn_dbsnp, save_raw = TRUE, output_dir = out_true)
  expect_identical(res_false, res_true)
  expect_true(dir.exists(file.path(out_true, "raw")))

  expect_error(
    tidyGWAS(syn, dbsnp_path = syn_dbsnp, save_raw = "no", output_dir = file.path(withr::local_tempdir(), "bad_sr")),
    regexp = "save_raw"
  )
})
