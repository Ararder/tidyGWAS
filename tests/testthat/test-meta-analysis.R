test_that("align_to_ref() flips non-ref EffectAllele, negates B/Z, flips EAF, and drops incompatible rows", {
  df <- dplyr::tibble(
    CHR = c("1", "1", "1"),
    POS_37 = c(100L, 200L, 300L),
    POS_38 = c(110L, 210L, 310L),
    RSID = c("rs1", "rs2", "rs3"),
    EffectAllele = c("A", "G", "C"),
    OtherAllele  = c("G", "A", "T"),
    REF_38       = c("A", "A", "G"),
    REF_37       = c("A", "A", "G"),
    B   = c(0.10,  0.20, 0.30),
    Z   = c(2.0,   4.0,  6.0),
    EAF = c(0.30,  0.25, 0.40)
  )

  aligned <- align_to_ref(df, ref = "REF_38")

  # rs3 has neither allele == REF_38 ("G") -> dropped
  expect_identical(aligned$RSID, c("rs1", "rs2"))
  expect_identical(aligned$EffectAllele, c("A", "A"))
  expect_identical(aligned$OtherAllele, c("G", "G"))
  expect_equal(aligned$B, c(0.10, -0.20))
  expect_equal(aligned$Z, c(2.0, -4.0))
  expect_equal(aligned$EAF, c(0.30, 0.75))
})

test_that("meta_analyse() computes exact inverse-variance weighted B, SE, P, Q, and I2 across flipped alleles", {
  out_dir <- withr::local_tempdir()
  # Two cohorts measuring the same variant with opposite EffectAllele orientations
  c1 <- dplyr::tibble(
    CHR = "1", POS_37 = 100L, POS_38 = 110L, RSID = "rs1",
    EffectAllele = "A", OtherAllele = "G", REF_37 = "A", REF_38 = "A",
    B = 0.20, SE = 0.10, EAF = 0.30, N = 1000L
  )
  c2 <- dplyr::tibble(
    CHR = "1", POS_37 = 100L, POS_38 = 110L, RSID = "rs1",
    # Flipped alleles: EffectAllele=G with B=-0.40 => EffectAllele=A with B=+0.40, EAF=0.40
    EffectAllele = "G", OtherAllele = "A", REF_37 = "A", REF_38 = "A",
    B = -0.40, SE = 0.20, EAF = 0.60, N = 3000L
  )
  arrow::write_dataset(dplyr::group_by(c1, CHR), file.path(out_dir, "c1"))
  arrow::write_dataset(dplyr::group_by(c2, CHR), file.path(out_dir, "c2"))

  ds <- arrow::open_dataset(out_dir)
  res <- meta_analyse(ds, chromosomes = 1)

  # Exact IVW expectations
  w1 <- 1 / 0.10^2
  w2 <- 1 / 0.20^2
  exp_b <- (0.20 * w1 + 0.40 * w2) / (w1 + w2)
  exp_se <- 1 / sqrt(w1 + w2)
  exp_p <- stats::pnorm(-abs(exp_b / exp_se)) * 2
  exp_q <- w1 * (0.20 - exp_b)^2 + w2 * (0.40 - exp_b)^2
  exp_eaf <- (0.30 * 1000 + 0.40 * 3000) / 4000

  expect_identical(nrow(res), 1L)
  expect_identical(res$EffectAllele, "A")
  expect_identical(res$n_contributions, 2L)
  expect_equal(res$B, exp_b)
  expect_equal(res$SE, exp_se)
  expect_equal(res$P, exp_p)
  expect_equal(res$Q, exp_q)
  expect_equal(res$EAF, exp_eaf)
  expect_identical(res$N, 4000L)
})

test_that("meta-analysis works with variable number of columns", {
  ea <- c(0.1, 0.3, 0.3)
  n <- c(10, 15, 10)
  dset <- setup_test_data_meta_analysis(EAF = ea, N = n)

  res <- meta_analyse(dset)

  expect_false("INFO" %in% colnames(res))
  expected <- sum(ea * n) / sum(n)
  expect_equal(res$EAF, expected)
})

test_that("meta-analysis handles missing values in calculation of INFO/EAF", {
  ea <- c(0.1, 0.3, 0.3)
  n <- c(10, 15, NA)
  info <- c(0.6, 0.85, 1.3)
  dset <- setup_test_data_meta_analysis(EAF = ea, N = n, INFO = info)

  res <- meta_analyse(dset)

  expected <- sum(ea * n, na.rm = TRUE) / sum(n, na.rm = TRUE)
  expect_equal(res$EAF, expected)

  expected_i <- sum(info * n, na.rm = TRUE) / sum(n, na.rm = TRUE)
  expect_equal(res$INFO, expected_i)
})

test_that("meta-analysis works with EAF and not INFO", {
  vals <- c(0.1, 0.3, 0.3)
  n <- c(10, 15, 10)

  dset <- setup_test_data_meta_analysis(EAF = vals, N = n)
  res <- meta_analyse(dset)

  expect_false("INFO" %in% colnames(res))
  expect_equal(res$EAF, sum(vals * n) / sum(n))
})

test_that("meta-analysis works with INFO and not EAF", {
  vals <- c(0.1, 0.3, 0.3)
  n <- c(10, 15, 10)

  dset <- setup_test_data_meta_analysis(INFO = vals, N = n)
  res <- meta_analyse(dset)

  expect_false("EAF" %in% colnames(res))
  expect_equal(res$INFO, sum(vals * n) / sum(n))
})

test_that("meta-analysis correctly handles missing values in INFO and EAF across 10 traits", {
  ds <- setup_test_data_meta_analysis2(
    test_sumstat,
    n_variants_per_chr = 5,
    n_traits = 10,
    frac_missing_N = 0.1,
    frac_missing_EAF = 0.1,
    frac_missing_INFO = 0.1,
    drop_N_for_traits = FALSE,
    drop_EAF_for_traits = FALSE,
    drop_INFO_for_traits = FALSE,
    outdir = withr::local_tempdir()
  )
  df <- ds |> dplyr::collect()

  eaf_truth <-
    df |>
    dplyr::group_by(RSID, EffectAllele, OtherAllele) |>
    dplyr::select(RSID, EffectAllele, OtherAllele, EAF, N, INFO) |>
    dplyr::mutate(
      t = EAF * N,
      i = INFO * N,
      n_w_eaf = dplyr::if_else(is.na(EAF), 0, N),
      n_w_info = dplyr::if_else(is.na(INFO), 0, N)
    ) |>
    dplyr::summarise(
      EAF = sum(t, na.rm = TRUE) / sum(n_w_eaf, na.rm = TRUE),
      INFO = sum(i, na.rm = TRUE) / sum(n_w_info, na.rm = TRUE),
      N = sum(N, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(RSID, EffectAllele, OtherAllele)

  res <- meta_analyse(ds) |> dplyr::arrange(RSID, EffectAllele, OtherAllele)

  expect_equal(res$EAF, eaf_truth$EAF, tolerance = 1e-5)
  expect_equal(res$INFO, eaf_truth$INFO, tolerance = 1e-4)
  expect_equal(res$N, eaf_truth$N)
})

test_that("create_lake() + arrow::open_dataset() handles a lake mixing non-empty and 0-row tidyGWAS outputs", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn <- make_synthetic_sumstat("37")
  syn_with_x <- dplyr::bind_rows(
    syn,
    dplyr::tibble(
      CHR = "X", POS = 990000L, RSID = "rs2300001",
      EffectAllele = "T", OtherAllele = "C",
      B = 0.02, SE = 0.01, P = 0.0455, EAF = 0.30, N = 50000L
    )
  )

  # 1. Non-empty trait (with chr X, so hive CHR is string) + 0-row trait opens with default open_dataset()
  root_x <- withr::local_tempdir()
  lake_x <- file.path(withr::local_tempdir(), "lake_x")
  res_x <- tidyGWAS(syn_with_x, dbsnp_path = syn_dbsnp, output_dir = file.path(root_x, "trait_ok"))
  res_0 <- tidyGWAS(dplyr::mutate(syn_with_x, SE = -1), dbsnp_path = syn_dbsnp, output_dir = file.path(root_x, "trait_empty"))
  expect_identical(nrow(res_0), 0L)

  create_lake(root_x, lake_x)
  ds_x <- arrow::open_dataset(lake_x)
  expect_identical(nrow(dplyr::collect(ds_x)), nrow(res_x))
  expect_setequal(dplyr::collect(ds_x)$RSID, res_x$RSID)

  # 2. Autosomal-only non-empty trait + 0-row trait with explicit utf8 CHR hive partition + meta_analyse()
  root_auto <- withr::local_tempdir()
  lake_auto <- file.path(withr::local_tempdir(), "lake_auto")
  res_a1 <- tidyGWAS(syn, dbsnp_path = syn_dbsnp, output_dir = file.path(root_auto, "trait_a1"))
  res_a2 <- tidyGWAS(syn, dbsnp_path = syn_dbsnp, output_dir = file.path(root_auto, "trait_a2"))
  res_a0 <- tidyGWAS(dplyr::mutate(syn, SE = -1), dbsnp_path = syn_dbsnp, output_dir = file.path(root_auto, "trait_empty"))
  expect_identical(nrow(res_a0), 0L)

  create_lake(root_auto, lake_auto)
  ds_auto <- arrow::open_dataset(
    lake_auto,
    partitioning = arrow::hive_partition(dataset_name = arrow::utf8(), CHR = arrow::utf8())
  )
  ma <- meta_analyse(ds_auto)
  expect_identical(nrow(ma), nrow(res_a1))
  expect_setequal(ma$RSID, res_a1$RSID)
})
