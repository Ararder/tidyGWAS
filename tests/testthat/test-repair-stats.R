test_that("repair_stats() imputes Z from B and SE accurately", {
  syn <- make_synthetic_sumstat("37")
  res <- repair_stats(syn)

  expect_true("Z" %in% colnames(res))
  expect_equal(res$Z, syn$B / syn$SE)
})

test_that("repair_stats() imputes Z from B and P and derives SE from B and Z", {
  syn <- make_synthetic_sumstat("37") |>
    dplyr::mutate(P = stats::pnorm(-abs(B / SE)) * 2) |>
    dplyr::select(-SE)

  res <- repair_stats(syn)
  expect_true(all(c("Z", "SE") %in% colnames(res)))
  expect_equal(res$Z, make_synthetic_sumstat("37")$B / make_synthetic_sumstat("37")$SE, tolerance = 1e-5)
  expect_equal(res$SE, make_synthetic_sumstat("37")$SE, tolerance = 1e-5)
})

test_that("select_correct_columns() converts OR to log(OR) when B is absent, and drops OR when B exists", {
  tmp1 <- dplyr::mutate(pval_as_char_df, OR = exp(B)) |>
    dplyr::select(-B)
  repaired <- select_correct_columns(tmp1)
  expect_equal(repaired$B, pval_as_char_df$B)
  expect_false("OR" %in% colnames(repaired))

  tmp2 <- dplyr::mutate(pval_as_char_df, OR = exp(B))
  repaired2 <- select_correct_columns(tmp2)
  expect_false("OR" %in% colnames(repaired2))
  expect_equal(repaired2$B, pval_as_char_df$B)
})

test_that("repair_stats() repairs B and SE from Z, EAF, and N", {
  tmp <- dplyr::mutate(test_sumstat, N = CaseN + ControlN, Z = B / SE) |>
    dplyr::select(-B, -SE)
  after_repair <- repair_stats(tmp)

  expect_true(cor(after_repair$B, test_sumstat$B) > 0.99)
  expect_true(cor(after_repair$SE, test_sumstat$SE) > 0.98)
  expect_true(cor(after_repair$Z, test_sumstat$B / test_sumstat$SE) > 0.99)
})

test_that("repair_stats() alerts user when study-wide constant N is used to impute B and SE", {
  z_only <- dplyr::mutate(test_sumstat, Z = B / SE) |>
    dplyr::select(-B, -SE)
  msg <- "However, N does not not vary across SNPs, indicating it's the study-wide N"
  expect_message(repair_stats(dplyr::mutate(z_only, N = 33433)), regexp = msg)
})

test_that("repair_stats() imputes P from Z accurately", {
  syn <- make_synthetic_sumstat("37") |>
    dplyr::mutate(Z = B / SE) |>
    dplyr::select(-P)
  res <- repair_stats(syn)

  expect_equal(res$P, stats::pnorm(-abs(syn$Z)) * 2)

  # Fixture check
  no_indels <- flag_indels(pval_as_char_df) |> dplyr::filter(!indel)
  without_p <- dplyr::select(no_indels, -P)
  ll <- repair_stats(without_p)
  expect_equal(ll$P, as.double(no_indels$P), tolerance = 0.01)
})

test_that("repair_stats() imputes oriented EAF from 1000G EUR and AFR reference panels", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn <- make_synthetic_sumstat("38") |>
    dplyr::rename(POS_38 = POS) |>
    dplyr::select(-EAF)

  res_eur <- repair_stats(syn, dbsnp_path = syn_dbsnp, impute_freq = "EUR")
  expect_identical(nrow(res_eur), nrow(syn))
  # EffectAllele is ALT for rows 1,3,4 and REF for rows 2,5 -> 1 - ref_EAF on rows 2,5
  expect_equal(res_eur$EAF, c(0.25, 0.70, 0.15, 0.40, 0.65))

  res_afr <- repair_stats(syn, dbsnp_path = syn_dbsnp, impute_freq = "AFR")
  expect_identical(nrow(res_afr), nrow(syn))
  # AFR ref EAFs are c(0.45, 0.10, 0.50, 0.20, 0.60); rows 2 and 5 are REF-effect -> 1 - ref
  expect_equal(res_afr$EAF, c(0.45, 0.90, 0.50, 0.20, 0.40))
})

test_that("repair_stats() imputes N with exact GenomicSEM formula and does not overwrite existing N", {
  syn <- make_synthetic_sumstat("37") |>
    dplyr::select(-N)
  res_imp <- repair_stats(syn, impute_n = TRUE)

  maf <- ifelse(syn$EAF > 0.5, 1 - syn$EAF, syn$EAF)
  expected_n <- as.integer(4 / ((2 * maf * (1 - maf)) * syn$SE^2))
  expect_identical(res_imp$N, expected_n)

  # Existing N must not be overwritten
  with_n <- make_synthetic_sumstat("37")
  res_keep <- repair_stats(with_n, impute_n = TRUE)
  expect_identical(res_keep$N, with_n$N)

  # Existing fixture regression
  res_fix <- repair_stats(dplyr::mutate(tbl, N = CaseN + ControlN), impute_n = TRUE)
  expect_equal(mean(res_fix$N), 128002.1, tolerance = 0.1)
})

test_that("impute_freq_file works with documented (RSID, EffectAllele, OtherAllele, EAF) parquet", {
  syn_dbsnp <- make_synthetic_dbsnp()
  freq_file <- make_synthetic_freq_file()
  syn_tbl <- make_synthetic_sumstat(build = "37") |>
    dplyr::select(-EAF)
  out_dir <- file.path(withr::local_tempdir(), "run")

  res <- tidyGWAS(
    tbl = syn_tbl,
    dbsnp_path = syn_dbsnp,
    impute_freq_file = freq_file,
    output_dir = out_dir
  )

  expect_identical(nrow(res), nrow(syn_tbl))
  res_ord <- res[match(syn_tbl$RSID, res$RSID), ]
  # rs1000002 (C/T vs T/C in freq_file) and rs2100001 (G/C vs C/G) must flip 1 - EAF
  expect_equal(res_ord$EAF, c(0.25, 0.70, 0.15, 0.40, 0.65))
})

test_that("impute_freq does not multiply rows when allow_duplications = TRUE or reference has duplicate keys", {
  syn_dbsnp <- make_synthetic_dbsnp(include_eaf_dup = TRUE)
  base <- make_synthetic_sumstat(build = "37") |>
    dplyr::select(-EAF)
  dup_tbl <- dplyr::bind_rows(base, dplyr::slice(base, 1:2))
  out_dir <- file.path(withr::local_tempdir(), "run")

  res <- tidyGWAS(
    tbl = dup_tbl,
    dbsnp_path = syn_dbsnp,
    allow_duplications = TRUE,
    impute_freq = "EUR",
    output_dir = out_dir
  )

  expect_identical(nrow(res), nrow(dup_tbl))
  expect_identical(sort(res$rowid), seq_len(nrow(dup_tbl)))
  expect_equal(
    res$EAF[match(c(1L, 6L), res$rowid)],
    c(0.25, 0.25)
  )
})

test_that("repair_stats() warns instead of silently skipping when impute_freq is requested with existing EAF", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn <- make_synthetic_sumstat("38") |>
    dplyr::rename(POS_38 = POS)

  expect_warning(
    res <- repair_stats(syn, dbsnp_path = syn_dbsnp, impute_freq = "EUR"),
    regexp = "EAF.*already present"
  )
  expect_equal(res$EAF, syn$EAF)
})
