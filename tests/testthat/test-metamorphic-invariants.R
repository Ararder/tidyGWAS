# Metamorphic and property-based invariant tests for the tidyGWAS core pipeline

normalize_for_compare <- function(df, drop_cols = "rowid") {
  df |>
    dplyr::select(-dplyr::any_of(drop_cols)) |>
    dplyr::arrange(CHR, POS_38, POS_37, RSID, EffectAllele, OtherAllele)
}

test_that("metamorphic invariant: allele-swap symmetry (A1 <-> A2 => B -> -B, Z -> -Z, EAF -> 1 - EAF)", {
  syn_dbsnp <- make_synthetic_dbsnp()
  base <- make_synthetic_sumstat("37")
  swapped <- base |>
    dplyr::mutate(
      tmp = EffectAllele,
      EffectAllele = OtherAllele,
      OtherAllele = tmp,
      B = -B,
      EAF = 1 - EAF
    ) |>
    dplyr::select(-tmp)

  res_base <- tidyGWAS(
    base,
    dbsnp_path = syn_dbsnp,
    flag_discrep_freq = "EUR",
    min_EAF = 0.10,
    output_dir = file.path(withr::local_tempdir(), "base")
  )
  res_swap <- tidyGWAS(
    swapped,
    dbsnp_path = syn_dbsnp,
    flag_discrep_freq = "EUR",
    min_EAF = 0.10,
    output_dir = file.path(withr::local_tempdir(), "swap")
  )

  ord_base <- dplyr::arrange(res_base, RSID)
  ord_swap <- dplyr::arrange(res_swap, RSID)

  expect_identical(ord_swap$RSID, ord_base$RSID)
  expect_identical(ord_swap$CHR, ord_base$CHR)
  expect_identical(ord_swap$POS_37, ord_base$POS_37)
  expect_identical(ord_swap$POS_38, ord_base$POS_38)
  expect_identical(ord_swap$REF_37, ord_base$REF_37)
  expect_identical(ord_swap$REF_38, ord_base$REF_38)
  expect_identical(ord_swap$EffectAllele, ord_base$OtherAllele)
  expect_identical(ord_swap$OtherAllele, ord_base$EffectAllele)
  expect_equal(ord_swap$B, -ord_base$B)
  expect_equal(ord_swap$Z, -ord_base$Z)
  expect_equal(ord_swap$SE, ord_base$SE)
  expect_equal(ord_swap$P, ord_base$P)
  expect_equal(ord_swap$EAF, 1 - ord_base$EAF)
  expect_identical(ord_swap$N, ord_base$N)
  expect_identical(ord_swap$discrep_freq, ord_base$discrep_freq)

  # Same symmetry under 1000G EAF imputation and custom freq file imputation
  res_imp_base <- tidyGWAS(
    dplyr::select(base, -EAF),
    dbsnp_path = syn_dbsnp,
    impute_freq = "EUR",
    output_dir = file.path(withr::local_tempdir(), "imp_base")
  ) |> dplyr::arrange(RSID)
  res_imp_swap <- tidyGWAS(
    dplyr::select(swapped, -EAF),
    dbsnp_path = syn_dbsnp,
    impute_freq = "EUR",
    output_dir = file.path(withr::local_tempdir(), "imp_swap")
  ) |> dplyr::arrange(RSID)
  expect_equal(res_imp_swap$EAF, 1 - res_imp_base$EAF)

  freq_file <- make_synthetic_freq_file()
  res_ff_base <- tidyGWAS(
    dplyr::select(base, -EAF),
    dbsnp_path = syn_dbsnp,
    impute_freq_file = freq_file,
    output_dir = file.path(withr::local_tempdir(), "ff_base")
  ) |> dplyr::arrange(RSID)
  res_ff_swap <- tidyGWAS(
    dplyr::select(swapped, -EAF),
    dbsnp_path = syn_dbsnp,
    impute_freq_file = freq_file,
    output_dir = file.path(withr::local_tempdir(), "ff_swap")
  ) |> dplyr::arrange(RSID)
  expect_equal(res_ff_swap$EAF, 1 - res_ff_base$EAF)
})

test_that("metamorphic invariant: row-order permutation invariance across SNPs, indels, duplicates, and keep_columns", {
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
  # Include a duplicate with strictly worse P so winner must be invariant to row order
  dup_worse <- dplyr::slice(make_synthetic_sumstat("37"), 1L) |>
    dplyr::mutate(P = 0.85, B = 0.001)

  df <- dplyr::bind_rows(make_synthetic_sumstat("37"), indels, dup_worse) |>
    dplyr::mutate(extra_tag = paste0("tag_", seq_len(dplyr::n())))

  withr::local_seed(20261202L)
  perm <- sample.int(nrow(df))
  df_perm <- df[perm, ]

  for (strat in c("keep", "qc", "remove")) {
    out1 <- file.path(withr::local_tempdir(), paste0("orig_", strat))
    out2 <- file.path(withr::local_tempdir(), paste0("perm_", strat))
    r1 <- tidyGWAS(df, dbsnp_path = syn_dbsnp, indel_strategy = strat, keep_columns = TRUE, output_dir = out1)
    r2 <- tidyGWAS(df_perm, dbsnp_path = syn_dbsnp, indel_strategy = strat, keep_columns = TRUE, output_dir = out2)

    expect_valid_tidygwas_output(r1, out_dir = out1, input_nrow = nrow(df))
    expect_valid_tidygwas_output(r2, out_dir = out2, input_nrow = nrow(df_perm))
    expect_equal(normalize_for_compare(r1), normalize_for_compare(r2))
  }
})

test_that("metamorphic invariant: column-alias, column-order, and OR/B representation invariance", {
  syn_dbsnp <- make_synthetic_dbsnp()
  base <- make_synthetic_sumstat("37")

  res_canon <- tidyGWAS(
    base,
    dbsnp_path = syn_dbsnp,
    output_dir = file.path(withr::local_tempdir(), "canon")
  ) |> normalize_for_compare()

  # SSF alias with reversed column order
  ssf <- base |>
    dplyr::rename(
      chromosome = CHR,
      base_pair_location = POS,
      rsid = RSID,
      effect_allele = EffectAllele,
      other_allele = OtherAllele,
      beta = B,
      standard_error = SE,
      p_value = P,
      effect_allele_frequency = EAF,
      n = N
    ) |>
    dplyr::select(rev(dplyr::everything()))
  res_ssf <- tidyGWAS(
    ssf,
    dbsnp_path = syn_dbsnp,
    output_dir = file.path(withr::local_tempdir(), "ssf")
  ) |> normalize_for_compare()
  expect_identical(res_ssf, res_canon)

  # REGENIE alias (with P added)
  regenie <- base |>
    dplyr::rename(
      CHROM = CHR,
      GENPOS = POS,
      ID = RSID,
      ALLELE1 = EffectAllele,
      ALLELE0 = OtherAllele,
      BETA = B,
      SE = SE,
      P = P,
      A1FREQ = EAF,
      N = N
    )
  res_reg <- tidyGWAS(
    regenie,
    dbsnp_path = syn_dbsnp,
    output_dir = file.path(withr::local_tempdir(), "regenie")
  ) |> normalize_for_compare()
  expect_identical(res_reg, res_canon)

  # OR representation (OR = exp(B), no B column) matches B representation
  or_df <- base |>
    dplyr::mutate(OR = exp(B)) |>
    dplyr::select(-B)
  res_or <- tidyGWAS(
    or_df,
    dbsnp_path = syn_dbsnp,
    output_dir = file.path(withr::local_tempdir(), "or")
  ) |> normalize_for_compare()
  expect_equal(res_or, res_canon, tolerance = 1e-12)
})

test_that("metamorphic invariant: GRCh37, GRCh38, CHR+POS-only, and RSID-only agree on canonical variants", {
  syn_dbsnp <- make_synthetic_dbsnp()
  b37 <- make_synthetic_sumstat("37")
  b38 <- make_synthetic_sumstat("38")

  res_37 <- tidyGWAS(b37, dbsnp_path = syn_dbsnp, output_dir = file.path(withr::local_tempdir(), "b37")) |>
    normalize_for_compare()
  res_38 <- tidyGWAS(b38, dbsnp_path = syn_dbsnp, output_dir = file.path(withr::local_tempdir(), "b38")) |>
    normalize_for_compare()
  res_chrpos <- tidyGWAS(dplyr::select(b37, -RSID), dbsnp_path = syn_dbsnp, output_dir = file.path(withr::local_tempdir(), "cp")) |>
    normalize_for_compare()
  res_rsid <- tidyGWAS(dplyr::select(b37, -CHR, -POS), dbsnp_path = syn_dbsnp, output_dir = file.path(withr::local_tempdir(), "rs")) |>
    normalize_for_compare()

  expect_identical(res_38, res_37)
  expect_identical(res_chrpos, res_37)
  expect_identical(res_rsid, res_37)
})

test_that("metamorphic invariant: strand-complement invariance for non-palindromic SNPs", {
  syn_dbsnp <- make_synthetic_dbsnp()
  # All 5 SNPs in make_synthetic_sumstat("37") are non-palindromic (A/G, C/T, G/A, C/A, G/C? Wait: rs2100001 is G/C!)
  # Exclude palindromic rs2100001 (G/C) when testing reverse-strand complement invariance
  non_pal <- make_synthetic_sumstat("37") |>
    dplyr::filter(RSID != "rs2100001")
  comp <- c(A = "T", T = "A", G = "C", C = "G")
  rev_strand <- non_pal |>
    dplyr::mutate(
      EffectAllele = unname(comp[EffectAllele]),
      OtherAllele = unname(comp[OtherAllele])
    )

  res_fwd <- tidyGWAS(
    dplyr::select(non_pal, -EAF),
    dbsnp_path = syn_dbsnp,
    impute_freq = "EUR",
    output_dir = file.path(withr::local_tempdir(), "fwd")
  ) |> normalize_for_compare()
  res_rev <- tidyGWAS(
    dplyr::select(rev_strand, -EAF),
    dbsnp_path = syn_dbsnp,
    impute_freq = "EUR",
    output_dir = file.path(withr::local_tempdir(), "rev")
  ) |> normalize_for_compare()

  expect_identical(res_rev, res_fwd)
})

test_that("metamorphic invariant: idempotency on GRCh37 and GRCh38 round-trips", {
  syn_dbsnp <- make_synthetic_dbsnp()
  base <- make_synthetic_sumstat("37")

  r1 <- tidyGWAS(base, dbsnp_path = syn_dbsnp, output_dir = file.path(withr::local_tempdir(), "r1"))

  # Feed GRCh37 coordinates back into tidyGWAS
  rt37_in <- r1 |>
    dplyr::select(CHR, POS = POS_37, RSID, EffectAllele, OtherAllele, B, SE, P, EAF, N, Z)
  r2_37 <- tidyGWAS(rt37_in, dbsnp_path = syn_dbsnp, output_dir = file.path(withr::local_tempdir(), "r2_37"))
  expect_identical(normalize_for_compare(r2_37), normalize_for_compare(r1))

  # Feed GRCh38 coordinates back into tidyGWAS
  rt38_in <- r1 |>
    dplyr::select(CHR, POS = POS_38, RSID, EffectAllele, OtherAllele, B, SE, P, EAF, N, Z)
  r2_38 <- tidyGWAS(rt38_in, dbsnp_path = syn_dbsnp, output_dir = file.path(withr::local_tempdir(), "r2_38"))
  expect_identical(normalize_for_compare(r2_38), normalize_for_compare(r1))
})

test_that("metamorphic invariant: strict row conservation and disjoint accounting across all filter stages", {
  syn_dbsnp <- make_synthetic_dbsnp()
  base <- make_synthetic_sumstat("37")

  messy <- dplyr::bind_rows(
    base,
    # 6: filtered by min_EAF
    dplyr::slice(base, 1L) |> dplyr::mutate(POS = 400000L, RSID = "rs1000004", EAF = 0.01),
    # 7: missing critical column (NA POS)
    dplyr::slice(base, 1L) |> dplyr::mutate(POS = NA_integer_),
    # 8: duplicate of row 1 with worse P
    dplyr::slice(base, 1L) |> dplyr::mutate(P = 0.9),
    # 9: post-normalization duplicate of row 2
    dplyr::slice(base, 2L) |> dplyr::mutate(CHR = "chr1", EffectAllele = " c ", OtherAllele = " t ", P = 0.9),
    # 10: invalid SE
    dplyr::slice(base, 3L) |> dplyr::mutate(POS = 600000L, EffectAllele = "T", OtherAllele = "C", SE = -0.01),
    # 11: unmatched dbSNP position
    dplyr::slice(base, 1L) |> dplyr::mutate(POS = 987654L),
    # 12: incompatible alleles at valid dbSNP position (rs1000001 is A/G)
    dplyr::slice(base, 1L) |> dplyr::mutate(EffectAllele = "A", OtherAllele = "C"),
    # 13: valid indel
    dplyr::tibble(
      CHR = "1", POS = 700000L, RSID = "rs3000001", EffectAllele = "AT", OtherAllele = "A",
      B = 0.03, SE = 0.01, P = 0.01, EAF = 0.25, N = 50000L
    ),
    # 14: unmatched indel
    dplyr::tibble(
      CHR = "1", POS = 999999L, RSID = "rs_bad_indel", EffectAllele = "GG", OtherAllele = "G",
      B = 0.03, SE = 0.01, P = 0.01, EAF = 0.25, N = 50000L
    )
  )

  for (save_raw_val in c(TRUE, FALSE)) {
    out_dir <- file.path(withr::local_tempdir(), paste0("cons_", save_raw_val))
    msgs <- character()
    res <- withCallingHandlers(
      tidyGWAS(
        messy,
        dbsnp_path = syn_dbsnp,
        min_EAF = 0.05,
        indel_strategy = "qc",
        save_raw = save_raw_val,
        output_dir = out_dir
      ),
      message = \(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )

    expect_false(any(grepl("Could not track why some rows were removed", msgs, fixed = TRUE)))
    expect_valid_tidygwas_output(res, out_dir = out_dir, input_nrow = nrow(messy))

    rem_files <- list.files(file.path(out_dir, "pipeline_info"), pattern = "^removed_.*\\.parquet$", full.names = TRUE)
    rem_ids <- unlist(lapply(rem_files, \(f) arrow::read_parquet(f, col_select = "rowid")$rowid))
    expect_identical(intersect(res$rowid, rem_ids), integer())
    expect_identical(sort(c(res$rowid, rem_ids)), seq_len(nrow(messy)))
    expect_identical(nrow(res), 6L)
  }
})

test_that("metamorphic invariant: output_format consistency (hivestyle vs parquet vs csv)", {
  syn_dbsnp <- make_synthetic_dbsnp()
  base <- make_synthetic_sumstat("37")

  out_hive <- file.path(withr::local_tempdir(), "hive")
  out_pq <- file.path(withr::local_tempdir(), "pq")
  out_csv <- file.path(withr::local_tempdir(), "csv")

  r_hive <- tidyGWAS(base, dbsnp_path = syn_dbsnp, output_format = "hivestyle", output_dir = out_hive)
  r_pq <- tidyGWAS(base, dbsnp_path = syn_dbsnp, output_format = "parquet", output_dir = out_pq)
  r_csv <- tidyGWAS(base, dbsnp_path = syn_dbsnp, output_format = "csv", output_dir = out_csv)

  expect_identical(r_pq, r_hive)
  expect_identical(r_csv, r_hive)

  d_hive <- arrow::open_dataset(
    file.path(out_hive, "tidyGWAS_hivestyle"),
    partitioning = arrow::hive_partition(CHR = arrow::utf8())
  ) |>
    dplyr::collect() |>
    dplyr::select(dplyr::all_of(colnames(r_hive)))
  d_pq <- arrow::read_parquet(file.path(out_pq, "tidyGWAS_cleaned.parquet"))
  d_csv <- arrow::read_csv_arrow(file.path(out_csv, "tidyGWAS_cleaned.csv")) |>
    dplyr::mutate(CHR = as.character(CHR))

  expect_equal(normalize_for_compare(d_hive), normalize_for_compare(r_hive))
  expect_equal(normalize_for_compare(d_pq), normalize_for_compare(r_pq))
  expect_equal(normalize_for_compare(d_csv), normalize_for_compare(r_csv), tolerance = 1e-12)
})

test_that("metamorphic invariant: statistical identities hold across repair_stats imputation paths", {
  base <- make_synthetic_sumstat("37") |>
    dplyr::mutate(
      Z = B / SE,
      P = stats::pnorm(-abs(Z)) * 2
    )

  # Path 1: B + SE -> Z, P
  r_bs <- repair_stats(dplyr::select(base, -Z, -P))
  expect_equal(r_bs$Z, r_bs$B / r_bs$SE)
  expect_equal(r_bs$P, stats::pnorm(-abs(r_bs$Z)) * 2)

  # Path 2: B + P -> Z, SE
  r_bp <- repair_stats(dplyr::select(base, -Z, -SE))
  expect_equal(r_bp$Z, base$Z, tolerance = 1e-6)
  expect_equal(r_bp$SE, base$SE, tolerance = 1e-6)
  expect_equal(r_bp$B / r_bp$SE, r_bp$Z, tolerance = 1e-12)

  # Path 3: Z + EAF + N -> B, SE, P (exact ratio B/SE == Z)
  r_zen <- repair_stats(dplyr::select(base, -B, -SE, -P))
  expect_equal(r_zen$B / r_zen$SE, r_zen$Z, tolerance = 1e-12)
  expect_equal(r_zen$P, base$P, tolerance = 1e-12)
  expect_true(all(r_zen$SE > 0))
})
