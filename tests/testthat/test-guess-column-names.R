test_that("guess_names() detects and renames all standard GWAS format templates", {
  metal_df <- dplyr::tibble(
    MarkerName = character(), Allele1 = character(), Allele2 = character(),
    Effect = numeric(), StdErr = numeric(), Freq1 = numeric(),
    Weight = numeric(), Zscore = numeric(), `P-value` = numeric()
  )
  expect_named(
    guess_names(metal_df),
    c("RSID", "EffectAllele", "OtherAllele", "B", "SE", "EAF", "N", "Z", "P")
  )

  ssf_df <- dplyr::tibble(
    chromosome = character(), base_pair_location = integer(), rsid = character(),
    effect_allele = character(), other_allele = character(),
    beta = numeric(), standard_error = numeric(),
    effect_allele_frequency = numeric(), p_value = numeric(), n = integer()
  )
  expect_named(
    guess_names(ssf_df),
    c("CHR", "POS", "RSID", "EffectAllele", "OtherAllele", "B", "SE", "EAF", "P", "N")
  )

  fastgwa_df <- dplyr::tibble(
    CHR = character(), POS = integer(), SNP = character(),
    A1 = character(), A2 = character(), AF1 = numeric(),
    BETA = numeric(), N = integer(), P = numeric(), SE = numeric()
  )
  expect_named(
    guess_names(fastgwa_df),
    c("CHR", "POS", "RSID", "EffectAllele", "OtherAllele", "EAF", "B", "N", "P", "SE")
  )

  finngen_df <- dplyr::tibble(
    `#chrom` = character(), pos = integer(), rsids = character(),
    alt = character(), ref = character(), af_alt = numeric(),
    pval = numeric(), beta = numeric(), sebeta = numeric()
  )
  expect_named(
    guess_names(finngen_df),
    c("CHR", "POS", "RSID", "EffectAllele", "OtherAllele", "EAF", "P", "B", "SE")
  )

  plink_glm_df <- dplyr::tibble(
    `#CHROM` = character(), POS = integer(), ID = character(), A1 = character(),
    OMITTED = character(), A1_FREQ = numeric(), `LOG(OR)_SE` = numeric(),
    Z_STAT = numeric(), OBS_CT = integer()
  )
  expect_named(
    guess_names(plink_glm_df),
    c("CHR", "POS", "RSID", "EffectAllele", "OtherAllele", "EAF", "SE", "Z", "N")
  )
})

test_that("guess_names() handles REGENIE + extra GWAS catalog columns", {
  tbl <- dplyr::tibble(
    CHROM       = character(),
    GENPOS      = integer(),
    ID          = character(),
    ALLELE1     = character(),
    ALLELE0     = character(),
    A1FREQ      = numeric(),
    BETA        = numeric(),
    N_CASES     = integer(),
    N_CONTROLS  = integer(),
    SE          = numeric(),
    N           = integer(),
    INFO        = numeric(),
    GC_ZSCORE   = numeric(),
    NO_MATCH    = numeric()
  )

  out <- guess_names(tbl)
  expect_named(
    out,
    c(
      "CHR", "POS", "RSID", "EffectAllele", "OtherAllele",
      "EAF", "B", "CaseN", "ControlN", "SE", "N", "INFO", "Z", "NO_MATCH"
    )
  )
})

test_that("REGENIE format is detected and renamed correctly", {
  re_df <- dplyr::tibble(
    CHROM       = character(),
    GENPOS      = integer(),
    ID          = character(),
    ALLELE1     = character(),
    ALLELE0     = character(),
    A1FREQ      = numeric(),
    BETA        = numeric(),
    N_CASES     = integer(),
    N_CONTROLS  = integer(),
    INFO        = numeric(),
    SE          = numeric(),
    N           = integer()
  )

  out <- guess_names(re_df)

  expect_named(
    out,
    c(
      "CHR", "POS", "RSID", "EffectAllele", "OtherAllele",
      "EAF", "B", "CaseN", "ControlN", "INFO", "SE", "N"
    ),
    ignore.order = FALSE
  )
})

test_that("dictionary rescues unmapped but critical columns", {
  dict_df <- dplyr::tibble(
    SCAFFOLD  = character(),
    POSITION  = integer(),
    SNP       = character(),
    A1        = character(),
    A2        = character(),
    BETA      = numeric(),
    STDERR    = numeric(),
    PVAL      = numeric()
  )

  out <- guess_names(dict_df)

  expect_true(all(
    c("CHR", "POS", "RSID", "EffectAllele", "OtherAllele", "B", "SE", "P") %in%
      names(out)
  ))
})

test_that("template plus dictionary yields complete set", {
  mixed_df <- dplyr::tibble(
    CHROM       = character(),
    GENPOS      = integer(),
    ID          = character(),
    ALLELE1     = character(),
    ALLELE0     = character(),
    EFFECT_BETA = numeric(),
    STDERR      = numeric(),
    P_VALUE     = numeric(),
    rowid       = integer()
  )

  out <- guess_names(mixed_df)

  expected <- c("CHR", "POS", "RSID", "EffectAllele", "OtherAllele", "B", "SE", "P", "rowid")
  expect_named(out, expected)
})

test_that("unmapped columns persist with original names", {
  extra_df <- dplyr::tibble(
    CHROM   = character(),
    GENPOS  = integer(),
    ID      = character(),
    ALLELE1 = character(),
    ALLELE0 = character(),
    BETA    = numeric(),
    SE      = numeric(),
    QCFLAG  = logical(),
    rowid   = integer()
  )

  out <- guess_names(extra_df)

  expect_true(all(c("QCFLAG", "rowid") %in% names(out)))
  expect_identical(out$QCFLAG, logical())
  expect_identical(out$rowid, integer())
})

test_that("guess_names() does not map MAF to EAF in PLINK-formatted sumstats", {
  syn_dbsnp <- make_synthetic_dbsnp()
  plink_tbl <- dplyr::tibble(
    SNP = c("rs1000001", "rs1000002", "rs1000003", "rs1000005", "rs2100001"),
    BP = c(100000L, 200000L, 300000L, 500000L, 15000000L),
    A1 = c("A", "C", "G", "C", "G"),
    A2 = c("G", "T", "A", "A", "C"),
    MAF = c(0.25, 0.30, 0.15, 0.40, 0.35),
    NMISS = rep(50000L, 5L),
    OR = c(1.05, 0.96, 1.02, 0.99, 1.03),
    P = c(5.7e-7, 0.0455, 0.0455, 0.3173, 0.0455)
  )

  guessed <- guess_names(plink_tbl)
  expect_false("EAF" %in% colnames(guessed))

  out_dir <- file.path(withr::local_tempdir(), "run")
  res <- tidyGWAS(
    tbl = plink_tbl,
    dbsnp_path = syn_dbsnp,
    impute_freq = "EUR",
    output_dir = out_dir
  )
  res_ord <- res[match(plink_tbl$SNP, res$RSID), ]
  expect_equal(res_ord$EAF, c(0.75, 0.70, 0.85, 0.60, 0.65))
})

test_that("guess_names() handles sumstats containing both A1/A2 and REF/ALT columns and EffectiveN", {
  tbl_both <- dplyr::tibble(
    CHR = "1",
    POS = 100000L,
    SNP = "rs1000001",
    A1 = "G",
    A2 = "A",
    REF = "A",
    ALT = "G",
    BETA = 0.05,
    SE = 0.01,
    P = 5.7e-7
  )

  guessed <- guess_names(tbl_both)
  expect_true(all(c("CHR", "POS", "RSID", "EffectAllele", "OtherAllele", "B", "SE", "P") %in% colnames(guessed)))
  expect_identical(guessed$EffectAllele, "G")
  expect_identical(guessed$OtherAllele, "A")

  # tidyGWAS template recognizes EffectiveN without leading space
  tdg_tbl <- dplyr::tibble(
    CHR = "1", POS = 100000L, RSID = "rs1000001",
    EffectAllele = "G", OtherAllele = "A", EffectiveN = 20000L
  )
  expect_named(
    guess_names(tdg_tbl),
    c("CHR", "POS", "RSID", "EffectAllele", "OtherAllele", "EffectiveN")
  )
})

test_that("check_columns() aborts with informative message when column_names maps missing columns", {
  tmp <- dplyr::rename(test_sumstat, CHROM = CHR, A1 = EffectAllele, A2 = OtherAllele)
  names <- list(
    CHR = "CHROM",
    EffectAllele = "A1",
    OtherAllele = "A2",
    INFO = "pop",
    CaseN = "cCAse"
  )

  expect_error(
    tidyGWAS(tmp, dbsnp_path, column_names = names, output_dir = file.path(withr::local_tempdir(), "run")),
    "pop"
  )
})

test_that("guess_names() matches lowercase dictionary column names case-insensitively", {
  syn <- make_synthetic_sumstat("37") |>
    dplyr::rename(
      chr = CHR, bp = POS, snp = RSID, a1 = EffectAllele, a2 = OtherAllele,
      beta = B, se = SE, pval = P, af = EAF, n = N
    )
  out <- guess_names(syn)
  expect_named(
    out,
    c("CHR", "POS", "RSID", "EffectAllele", "OtherAllele", "B", "SE", "P", "EAF", "N")
  )
})

test_that("PLINK2 glm with OMITTED, AX, and linear headers maps OtherAllele correctly instead of ALT", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn <- make_synthetic_sumstat("37")

  # 1. Standard PLINK2 glm with OMITTED
  plink2_omitted <- dplyr::tibble(
    `#CHROM` = syn$CHR,
    POS = syn$POS,
    ID = syn$RSID,
    REF = c("A", "C", "G", "C", "G"),
    ALT = c("G", "T", "A", "A", "C"),
    A1 = syn$EffectAllele,
    OMITTED = syn$OtherAllele,
    A1_FREQ = syn$EAF,
    OR = exp(syn$B),
    `LOG(OR)_SE` = syn$SE,
    Z_STAT = syn$B / syn$SE,
    OBS_CT = syn$N,
    P = syn$P
  )
  out_o <- file.path(withr::local_tempdir(), "p2_omitted")
  res_o <- tidyGWAS(plink2_omitted, dbsnp_path = syn_dbsnp, output_dir = out_o)
  expect_valid_tidygwas_output(res_o, out_dir = out_o, input_nrow = 5L)
  expect_identical(nrow(res_o), 5L)
  expect_setequal(res_o$RSID, syn$RSID)

  # 2. Legacy PLINK2 glm with AX (REF and ALT appear before AX)
  plink2_ax <- dplyr::rename(plink2_omitted, AX = OMITTED)
  out_ax <- file.path(withr::local_tempdir(), "p2_ax")
  res_ax <- tidyGWAS(plink2_ax, dbsnp_path = syn_dbsnp, output_dir = out_ax)
  expect_valid_tidygwas_output(res_ax, out_dir = out_ax, input_nrow = 5L)
  expect_identical(nrow(res_ax), 5L)
  expect_setequal(res_ax$RSID, syn$RSID)

  # 3. PLINK2 linear without #CHROM/A1_FREQ/OBS_CT (fastGWA template wins; dictionary must prefer OMITTED/AX over ALT)
  plink2_lin <- dplyr::tibble(
    CHR = syn$CHR,
    POS = syn$POS,
    ID = syn$RSID,
    REF = c("A", "C", "G", "C", "G"),
    ALT = c("G", "T", "A", "A", "C"),
    A1 = syn$EffectAllele,
    OMITTED = syn$OtherAllele,
    BETA = syn$B,
    SE = syn$SE,
    P = syn$P
  )
  g_lin <- guess_names(plink2_lin)
  expect_identical(g_lin$EffectAllele, syn$EffectAllele)
  expect_identical(g_lin$OtherAllele, syn$OtherAllele)

  g_lin_ax <- guess_names(dplyr::rename(plink2_lin, AX = OMITTED))
  expect_identical(g_lin_ax$EffectAllele, syn$EffectAllele)
  expect_identical(g_lin_ax$OtherAllele, syn$OtherAllele)

  # 4. Shuffled order with REF/ALT preceding explicit EFFECT_ALLELE/OTHER_ALLELE
  shuffled <- dplyr::tibble(
    CHR = syn$CHR, POS = syn$POS, REF = c("A", "C", "G", "C", "G"),
    ALT = c("G", "T", "A", "A", "C"),
    OTHER_ALLELE = syn$OtherAllele, EFFECT_ALLELE = syn$EffectAllele,
    BETA = syn$B, SE = syn$SE, P = syn$P
  )
  g_shuf <- guess_names(shuffled)
  expect_identical(g_shuf$EffectAllele, syn$EffectAllele)
  expect_identical(g_shuf$OtherAllele, syn$OtherAllele)
})
