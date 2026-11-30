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
    `#CHROM` = character(), ID = character(), A1 = character(),
    REF = character(), A1_FREQ = numeric(), `LOG(OR)_SE` = numeric(),
    Z_STAT = numeric(), OBS_CT = integer()
  )
  expect_named(
    guess_names(plink_glm_df),
    c("CHR", "RSID", "EffectAllele", "OtherAllele", "EAF", "SE", "Z", "N")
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
