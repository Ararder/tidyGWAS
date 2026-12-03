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

test_that("SAIGE detection works case-insensitively and survives partial column_names overrides", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn <- make_synthetic_sumstat("37")

  # 1. All-uppercase SAIGE headers (ALLELE1, ALLELE2, AF_ALLELE2) -> Allele2 = EffectAllele (no sign flip)
  saige_upper <- dplyr::tibble(
    CHR = syn$CHR,
    POS = syn$POS,
    SNPID = syn$RSID,
    ALLELE1 = syn$OtherAllele,
    ALLELE2 = syn$EffectAllele,
    AF_ALLELE2 = syn$EAF,
    IMPUTATIONINFO = rep(0.99, 5L),
    N = syn$N,
    BETA = syn$B,
    SE = syn$SE,
    P.VALUE = syn$P
  )
  g_upper <- guess_names(saige_upper)
  expect_identical(g_upper$EffectAllele, syn$EffectAllele)
  expect_identical(g_upper$OtherAllele, syn$OtherAllele)
  expect_equal(g_upper$EAF, syn$EAF)
  expect_equal(g_upper$INFO, rep(0.99, 5L))
  expect_equal(g_upper$B, syn$B)

  # 2. All-lowercase SAIGE headers (allele1, allele2, af_allele2)
  saige_lower <- purrr::set_names(saige_upper, tolower(colnames(saige_upper)))
  g_lower <- guess_names(saige_lower)
  expect_identical(g_lower$EffectAllele, syn$EffectAllele)
  expect_identical(g_lower$OtherAllele, syn$OtherAllele)
  expect_equal(g_lower$EAF, syn$EAF)

  # 3. Partial user override removing the ONLY SAIGE signature column (column_names = list(EAF = "AF_Allele2"))
  saige_partial <- dplyr::tibble(
    CHR = syn$CHR,
    POS = syn$POS,
    SNPID = syn$RSID,
    Allele1 = syn$OtherAllele,
    Allele2 = syn$EffectAllele,
    AF_Allele2 = syn$EAF,
    N = syn$N,
    BETA = syn$B,
    SE = syn$SE,
    p.value = syn$P
  )
  prep_partial <- prepare_input_columns(
    dplyr::mutate(saige_partial, rowid = seq_len(dplyr::n())),
    column_names = list(EAF = "AF_Allele2")
  )
  expect_identical(prep_partial$tbl$EffectAllele, syn$EffectAllele)
  expect_identical(prep_partial$tbl$OtherAllele, syn$OtherAllele)
  expect_equal(prep_partial$tbl$EAF, syn$EAF)

  # End-to-end tidyGWAS() with partial override preserves Allele2 = EffectAllele & EAF alignment
  out_dir <- file.path(withr::local_tempdir(), "saige_partial")
  res_saige <- tidyGWAS(
    saige_partial,
    dbsnp_path = syn_dbsnp,
    column_names = list(EAF = "AF_Allele2"),
    output_dir = out_dir
  )
  expect_valid_tidygwas_output(res_saige, out_dir = out_dir, input_nrow = 5L)
  res_ord <- res_saige[match(syn$RSID, res_saige$RSID), ]
  expect_identical(res_ord$EffectAllele, syn$EffectAllele)
  expect_identical(res_ord$OtherAllele, syn$OtherAllele)
  expect_equal(res_ord$B, syn$B)
  expect_equal(res_ord$EAF, syn$EAF)

  # 4. Exact-case preference when both exact and different-case columns exist
  dual_case <- dplyr::tibble(
    CHR = "1", POS = 100000L, SNP = "rs1000001",
    A1 = "G", A2 = "A", beta = 999, BETA = 0.05, SE = 0.01, P = 1e-6
  )
  g_dual <- guess_names(dual_case)
  expect_equal(g_dual$B, 0.05)

  # 5. User-supplied EffectAllele is never overwritten by template match on Allele2
  saige_override_ea <- dplyr::mutate(saige_partial, rowid = seq_len(dplyr::n()), MY_EA = syn$EffectAllele)
  prep_ea <- prepare_input_columns(saige_override_ea, column_names = list(EffectAllele = "MY_EA"))
  expect_identical(prep_ea$tbl$EffectAllele, syn$EffectAllele)
  expect_identical(prep_ea$tbl$OtherAllele, syn$OtherAllele)
})

test_that("PLINK2 .glm.linear templates and missing OMITTED/AX derivation work accurately", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn <- make_synthetic_sumstat("37")

  # 1. PLINK2 .glm.linear with OMITTED beats fastGWA and maps T_STAT -> Z, OBS_CT -> N
  glm_lin_omitted <- dplyr::tibble(
    `#CHROM` = syn$CHR,
    POS = syn$POS,
    ID = syn$RSID,
    REF = c("A", "C", "G", "C", "G"),
    ALT = c("G", "T", "A", "A", "C"),
    A1 = syn$EffectAllele,
    OMITTED = syn$OtherAllele,
    A1_FREQ = syn$EAF,
    TEST = rep("ADD", 5L),
    OBS_CT = syn$N,
    BETA = syn$B,
    SE = syn$SE,
    T_STAT = syn$B / syn$SE,
    P = syn$P
  )
  expect_no_warning(g_lin_o <- guess_names(glm_lin_omitted))
  expect_identical(g_lin_o$EffectAllele, syn$EffectAllele)
  expect_identical(g_lin_o$OtherAllele, syn$OtherAllele)
  expect_equal(g_lin_o$Z, syn$B / syn$SE)
  expect_identical(g_lin_o$N, syn$N)

  # 2. PLINK2 .glm.linear with AX
  glm_lin_ax <- dplyr::rename(glm_lin_omitted, AX = OMITTED)
  expect_no_warning(g_lin_ax <- guess_names(glm_lin_ax))
  expect_identical(g_lin_ax$EffectAllele, syn$EffectAllele)
  expect_identical(g_lin_ax$OtherAllele, syn$OtherAllele)
  expect_equal(g_lin_ax$Z, syn$B / syn$SE)

  # 3. Default PLINK2 .glm.linear WITHOUT OMITTED/AX (mix of A1 == ALT, A1 == REF, and multi-allelic ALT)
  # syn has:
  #   row 1: REF=A, ALT=G, A1=G (A1 == ALT -> OtherAllele = A)
  #   row 2: REF=C, ALT=T, A1=C (A1 == REF -> OtherAllele = T)
  #   row 3: REF=G, ALT=A, A1=A (A1 == ALT -> OtherAllele = G)
  #   row 4: REF=C, ALT=A, A1=A (A1 == ALT -> OtherAllele = C)
  #   row 5: REF=G, ALT=C, A1=G (A1 == REF -> OtherAllele = C)
  # Plus two multi-allelic rows (ALT="G,T" with A1="G" and A1="A") -> both OtherAllele = NA and filtered cleanly
  glm_no_omitted <- dplyr::bind_rows(
    dplyr::select(glm_lin_omitted, -OMITTED),
    dplyr::tibble(
      `#CHROM` = c("1", "1"),
      POS = c(100000L, 100000L),
      ID = c("rs_multi_alt", "rs_multi_ref"),
      REF = c("A", "A"),
      ALT = c("G,T", "G,T"),
      A1 = c("G", "A"),
      A1_FREQ = c(0.2, 0.8),
      TEST = c("ADD", "ADD"),
      OBS_CT = c(50000L, 50000L),
      BETA = c(0.01, -0.01),
      SE = c(0.01, 0.01),
      T_STAT = c(1.0, -1.0),
      P = c(0.3173, 0.3173)
    )
  )

  # Must NOT emit ambiguous REF/ALT warning
  out_dir <- file.path(withr::local_tempdir(), "plink2_no_omitted")
  expect_no_warning(
    res_no_om <- tidyGWAS(glm_no_omitted, dbsnp_path = syn_dbsnp, output_dir = out_dir)
  )
  expect_valid_tidygwas_output(res_no_om, out_dir = out_dir, input_nrow = 7L)
  expect_identical(nrow(res_no_om), 5L)
  res_ord <- res_no_om[match(syn$RSID, res_no_om$RSID), ]
  expect_identical(res_ord$EffectAllele, syn$EffectAllele)
  expect_identical(res_ord$OtherAllele, syn$OtherAllele)
  expect_equal(res_ord$B, syn$B)
  expect_equal(res_ord$EAF, syn$EAF)

  # 4. CHROM (without #) + PLINK2 signature column (OBS_CT) without OMITTED/AX also derives OtherAllele
  glm_chrom <- dplyr::rename(dplyr::select(glm_lin_omitted, -OMITTED), CHROM = `#CHROM`) |>
    dplyr::mutate(rowid = seq_len(dplyr::n()))
  expect_no_warning(prep_chrom <- prepare_input_columns(glm_chrom))
  expect_identical(prep_chrom$tbl$EffectAllele, syn$EffectAllele)
  expect_identical(prep_chrom$tbl$OtherAllele, syn$OtherAllele)

  # 5. User explicitly mapping OtherAllele skips auto-derivation
  prep_user_oa <- prepare_input_columns(
    dplyr::mutate(dplyr::select(glm_lin_omitted, -OMITTED), rowid = seq_len(dplyr::n())),
    column_names = list(OtherAllele = "REF")
  )
  expect_identical(prep_user_oa$tbl$OtherAllele, c("A", "C", "G", "C", "G"))
})

test_that("ambig_allele_cols warning reports exact mapped pairs when only ALT or only REF maps", {
  # Only ALT maps via fallback dictionary (A1 mapped EffectAllele via template)
  only_alt <- dplyr::tibble(
    CHR = "1", POS = 100000L, A1 = "G", ALT = "A", BETA = 0.05, SE = 0.01, P = 1e-6
  )
  w_alt <- expect_warning(guess_names(only_alt), regexp = "`OtherAllele` <- `ALT`")
  expect_false(grepl("`EffectAllele` <- `REF`", conditionMessage(w_alt), fixed = TRUE))

  # Only REF maps via fallback dictionary (A2 mapped OtherAllele via template)
  only_ref <- dplyr::tibble(
    CHR = "1", POS = 100000L, REF = "G", A2 = "A", BETA = 0.05, SE = 0.01, P = 1e-6
  )
  w_ref <- expect_warning(guess_names(only_ref), regexp = "`EffectAllele` <- `REF`")
  expect_false(grepl("`OtherAllele` <- `ALT`", conditionMessage(w_ref), fixed = TRUE))
})

test_that("colname_dict maps sebeta to SE and ranks RSID above SNP when both exist", {
  # sebeta via dictionary (non-FINNGEN header so dictionary handles sebeta)
  sebeta_tbl <- dplyr::tibble(
    CHROM = "1", POSITION = 100000L, RSID = "rs1000001",
    EFFECT_ALLELE = "G", OTHER_ALLELE = "A",
    BETA = 0.05, sebeta = 0.01, PVAL = 1e-6
  )
  g_se <- guess_names(sebeta_tbl)
  expect_true("SE" %in% colnames(g_se))
  expect_equal(g_se$SE, 0.01)

  # rsid beats SNP in dictionary fallback when both exist (neither in winning REGENIE template)
  dict_rsid_snp <- dplyr::tibble(
    CHROM = "1", GENPOS = 100000L, ALLELE1 = "G", ALLELE0 = "A",
    SNP = "1:100000:A:G", rsid = "rs1000001",
    BETA = 0.05, sebeta = 0.01, PVAL = 1e-6
  )
  g_dict_rsid <- guess_names(dict_rsid_snp)
  expect_identical(g_dict_rsid$RSID, "rs1000001")
  expect_equal(g_dict_rsid$SE, 0.01)

  # COVID-19 HGI style header with both SNP and rsid
  hgi_tbl <- dplyr::tibble(
    `#CHR` = "1", POSITION = 100000L, SNP = "1:100000:A:G",
    EFFECT_ALLELE = "G", OTHER_ALLELE = "A",
    BETA = 0.05, sebeta = 0.01, PVAL = 1e-6, rsid = "rs1000001"
  )
  g_hgi <- guess_names(hgi_tbl)
  expect_identical(g_hgi$RSID, "rs1000001")
  expect_equal(g_hgi$SE, 0.01)

  # HM_RSID also beats SNP when both fall through to dictionary
  hm_tbl <- dplyr::tibble(
    CHROM = "1", POSITION = 100000L, SNP = "1:100000:A:G", HM_RSID = "rs1000001",
    EFFECT_ALLELE = "G", OTHER_ALLELE = "A",
    BETA = 0.05, SEBETA = 0.01, PVAL = 1e-6
  )
  g_hm <- guess_names(hm_tbl)
  expect_identical(g_hm$RSID, "rs1000001")
})

test_that("FINNGEN template guard prevents hijacking generic REF/ALT files while keeping real FinnGen clean", {
  # 1. Generic uppercase REF/ALT + PVAL must NOT match FINNGEN and must warn
  generic_ref_alt <- dplyr::tibble(
    CHR = "1", POS = 100000L, REF = "A", ALT = "G",
    BETA = 0.05, SE = 0.01, PVAL = 1e-6
  )
  expect_warning(
    g_gen <- guess_names(generic_ref_alt),
    regexp = "Mapped ambiguous allele column\\(s\\).*`EffectAllele` <- `REF`, `OtherAllele` <- `ALT`"
  )
  expect_identical(g_gen$EffectAllele, "A")
  expect_identical(g_gen$OtherAllele, "G")

  # 2. Lowercase generic ref/alt + pval must NOT match FINNGEN and must warn
  lower_ref_alt <- dplyr::tibble(
    chr = "1", pos = 100000L, rsid = "rs1000001", ref = "A", alt = "G",
    beta = 0.05, se = 0.01, pval = 1e-6
  )
  expect_warning(
    g_low <- guess_names(lower_ref_alt),
    regexp = "Mapped ambiguous allele column\\(s\\)"
  )
  expect_identical(g_low$EffectAllele, "A")
  expect_identical(g_low$OtherAllele, "G")

  # 3. COVID-19 HGI header (#CHR, POS, REF, ALT, SNP, rsid, ...) must NOT match FINNGEN,
  #    must warn on REF/ALT, and must map rsid over SNP
  covid_hgi <- dplyr::tibble(
    `#CHR` = "1", POS = 100000L, REF = "A", ALT = "G",
    SNP = "1:100000:A:G", rsid = "rs1000001",
    all_inv_var_meta_beta = 0.05, all_inv_var_meta_sebeta = 0.01, all_inv_var_meta_p = 1e-6
  )
  expect_warning(
    g_covid <- guess_names(covid_hgi),
    regexp = "Mapped ambiguous allele column\\(s\\)"
  )
  expect_identical(g_covid$RSID, "rs1000001")
  expect_identical(g_covid$EffectAllele, "A")
  expect_identical(g_covid$OtherAllele, "G")

  # 4. UMich UKB-SAIGE VCF header must NOT match FINNGEN and must warn on REF/ALT
  umich_vcf <- dplyr::tibble(
    `#CHROM` = "1", POS = 100000L, ID = "rs1000001", REF = "A", ALT = "G",
    ac = 100L, af = 0.25, beta = 0.05, sebeta = 0.01, Tstat = 5.0, pval = 1e-6
  )
  expect_warning(
    g_umich <- guess_names(umich_vcf),
    regexp = "Mapped ambiguous allele column\\(s\\)"
  )
  expect_identical(g_umich$EffectAllele, "A")
  expect_identical(g_umich$OtherAllele, "G")

  # 5. Real FinnGen headers (both lowercase and uppercase) still match FINNGEN cleanly with 0 warnings
  fg_lower <- dplyr::tibble(
    `#chrom` = "1", pos = 100000L, rsids = "rs1000001",
    alt = "G", ref = "A", af_alt = 0.25,
    pval = 1e-6, beta = 0.05, sebeta = 0.01
  )
  expect_no_warning(g_fg_l <- guess_names(fg_lower))
  expect_identical(g_fg_l$EffectAllele, "G")
  expect_identical(g_fg_l$OtherAllele, "A")

  fg_upper <- purrr::set_names(fg_lower, toupper(colnames(fg_lower)))
  expect_no_warning(g_fg_u <- guess_names(fg_upper))
  expect_identical(g_fg_u$EffectAllele, "G")
  expect_identical(g_fg_u$OtherAllele, "A")
  expect_equal(g_fg_u$EAF, 0.25)
  expect_equal(g_fg_u$SE, 0.01)
})
