# validate_rsid ---------------------------------------------------------------

test_that("validate_rsid() splits valid rsIDs, parses CHR:POS entries, and logs unparseable rows", {
  syn_tbl <- make_synthetic_sumstat("37") |>
    dplyr::mutate(rowid = seq_len(dplyr::n())) |>
    dplyr::select(-CHR, -POS)

  # All valid rsIDs -> without_rsid is NULL
  res_all_valid <- validate_rsid(syn_tbl, withr::local_tempfile(fileext = ".parquet"))
  expect_identical(nrow(res_all_valid$main), 5L)
  expect_null(res_all_valid$without_rsid)

  # Mix of valid rsID, parseable CHR:POS, and unparseable "."
  mixed <- syn_tbl |>
    dplyr::mutate(
      RSID = dplyr::case_when(
        rowid == 1L ~ "1:100000",
        rowid == 2L ~ ".",
        .default = RSID
      )
    )
  inv_fp <- withr::local_tempfile(fileext = ".parquet")
  res_mixed <- validate_rsid(mixed, inv_fp)

  expect_identical(res_mixed$main$rowid, c(3L, 4L, 5L))
  expect_identical(res_mixed$without_rsid$rowid, 1L)
  expect_identical(res_mixed$without_rsid$CHR, "1")
  expect_identical(res_mixed$without_rsid$POS, "100000")
  expect_true(file.exists(inv_fp))
  expect_identical(arrow::read_parquet(inv_fp)$rowid, 2L)

  # Rejects data frames that already contain CHR or POS
  expect_error(
    validate_rsid(make_synthetic_sumstat("37"), withr::local_tempfile(fileext = ".parquet")),
    "without CHR and POS"
  )
})

# validate_chr / validate_pos / validate_alleles ------------------------------

test_that("validate_chr() normalizes UCSC and numeric sex/MT chromosomes and flags invalid values", {
  df <- dplyr::tibble(
    rowid = 1:11,
    CHR = c("1", "chr2", "CHR10", "ch22", "23", "24", "25", "26", "M", "27", NA_character_)
  )
  res <- validate_chr(df)

  expect_identical(
    res$CHR,
    c("1", "2", "10", "22", "X", "Y", "XY", "MT", "MT", "27", NA_character_)
  )
  expect_identical(
    res$invalid_CHR,
    c(rep(FALSE, 9L), TRUE, TRUE)
  )

  # Regression check on test_sumstat with chr prefixes
  before <- test_sumstat$CHR
  tmp <- dplyr::mutate(
    test_sumstat,
    CHR = dplyr::if_else(EffectAllele == "T", as.character(CHR), paste0("chr", CHR))
  )
  after <- validate_columns(tmp, "CHR")
  expect_identical(as.character(before), after$CHR)
  expect_false(any(after$invalid_CHR))
})

test_that("validate_pos() flags non-positive, missing, and out-of-range positions", {
  df <- dplyr::tibble(rowid = 1:5, POS = c(100, 0, -5, 1e9, NA_real_))
  res <- validate_pos(df)

  expect_type(res$POS, "integer")
  expect_identical(res$invalid_POS, c(FALSE, TRUE, TRUE, TRUE, TRUE))
})

test_that("validate_effectallele() and validate_otherallele() uppercase alleles and flag non-ACGT or identical pairs", {
  df <- dplyr::tibble(
    rowid = 1:5,
    EffectAllele = c("a", "C", "G", "AT", "N"),
    OtherAllele  = c("g", "c", "t", "A",  "A")
  )
  res <- df |>
    validate_effectallele() |>
    validate_otherallele()

  expect_identical(res$EffectAllele, c("A", "C", "G", "AT", "N"))
  expect_identical(res$OtherAllele, c("G", "C", "T", "A", "A"))
  expect_identical(res$invalid_EffectAllele, c(FALSE, FALSE, FALSE, TRUE, TRUE))
  expect_identical(res$invalid_OtherAllele, c(FALSE, TRUE, FALSE, FALSE, FALSE))

  expect_message(validate_columns(pval_as_char_df, "EffectAllele"))
  expect_message(validate_columns(pval_as_char_df, "OtherAllele"))
})

# Statistical column validators -----------------------------------------------

test_that("validate_p() replaces P == 0 with convert_p and flags out-of-range or non-finite values", {
  df <- dplyr::tibble(rowid = 1:7, P = c("0.05", "0", "1", "-0.01", "1.01", NA_character_, "1e-300"))
  res <- validate_p(df, convert_p = 1e-300)

  expect_equal(res$P[c(1, 2, 3, 7)], c(0.05, 1e-300, 1, 1e-300))
  expect_identical(res$invalid_P, c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, FALSE))
})

test_that("validate_se(), validate_eaf(), validate_info(), and N validators enforce exact boundaries", {
  df <- dplyr::tibble(
    rowid = 1:5,
    SE = c(0.01, 0, -0.1, Inf, NA_real_),
    EAF = c(0.25, 0, 1, -0.1, NA_real_),
    INFO = c(0.95, 1.5, 0, 2.1, NA_real_),
    N = c(1000, 0, -10, NA_real_, 5000),
    CaseN = c(500, 0, -1, NA_real_, 100),
    ControlN = c(500, 0, -1, NA_real_, 100),
    EffectiveN = c(500, 0, -1, NA_real_, 100)
  )

  expect_identical(validate_se(df)$invalid_SE, c(FALSE, TRUE, TRUE, TRUE, TRUE))
  expect_identical(validate_eaf(df)$invalid_EAF, c(FALSE, TRUE, TRUE, TRUE, TRUE))
  expect_identical(validate_info(df)$invalid_INFO, c(FALSE, FALSE, TRUE, TRUE, TRUE))
  expect_identical(validate_n(df)$invalid_N, c(FALSE, TRUE, TRUE, TRUE, FALSE))
  expect_identical(validate_casen(df)$invalid_CaseN, c(FALSE, TRUE, TRUE, TRUE, FALSE))
  expect_identical(validate_controln(df)$invalid_ControlN, c(FALSE, TRUE, TRUE, TRUE, FALSE))
  expect_identical(validate_effectiven(df)$invalid_EffectiveN, c(FALSE, TRUE, TRUE, TRUE, FALSE))
})

test_that("validate_b() flags non-finite B and warns when median suggests odds ratios", {
  df <- dplyr::tibble(rowid = 1:4, B = c(0.02, -0.01, NA_real_, Inf))
  res <- validate_b(df)
  expect_identical(res$invalid_B, c(FALSE, FALSE, TRUE, TRUE))

  expect_message(
    validate_columns(dplyr::mutate(test_sumstat, B = exp(B)), "B"),
    regexp = "indicating that B has been mislabelled"
  )
})

test_that("validate_z() flags non-finite Z and warns on extreme positive Z", {
  tmp <- dplyr::mutate(test_sumstat, Z = B / SE)
  tmp$Z[100L] <- 500
  expect_message(validate_columns(tmp, "Z"), regexp = "WARNING")

  clean_z <- validate_columns(tmp[-100L, ], "Z")
  expect_false(any(clean_z$invalid_Z))

  na_z <- dplyr::tibble(rowid = 1:3, Z = c(1.5, NA_real_, Inf))
  expect_identical(validate_z(na_z)$invalid_Z, c(FALSE, TRUE, TRUE))
})

test_that("validate_sumstat() runs all validators and filters invalid rows via filter_func", {
  syn_tbl <- make_synthetic_sumstat("37") |>
    dplyr::mutate(
      rowid = seq_len(dplyr::n()),
      SE = dplyr::if_else(rowid == 2L, -0.05, SE),
      EAF = dplyr::if_else(rowid == 4L, 1.2, EAF)
    )

  cb_prefix <- withr::local_tempfile()
  res <- validate_sumstat(syn_tbl, filter_func = make_callback(cb_prefix), convert_p = 1e-300)

  expect_identical(res$rowid, c(1L, 3L, 5L))
  expect_false(any(startsWith(colnames(res), "invalid_")))
  expect_identical(sort(arrow::read_parquet(paste0(cb_prefix, ".parquet"))$rowid), c(2L, 4L))

  # pval_as_char_df coerces character P cleanly
  pval_df <- pval_as_char_df
  pval_df$rowid <- seq_len(nrow(pval_df))
  expect_message(validated <- validate_sumstat(pval_df, convert_p = 0))
  expect_type(validated$P, "double")
})

test_that("RSID-only tidyGWAS handles unparseable invalid RSIDs when without_rsid is empty", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn_tbl <- make_synthetic_sumstat(build = "37") |>
    dplyr::select(-CHR, -POS) |>
    dplyr::mutate(RSID = dplyr::if_else(dplyr::row_number() == 1L, ".", RSID))
  out_dir <- file.path(withr::local_tempdir(), "run")

  res <- tidyGWAS(
    tbl = syn_tbl,
    dbsnp_path = syn_dbsnp,
    output_dir = out_dir
  )

  expect_identical(nrow(res), 4L)
  expect_false(1L %in% res$rowid)
  inv_file <- file.path(out_dir, "pipeline_info", "removed_invalid_rsid.parquet")
  expect_true(file.exists(inv_file))
  expect_identical(arrow::read_parquet(inv_file)$rowid, 1L)
})

test_that("RSID-only tidyGWAS handles inputs where all rows are CHR:POS-formatted", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn_tbl <- make_synthetic_sumstat(build = "37") |>
    dplyr::mutate(RSID = paste0(CHR, ":", POS)) |>
    dplyr::select(-CHR, -POS)
  out_dir <- file.path(withr::local_tempdir(), "run")

  res <- tidyGWAS(
    tbl = syn_tbl,
    dbsnp_path = syn_dbsnp,
    output_dir = out_dir
  )

  expect_identical(nrow(res), nrow(syn_tbl))
  expect_identical(sort(res$RSID), sort(make_synthetic_sumstat("37")$RSID))
})

test_that("validate_b() handles an all-NA B column without crashing", {
  all_na_b <- dplyr::tibble(rowid = 1:2, B = c(NA_real_, NA_real_))
  res_b <- validate_b(all_na_b)
  expect_identical(res_b$invalid_B, c(TRUE, TRUE))
})

test_that("validate_z() warns on extreme negative Z scores and handles all-NA Z cleanly", {
  neg_z <- dplyr::tibble(rowid = 1:2, Z = c(-500, 1.5))
  expect_message(validate_z(neg_z), regexp = "WARNING")

  all_na_z <- dplyr::tibble(rowid = 1:2, Z = c(NA_real_, NA_real_))
  res_na <- validate_z(all_na_z)
  expect_identical(res_na$invalid_Z, c(TRUE, TRUE))
})

test_that("validators trim leading/trailing whitespace on CHR, RSID, EffectAllele, and OtherAllele", {
  syn_dbsnp <- make_synthetic_dbsnp()
  df <- make_synthetic_sumstat("37") |>
    dplyr::mutate(
      CHR = paste0(" ", CHR, " "),
      EffectAllele = paste0(" ", tolower(EffectAllele), " "),
      OtherAllele = paste0(" ", OtherAllele, " ")
    )

  res <- tidyGWAS(df, dbsnp_path = syn_dbsnp, output_dir = file.path(withr::local_tempdir(), "ws"))
  expect_identical(nrow(res), 5L)
  expect_identical(sort(res$RSID), sort(make_synthetic_sumstat("37")$RSID))
})

test_that("validators coerce classed numeric vectors (e.g. bit64::integer64) to plain base types", {
  classed_p <- structure(c(0, 0.05), class = "classed_double")
  df <- dplyr::tibble(rowid = 1:2, P = classed_p)
  res <- validate_p(df, convert_p = 1e-300)
  expect_false(is.object(res$P))
  expect_equal(res$P, c(1e-300, 0.05))
  expect_identical(res$invalid_P, c(FALSE, FALSE))

  if (rlang::is_installed("bit64")) {
    df64 <- dplyr::tibble(rowid = 1:2, P = bit64::as.integer64(c(0, 1)))
    res64 <- validate_p(df64, convert_p = 1e-300)
    expect_false(is.object(res64$P))
    expect_equal(res64$P, c(1e-300, 1))
    expect_identical(res64$invalid_P, c(FALSE, FALSE))
  }
})
