test_that("map_to_dbsnp() maps GRCh37, GRCh38, and RSID inputs accurately and rejects empty input", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn_37 <- make_synthetic_sumstat(build = "37")
  syn_38 <- make_synthetic_sumstat(build = "38")

  res_37 <- map_to_dbsnp(syn_37, build = "37", dbsnp_path = syn_dbsnp)
  expect_identical(nrow(res_37), nrow(syn_37))
  expect_identical(sort(res_37$RSID), sort(syn_37$RSID))
  expect_identical(res_37$POS_38[match(syn_37$RSID, res_37$RSID)], syn_38$POS)

  res_38 <- map_to_dbsnp(syn_38, build = "38", dbsnp_path = syn_dbsnp)
  expect_identical(nrow(res_38), nrow(syn_38))
  expect_identical(res_38$POS_37[match(syn_38$RSID, res_38$RSID)], syn_37$POS)

  res_rsid <- map_to_dbsnp(dplyr::select(syn_37, RSID), build = "NA", dbsnp_path = syn_dbsnp)
  expect_identical(sort(res_rsid$RSID), sort(syn_37$RSID))

  expect_error(map_to_dbsnp(dplyr::tibble(.rows = 0), build = "37", dbsnp_path = syn_dbsnp))
  expect_error(map_to_dbsnp(dplyr::tibble(.rows = 1), build = "37", dbsnp_path = dbsnp_path))
})

test_that("infer_build() distinguishes GRCh37 from GRCh38 accurately", {
  syn_dbsnp <- make_synthetic_dbsnp()
  expect_identical(infer_build(make_synthetic_sumstat("37"), dbsnp_path = syn_dbsnp), "37")
  expect_identical(infer_build(make_synthetic_sumstat("38"), dbsnp_path = syn_dbsnp), "38")
  expect_identical(infer_build(test_sumstat, dbsnp_path = dbsnp_path), "37")
})

test_that("repair_ids() flags missing dbSNP entries, incompatible alleles, and lifts both builds", {
  syn_dbsnp <- make_synthetic_dbsnp()

  # GRCh37 input with: 5 valid SNPs + 1 missing POS + 1 incompatible allele pair
  inp_37 <- dplyr::bind_rows(
    make_synthetic_sumstat("37"),
    dplyr::tibble(
      CHR = c("1", "1"),
      POS = c(999999L, 100000L),
      RSID = c("rs_missing", "rs_bad_alleles"),
      EffectAllele = c("A", "A"),
      OtherAllele = c("G", "C"),
      B = c(0.01, 0.01), SE = c(0.01, 0.01), P = c(0.3, 0.3),
      EAF = c(0.2, 0.2), N = c(50000L, 50000L)
    )
  ) |>
    dplyr::mutate(rowid = seq_len(dplyr::n()))

  rep_37 <- repair_ids(inp_37, repair = "rsid", build = "37", dbsnp_path = syn_dbsnp)
  expect_identical(nrow(rep_37), nrow(inp_37))
  expect_identical(rep_37$no_dbsnp_entry, c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE))
  expect_identical(rep_37$incompat_alleles, c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE))
  expect_identical(rep_37$POS_38[1:5], c(110000L, 210000L, 310000L, 510000L, 15100000L))
  expect_identical(rep_37$RSID[1:5], c("rs1000001", "rs1000002", "rs1000003", "rs1000005", "rs2100001"))

  # GRCh38 input with build-specific allele (rs1000004: REF_38=A, ALT_38=T)
  inp_38 <- dplyr::tibble(
    rowid = 1:2,
    CHR = c("1", "1"),
    POS = c(110000L, 410000L),
    EffectAllele = c("G", "T"),
    OtherAllele = c("A", "A")
  )
  rep_38 <- repair_ids(inp_38, repair = "rsid", build = "38", dbsnp_path = syn_dbsnp)
  expect_identical(rep_38$RSID, c("rs1000001", "rs1000004"))
  expect_identical(rep_38$POS_37, c(100000L, 400000L))
  expect_false(any(rep_38$no_dbsnp_entry))
  expect_false(any(rep_38$incompat_alleles))

  # Repair CHR/POS from RSID
  inp_rsid <- make_synthetic_sumstat("37") |>
    dplyr::select(RSID, EffectAllele, OtherAllele) |>
    dplyr::mutate(rowid = seq_len(dplyr::n()))
  rep_pos <- repair_ids(inp_rsid, repair = "pos", dbsnp_path = syn_dbsnp)
  expect_identical(rep_pos$CHR, c("1", "1", "1", "1", "21"))
  expect_identical(rep_pos$POS_37, c(100000L, 200000L, 300000L, 500000L, 15000000L))
  expect_identical(rep_pos$POS_38, c(110000L, 210000L, 310000L, 510000L, 15100000L))
  expect_false(any(rep_pos$no_dbsnp_entry))
  expect_false(any(rep_pos$incompat_alleles))
})

test_that("repair_ids() matches expected no_dbsnp_entry count on test_sumstat", {
  ll <- repair_ids(tbl, repair = "rsid", dbsnp_path = dbsnp_path)
  expect_identical(sum(ll$no_dbsnp_entry), 21L)
  expect_identical(nrow(ll), nrow(tbl))

  tmp_rsid <- dplyr::select(test_sumstat, -CHR, -POS) |>
    flag_invalid_rsid() |>
    dplyr::filter(!invalid_rsid)
  repaired_pos <- repair_ids(tmp_rsid, repair = "pos", dbsnp_path = dbsnp_path)
  expect_identical(nrow(repaired_pos), nrow(tmp_rsid))
  expect_true(all(c("CHR", "POS_37", "POS_38", "REF_37", "REF_38") %in% colnames(repaired_pos)))
})

test_that("make_callback() filters flagged rows, drops logical columns, and logs removed rowids", {
  out_prefix <- withr::local_tempfile()
  cb <- make_callback(out_prefix)

  df <- dplyr::tibble(
    rowid = 1:4,
    B = c(0.1, 0.2, 0.3, 0.4),
    invalid_B = c(FALSE, TRUE, FALSE, FALSE),
    invalid_SE = c(FALSE, FALSE, FALSE, TRUE)
  )

  kept <- cb(df)
  expect_identical(kept$rowid, c(1L, 3L))
  expect_named(kept, c("rowid", "B"))

  rem_file <- paste0(out_prefix, ".parquet")
  expect_true(file.exists(rem_file))
  expect_identical(arrow::read_parquet(rem_file)$rowid, c(2L, 4L))
})

test_that("strand-flipped non-palindromic SNPs are flipped to forward strand and receive valid imputed EAF", {
  syn_dbsnp <- make_synthetic_dbsnp()
  # rs1000001 forward alleles: REF=A, ALT=G (EAF(G)=0.25).
  # Reverse-strand coding: EffectAllele=C, OtherAllele=T.
  syn_tbl <- make_synthetic_sumstat(build = "37") |>
    dplyr::select(-EAF) |>
    dplyr::mutate(
      EffectAllele = dplyr::if_else(RSID == "rs1000001", "C", EffectAllele),
      OtherAllele = dplyr::if_else(RSID == "rs1000001", "T", OtherAllele)
    )
  out_dir <- file.path(withr::local_tempdir(), "run")

  res <- tidyGWAS(
    tbl = syn_tbl,
    dbsnp_path = syn_dbsnp,
    impute_freq = "EUR",
    output_dir = out_dir
  )

  row1 <- dplyr::filter(res, RSID == "rs1000001")
  expect_identical(nrow(row1), 1L)
  expect_identical(row1$EffectAllele, "G")
  expect_identical(row1$OtherAllele, "A")
  expect_equal(row1$B, 0.05)
  expect_equal(row1$EAF, 0.25)
})

test_that("RSID-only tidyGWAS respects default_build = '38' for build-specific alleles", {
  syn_dbsnp <- make_synthetic_dbsnp()
  # rs1000004 has REF_37=A, ALT_37=G vs REF_38=A, ALT_38=T.
  syn_tbl <- dplyr::tibble(
    RSID = c("rs1000001", "rs1000004"),
    EffectAllele = c("G", "T"),
    OtherAllele = c("A", "A"),
    B = c(0.05, 0.02),
    SE = c(0.01, 0.01),
    P = c(5.7e-7, 0.0455),
    N = c(50000L, 50000L)
  )
  out_dir <- file.path(withr::local_tempdir(), "run")

  res <- tidyGWAS(
    tbl = syn_tbl,
    dbsnp_path = syn_dbsnp,
    default_build = "38",
    output_dir = out_dir
  )

  expect_true("rs1000004" %in% res$RSID)
  expect_identical(nrow(res), 2L)
})

test_that("update_rsid() replaces merged RSIDs and writes updated_rsid.parquet", {
  syn_dbsnp <- make_synthetic_dbsnp()
  # rs9999001 -> rs1000001 in make_synthetic_dbsnp()
  df <- dplyr::tibble(
    rowid = 1:3,
    RSID = c("rs9999001", "rs1000002", "rs1000003"),
    EffectAllele = c("G", "C", "A"),
    OtherAllele = c("A", "T", "G")
  )
  fp <- withr::local_tempfile(fileext = ".parquet")

  updated <- update_rsid(df, filepath = fp, dbsnp_path = syn_dbsnp)
  expect_identical(updated$RSID, c("rs1000001", "rs1000002", "rs1000003"))
  expect_identical(updated$rowid, 1:3)
  expect_true(file.exists(fp))

  log_tbl <- arrow::read_parquet(fp)
  expect_identical(log_tbl$rowid, 1L)
  expect_identical(log_tbl$old_RSID, "rs9999001")
  expect_identical(log_tbl$RSID, "rs1000001")
})

test_that("RSID-only tidyGWAS normalizes mixed-case RSIDs before merged-RSID update and dbSNP join", {
  syn_dbsnp <- make_synthetic_dbsnp()
  df <- make_synthetic_sumstat("37") |>
    dplyr::select(-CHR, -POS) |>
    dplyr::mutate(RSID = c("RS9999001", "Rs1000002", "RS1000003", "rS1000005", "rs2100001"))

  res <- tidyGWAS(df, dbsnp_path = syn_dbsnp, output_dir = file.path(withr::local_tempdir(), "case_rs"))
  expect_identical(nrow(res), 5L)
  expect_setequal(res$RSID, make_synthetic_sumstat("37")$RSID)
})

test_that("infer_build() warns on 0 matches and on 0-row input", {
  syn_dbsnp <- make_synthetic_dbsnp()
  unmatched <- dplyr::mutate(make_synthetic_sumstat("37"), POS = POS + 777L)
  expect_warning(
    b <- infer_build(unmatched, dbsnp_path = syn_dbsnp),
    regexp = "0 sampled SNPs matched"
  )
  expect_identical(b, "38")

  empty_tbl <- dplyr::slice(make_synthetic_sumstat("37"), 0L)
  expect_warning(
    b0 <- infer_build(empty_tbl, dbsnp_path = syn_dbsnp),
    regexp = "0 rows provided"
  )
  expect_identical(b0, "38")
})

test_that("RSID-only tidyGWAS preserves X:POS and X:POS:A1:A2 rows through update_rsid() and validate_rsid()", {
  syn_dbsnp <- make_synthetic_dbsnp()
  df <- dplyr::tibble(
    RSID = c("RS9999001", "X:990000", "X:990000:C:T", "chrX:990000"),
    EffectAllele = c("G", "T", "T", "T"),
    OtherAllele = c("A", "C", "C", "C"),
    B = c(0.05, 0.02, 0.03, 0.04),
    SE = c(0.01, 0.01, 0.01, 0.01),
    P = c(5.7e-7, 0.04, 0.002, 0.0001)
  )

  # Keep duplicates to verify all three X:POS formats parse and align cleanly
  out_dir <- file.path(withr::local_tempdir(), "rsid_chrx")
  res <- tidyGWAS(
    df,
    dbsnp_path = syn_dbsnp,
    build = "37",
    allow_duplications = TRUE,
    output_dir = out_dir
  )
  expect_valid_tidygwas_output(res, out_dir = out_dir, input_nrow = 4L)
  expect_identical(nrow(res), 4L)
  expect_identical(sum(res$RSID == "rs2300001" & res$CHR == "X"), 3L)
  expect_identical(sum(res$RSID == "rs1000001" & res$CHR == "1"), 1L)
})

test_that("allele_in_alt() matches exact comma-delimited tokens without substring false positives", {
  expect_identical(
    allele_in_alt(c("A", "T", "G", "A", "C"), c("A", "A,T", "AT,G", "AT,G", NA_character_)),
    c(TRUE, TRUE, TRUE, FALSE, FALSE)
  )
})
