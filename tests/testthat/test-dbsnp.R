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

test_that("update_rsid() resolves 1-hop, 2-hop, 3-hop, and 7-hop merge chains and respects max_hops", {
  syn_dbsnp <- make_synthetic_dbsnp()
  merged_tbl <- dplyr::tibble(
    old_RSID = c(
      # 1-hop: rs11 -> rs1000001
      "rs11",
      # 2-hop: rs21 -> rs22 -> rs1000002
      "rs21", "rs22",
      # 3-hop: rs31 -> rs32 -> rs33 -> rs1000003
      "rs31", "rs32", "rs33",
      # 7-hop: rs71 -> rs72 -> rs73 -> rs74 -> rs75 -> rs76 -> rs77 -> rs1000005
      "rs71", "rs72", "rs73", "rs74", "rs75", "rs76", "rs77",
      # 12-hop chain to verify max_hops = 10L cap
      paste0("rs800", 0:11)
    ),
    RSID = c(
      "rs1000001",
      "rs22", "rs1000002",
      "rs32", "rs33", "rs1000003",
      "rs72", "rs73", "rs74", "rs75", "rs76", "rs77", "rs1000005",
      paste0("rs800", 1:12)
    )
  )
  arrow::write_parquet(
    merged_tbl,
    file.path(syn_dbsnp, "refsnp-merged", "part-0.parquet")
  )

  df <- dplyr::tibble(
    rowid = 1:6,
    RSID = c("rs11", "rs21", "rs31", "rs71", "rs2100001", "rs8000")
  )
  fp <- withr::local_tempfile(fileext = ".parquet")

  res <- update_rsid(df, filepath = fp, dbsnp_path = syn_dbsnp)
  expect_identical(nrow(res), 6L)
  expect_identical(res$rowid, 1:6)
  expect_identical(
    res$RSID,
    c("rs1000001", "rs1000002", "rs1000003", "rs1000005", "rs2100001", "rs80010")
  )

  expect_true(file.exists(fp))
  log_tbl <- arrow::read_parquet(fp)
  expect_named(log_tbl, c("rowid", "RSID", "old_RSID"))
  expect_identical(nrow(log_tbl), 5L)
  expect_identical(log_tbl$rowid, c(1L, 2L, 3L, 4L, 6L))
  expect_identical(log_tbl$old_RSID, c("rs11", "rs21", "rs31", "rs71", "rs8000"))
  expect_identical(log_tbl$RSID, c("rs1000001", "rs1000002", "rs1000003", "rs1000005", "rs80010"))
})

test_that("update_rsid() resolves overlapping chain inputs (A and B where A -> B -> C) and integrates with tidyGWAS()", {
  syn_dbsnp <- make_synthetic_dbsnp()
  merged_tbl <- dplyr::tibble(
    old_RSID = c("rs900001", "rs900002"),
    RSID = c("rs900002", "rs1000001")
  )
  arrow::write_parquet(
    merged_tbl,
    file.path(syn_dbsnp, "refsnp-merged", "part-0.parquet")
  )

  df_unit <- dplyr::tibble(
    rowid = 1:3,
    RSID = c("rs900001", "rs900002", "rs1000002")
  )
  fp <- withr::local_tempfile(fileext = ".parquet")
  upd <- update_rsid(df_unit, filepath = fp, dbsnp_path = syn_dbsnp)
  expect_identical(upd$RSID, c("rs1000001", "rs1000001", "rs1000002"))
  log_tbl <- arrow::read_parquet(fp)
  expect_named(log_tbl, c("rowid", "RSID", "old_RSID"))
  expect_identical(log_tbl$rowid, c(1L, 2L))
  expect_identical(log_tbl$old_RSID, c("rs900001", "rs900002"))
  expect_identical(log_tbl$RSID, c("rs1000001", "rs1000001"))

  # End-to-end tidyGWAS(): allow_duplications = FALSE deduplicates (keeps lower P)
  gwas_in <- dplyr::tibble(
    RSID = c("rs900001", "rs900002", "rs1000002"),
    EffectAllele = c("G", "G", "C"),
    OtherAllele = c("A", "A", "T"),
    B = c(0.05, 0.04, -0.04),
    SE = c(0.01, 0.01, 0.02),
    P = c(1e-6, 1e-4, 0.0455),
    EAF = c(0.25, 0.25, 0.70),
    N = c(50000L, 50000L, 50000L)
  )

  out_dedup <- file.path(withr::local_tempdir(), "overlap_dedup")
  res_dedup <- tidyGWAS(
    gwas_in,
    dbsnp_path = syn_dbsnp,
    build = "37",
    allow_duplications = FALSE,
    output_dir = out_dedup
  )
  expect_valid_tidygwas_output(res_dedup, out_dir = out_dedup, input_nrow = 3L)
  expect_identical(nrow(res_dedup), 2L)
  expect_identical(sort(res_dedup$rowid), c(1L, 3L))
  expect_setequal(res_dedup$RSID, c("rs1000001", "rs1000002"))

  # End-to-end tidyGWAS(): allow_duplications = TRUE preserves both distinct rowids
  out_keep <- file.path(withr::local_tempdir(), "overlap_keep")
  res_keep <- tidyGWAS(
    gwas_in,
    dbsnp_path = syn_dbsnp,
    build = "37",
    allow_duplications = TRUE,
    output_dir = out_keep
  )
  expect_valid_tidygwas_output(res_keep, out_dir = out_keep, input_nrow = 3L)
  expect_identical(nrow(res_keep), 3L)
  expect_identical(sort(res_keep$rowid), c(1L, 2L, 3L))
  expect_identical(sum(res_keep$RSID == "rs1000001"), 2L)
})

test_that("update_rsid() filters NA and empty-string targets on hop 1 and hop 2", {
  syn_dbsnp <- make_synthetic_dbsnp()
  merged_tbl <- dplyr::tibble(
    old_RSID = c("rs_na1", "rs_emp1", "rs_ws1", "rs_h1_na", "rs_mid_na", "rs_h1_emp", "rs_mid_emp"),
    RSID = c(NA_character_, "", "   ", "rs_mid_na", NA_character_, "rs_mid_emp", "")
  )
  arrow::write_parquet(
    merged_tbl,
    file.path(syn_dbsnp, "refsnp-merged", "part-0.parquet")
  )

  df <- dplyr::tibble(
    rowid = 1:5,
    RSID = c("rs_na1", "rs_emp1", "rs_ws1", "rs_h1_na", "rs_h1_emp")
  )
  fp <- withr::local_tempfile(fileext = ".parquet")
  res <- update_rsid(df, filepath = fp, dbsnp_path = syn_dbsnp)

  expect_false(anyNA(res$RSID))
  expect_true(all(nzchar(res$RSID)))
  expect_identical(res$RSID, c("rs_na1", "rs_emp1", "rs_ws1", "rs_mid_na", "rs_mid_emp"))

  log_tbl <- arrow::read_parquet(fp)
  expect_named(log_tbl, c("rowid", "RSID", "old_RSID"))
  expect_identical(log_tbl$rowid, c(4L, 5L))
  expect_identical(log_tbl$old_RSID, c("rs_h1_na", "rs_h1_emp"))
  expect_identical(log_tbl$RSID, c("rs_mid_na", "rs_mid_emp"))

  # Only hop-1 NA/empty matches -> no updated_rsid.parquet written
  fp_none <- withr::local_tempfile(fileext = ".parquet")
  res_none <- update_rsid(df[1:3, ], filepath = fp_none, dbsnp_path = syn_dbsnp)
  expect_identical(res_none$RSID, c("rs_na1", "rs_emp1", "rs_ws1"))
  expect_false(file.exists(fp_none))
})

test_that("update_rsid() handles self-loops and cycles safely without oscillation or NA", {
  syn_dbsnp <- make_synthetic_dbsnp()
  merged_tbl <- dplyr::tibble(
    old_RSID = c(
      # Self-loop: rs_self -> rs_self
      "rs_self",
      # 2-cycle: rs_c2a -> rs_c2b -> rs_c2a
      "rs_c2a", "rs_c2b",
      # Lasso cycle: rs_l0 -> rs_l1 -> rs_l2 -> rs_l1
      "rs_l0", "rs_l1", "rs_l2",
      # Normal 2-hop chain alongside cycles
      "rs_ok1", "rs_ok2"
    ),
    RSID = c(
      "rs_self",
      "rs_c2b", "rs_c2a",
      "rs_l1", "rs_l2", "rs_l1",
      "rs_ok2", "rs1000001"
    )
  )
  arrow::write_parquet(
    merged_tbl,
    file.path(syn_dbsnp, "refsnp-merged", "part-0.parquet")
  )

  df <- dplyr::tibble(
    rowid = 1:5,
    RSID = c("rs_self", "rs_c2a", "rs_l0", "rs_l1", "rs_ok1")
  )
  fp10 <- withr::local_tempfile(fileext = ".parquet")
  fp9 <- withr::local_tempfile(fileext = ".parquet")

  res10 <- update_rsid(df, filepath = fp10, dbsnp_path = syn_dbsnp, max_hops = 10L)
  res9 <- update_rsid(df, filepath = fp9, dbsnp_path = syn_dbsnp, max_hops = 9L)

  expect_false(anyNA(res10$RSID))
  expect_true(all(nzchar(res10$RSID)))
  # Self-loop and direct cycles return to orig_rs (unchanged); no parity oscillation
  expect_identical(res10$RSID[1L], "rs_self")
  expect_identical(res10$RSID[2L], "rs_c2a")
  expect_identical(res10$RSID[4L], "rs_l1")
  expect_identical(res10$RSID[5L], "rs1000001")
  expect_identical(res10$RSID, res9$RSID)

  log_tbl <- arrow::read_parquet(fp10)
  expect_named(log_tbl, c("rowid", "RSID", "old_RSID"))
  expect_false(any(c(1L, 2L, 4L) %in% log_tbl$rowid))
  expect_true(5L %in% log_tbl$rowid)
  expect_identical(log_tbl$RSID[log_tbl$rowid == 5L], "rs1000001")
})

test_that("update_rsid() handles duplicate ref keys, uppercase targets, data.table, 0-row, and 0-match inputs", {
  syn_dbsnp <- make_synthetic_dbsnp()
  merged_tbl <- dplyr::tibble(
    old_RSID = c(
      # Duplicate old_RSID: deterministic match() first valid
      "rs_dup", "rs_dup",
      # Duplicate where first target is NA and second is valid
      "rs_dup_na", "rs_dup_na",
      # Uppercase & whitespace target across 2 hops -> rs1000001
      "rs_up1", "rs_up2"
    ),
    RSID = c(
      "rs1000002", "rs1000003",
      NA_character_, "rs1000005",
      "  RS_UP2 ", "RS1000001"
    )
  )
  arrow::write_parquet(
    merged_tbl,
    file.path(syn_dbsnp, "refsnp-merged", "part-0.parquet")
  )

  # Duplicate ref keys + uppercase multi-hop target on data.table input
  dt_in <- data.table::data.table(
    rowid = 1:4,
    RSID = c("rs_dup", "rs_dup_na", "RS_UP1", "rs2100001")
  )
  fp_dt <- withr::local_tempfile(fileext = ".parquet")
  res_dt <- update_rsid(dt_in, filepath = fp_dt, dbsnp_path = syn_dbsnp)
  expect_s3_class(res_dt, "data.table")
  expect_identical(nrow(res_dt), 4L)
  expect_identical(res_dt$rowid, 1:4)
  expect_identical(res_dt$RSID, c("rs1000002", "rs1000005", "rs1000001", "rs2100001"))

  log_dt <- arrow::read_parquet(fp_dt)
  expect_named(log_dt, c("rowid", "RSID", "old_RSID"))
  expect_identical(log_dt$rowid, 1:3)
  expect_identical(log_dt$old_RSID, c("rs_dup", "rs_dup_na", "rs_up1"))
  expect_identical(log_dt$RSID, c("rs1000002", "rs1000005", "rs1000001"))

  # 0-row input returns 0-row tibble without writing parquet
  fp_empty <- withr::local_tempfile(fileext = ".parquet")
  empty_df <- dplyr::tibble(rowid = integer(), RSID = character())
  res_empty <- update_rsid(empty_df, filepath = fp_empty, dbsnp_path = syn_dbsnp)
  expect_identical(nrow(res_empty), 0L)
  expect_false(file.exists(fp_empty))

  # 0-match input (including NA and non-rs CHR:POS entries) leaves RSID intact and writes no parquet
  fp_nomatch <- withr::local_tempfile(fileext = ".parquet")
  nomatch_df <- dplyr::tibble(rowid = 1:3, RSID = c("rs2100001", "X:990000", NA_character_))
  res_nomatch <- update_rsid(nomatch_df, filepath = fp_nomatch, dbsnp_path = syn_dbsnp)
  expect_identical(res_nomatch$RSID, c("rs2100001", "X:990000", NA_character_))
  expect_false(file.exists(fp_nomatch))
})

test_that("process_rsid_track() uses one consistent inferred build across RSID and CHR:POS rows", {
  syn_dbsnp <- make_synthetic_dbsnp()
  # rs1000004 has build-specific alleles: GRCh37 = A/G vs GRCh38 = A/T.
  # Pair rs1000004 (A/T, valid ONLY on GRCh38) with GRCh38 CHR:POS entries in RSID column
  # while build = "NA" and default_build = "37".
  mixed_rsid_b38 <- dplyr::tibble(
    RSID = c("rs1000004", "1:110000", "1:210000"),
    EffectAllele = c("T", "G", "C"),
    OtherAllele = c("A", "A", "T"),
    B = c(0.02, 0.05, -0.04),
    SE = c(0.01, 0.01, 0.02),
    P = c(0.0455, 5.7e-7, 0.0455),
    N = c(50000L, 50000L, 50000L)
  )

  out_dir <- file.path(withr::local_tempdir(), "mixed_rsid_b38")
  expect_warning(
    res <- tidyGWAS(
      mixed_rsid_b38,
      dbsnp_path = syn_dbsnp,
      build = "NA",
      default_build = "37",
      output_dir = out_dir
    ),
    regexp = "GRCh38.*default_build.*split-build"
  )
  expect_valid_tidygwas_output(res, out_dir = out_dir, input_nrow = 3L)
  expect_identical(nrow(res), 3L)
  expect_true("rs1000004" %in% res$RSID)
  expect_setequal(res$RSID, c("rs1000004", "rs1000001", "rs1000002"))
  expect_identical(yaml::read_yaml(file.path(out_dir, "metadata.yaml"))$inferred_build, "38")

  # When CHR:POS entries match default_build ("37"), no override warning is emitted
  mixed_rsid_b37 <- dplyr::tibble(
    RSID = c("rs1000004", "1:100000", "1:200000"),
    EffectAllele = c("G", "G", "C"),
    OtherAllele = c("A", "A", "T"),
    B = c(0.02, 0.05, -0.04),
    SE = c(0.01, 0.01, 0.02),
    P = c(0.0455, 5.7e-7, 0.0455),
    N = c(50000L, 50000L, 50000L)
  )
  out_dir37 <- file.path(withr::local_tempdir(), "mixed_rsid_b37")
  expect_no_warning(
    res37 <- tidyGWAS(
      mixed_rsid_b37,
      dbsnp_path = syn_dbsnp,
      build = "NA",
      default_build = "37",
      output_dir = out_dir37
    )
  )
  expect_identical(nrow(res37), 3L)
  expect_identical(yaml::read_yaml(file.path(out_dir37, "metadata.yaml"))$inferred_build, "37")
})

test_that("infer_build() warns on genuinely mixed-build coordinates without false-firing on single-build or shared-pos data", {
  tmp_dbsnp <- withr::local_tempdir()
  n_var <- 30L
  v155 <- dplyr::tibble(
    POS_37 = seq(100000L, by = 1000L, length.out = n_var),
    POS_38 = seq(200000L, by = 1000L, length.out = n_var),
    RSID = seq_len(n_var) + 500000L,
    REF_37 = rep("A", n_var),
    REF_38 = rep("A", n_var),
    ALT_37 = rep("G", n_var),
    ALT_38 = rep("G", n_var),
    CHR = c(rep("1", n_var - 1L), "X")
  )
  arrow::write_dataset(dplyr::group_by(v155, CHR), file.path(tmp_dbsnp, "v155"))

  # 1. Genuine mixed-build input: 12 GRCh37-only + 12 GRCh38-only coords -> critical warning
  mixed_tbl <- dplyr::tibble(
    CHR = rep("1", 24L),
    POS = c(v155$POS_37[1:12], v155$POS_38[13:24])
  )
  expect_warning(
    b_mix <- infer_build(mixed_tbl, dbsnp_path = tmp_dbsnp),
    regexp = "BOTH GRCh37 and GRCh38"
  )
  expect_true(b_mix %in% c("37", "38"))

  # 2. Pure GRCh37 input -> no warning, returns "37"
  pure_37 <- dplyr::tibble(CHR = rep("1", 20L), POS = v155$POS_37[1:20])
  expect_no_warning(b_37 <- infer_build(pure_37, dbsnp_path = tmp_dbsnp))
  expect_identical(b_37, "37")

  # 3. Pure GRCh38 input -> no warning, returns "38"
  pure_38 <- dplyr::tibble(CHR = rep("1", 20L), POS = v155$POS_38[1:20])
  expect_no_warning(b_38 <- infer_build(pure_38, dbsnp_path = tmp_dbsnp))
  expect_identical(b_38, "38")

  # 4. Shared POS_37 == POS_38 dataset -> no warning (b37_only == 0, b38_only == 0)
  tmp_shared <- withr::local_tempdir()
  v155_shared <- dplyr::mutate(v155, POS_38 = POS_37)
  arrow::write_dataset(dplyr::group_by(v155_shared, CHR), file.path(tmp_shared, "v155"))
  shared_tbl <- dplyr::tibble(CHR = rep("1", 20L), POS = v155_shared$POS_37[1:20])
  expect_no_warning(infer_build(shared_tbl, dbsnp_path = tmp_shared))
})
