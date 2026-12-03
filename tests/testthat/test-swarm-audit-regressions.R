# Regression tests for verified bugs 1-13 from the swarm audit of be0679e

# -----------------------------------------------------------------------------
# Bugs #1 & #2: map_indels_dbsnp() cross-chrom check & no rowid multiplication
# -----------------------------------------------------------------------------

test_that("map_indels_dbsnp() enforces same-chromosome matching and never multiplies rowids", {
  syn_dbsnp <- make_synthetic_dbsnp()
  i37 <- dplyr::tibble(
    CHR = c("1", "1", "1", "1", "1", "X"),
    POS = c(1000L, 2000L, 2000L, 4000L, 4000L, 3000L),
    RSID = c("rs_chrmis", "rs_dup1", "rs_dup2", "rs_swap", "rs_swap", "rs_x"),
    ALT = c("AT", "AG", "AG", "CAA", "C", "GA"),
    REF = c("A", "A", "A", "C", "CAA", "G")
  )
  i38 <- dplyr::tibble(
    CHR = c("2", "1", "1", "1", "1", "X"),
    POS = c(1500L, 2500L, 2500L, 4500L, 4500L, 3500L),
    RSID = c("rs_chrmis", "rs_dup1", "rs_dup2", "rs_swap", "rs_swap", "rs_x"),
    ALT = c("AT", "AG", "AG", "CAA", "C", "GA"),
    REF = c("A", "A", "A", "C", "CAA", "G")
  )
  unlink(file.path(syn_dbsnp, "dbSNP157_indels"), recursive = TRUE)
  arrow::write_dataset(dplyr::group_by(i37, CHR), file.path(syn_dbsnp, "dbSNP157_indels", "37"))
  arrow::write_dataset(dplyr::group_by(i38, CHR), file.path(syn_dbsnp, "dbSNP157_indels", "38"))

  # by = "chr:pos": drops rs_chrmis (CHR 1 vs 2) and yields exactly 1 row each for dup & swapped-REF indels
  inp_cp <- dplyr::tibble(
    rowid = 1:3,
    CHR = c("1", "1", "1"),
    POS = c(1000L, 2000L, 4000L),
    EffectAllele = c("AT", "AG", "CAA"),
    OtherAllele = c("A", "A", "C")
  )
  res_cp <- map_indels_dbsnp(inp_cp, by = "chr:pos", dbsnp_path = syn_dbsnp)
  expect_identical(nrow(res_cp), 2L)
  expect_identical(sort(res_cp$rowid), c(2L, 3L))
  expect_identical(anyDuplicated(res_cp$rowid), 0L)
  expect_false("rs_chrmis" %in% res_cp$RSID)
  swap_row <- dplyr::filter(res_cp, rowid == 3L)
  expect_identical(swap_row$REF_37, swap_row$REF_38)

  # by = "rsid": also drops rs_chrmis and deduplicates rs_swap to 1 row
  inp_rs <- dplyr::tibble(
    rowid = 1:2,
    RSID = c("rs_chrmis", "rs_swap"),
    EffectAllele = c("AT", "CAA"),
    OtherAllele = c("A", "C")
  )
  res_rs <- map_indels_dbsnp(inp_rs, by = "rsid", dbsnp_path = syn_dbsnp)
  expect_identical(nrow(res_rs), 1L)
  expect_identical(res_rs$rowid, 2L)
  expect_identical(res_rs$REF_37, res_rs$REF_38)
})

# -----------------------------------------------------------------------------
# Bug #3: .datatable.aware <- TRUE compatibility with data.table inputs
# -----------------------------------------------------------------------------

test_that("exported and core helpers work cleanly on data.table inputs", {
  syn_dbsnp <- make_synthetic_dbsnp()

  dt_dup <- data.table::data.table(CHR = c("1", "1"), POS = c(100L, 100L))
  res_fd <- flag_duplicates(dt_dup, "chr_pos")
  expect_identical(res_fd$dup_chr_pos, c(TRUE, TRUE))

  dt_eaf <- data.table::as.data.table(
    make_synthetic_sumstat("38") |>
      dplyr::rename(POS_38 = POS) |>
      dplyr::select(-EAF)
  )
  res_rs <- repair_stats(dt_eaf, dbsnp_path = syn_dbsnp, impute_freq = "EUR")
  expect_equal(res_rs$EAF, c(0.25, 0.70, 0.15, 0.40, 0.65))

  dt_val <- data.table::data.table(rowid = 1:2, B = c(0.1, NA_real_))
  res_vs <- validate_sumstat(dt_val, filter_func = make_callback(withr::local_tempfile()), convert_p = 1e-300)
  expect_identical(nrow(res_vs), 1L)
  expect_identical(res_vs$rowid, 1L)

  dt_base <- data.table::as.data.table(make_synthetic_sumstat("37") |> dplyr::mutate(rowid = 1:5))
  res_na <- remove_rows_with_na(dt_base, columns = c("CHR", "POS"), filepath = withr::local_tempfile(fileext = ".parquet"))
  expect_identical(nrow(res_na), 5L)

  res_rd <- remove_duplicates(dt_base, filepath = withr::local_tempfile(fileext = ".parquet"))
  expect_identical(nrow(res_rd), 5L)

  res_ri <- repair_ids(dt_base, repair = "rsid", build = "37", dbsnp_path = syn_dbsnp)
  expect_identical(nrow(res_ri), 5L)
  expect_false(any(res_ri$no_dbsnp_entry))
})

# -----------------------------------------------------------------------------
# Bug #4: identify_removed_rows() preserves pre-existing rowids & flags dups
# -----------------------------------------------------------------------------

test_that("identify_removed_rows() preserves exact accounting on pre-existing rowids and flags duplicates", {
  syn_dbsnp <- make_synthetic_dbsnp()
  s1 <- make_synthetic_sumstat("37")
  s1$P[2L] <- -1

  out1 <- tidyGWAS(s1, dbsnp_path = syn_dbsnp, output_dir = file.path(withr::local_tempdir(), "r1"))
  expect_identical(sort(out1$rowid), c(1L, 3L, 4L, 5L))

  # Round-trip with gapped rowids (and custom shifted rowids) must not emit untracked warning
  s2 <- out1 |>
    dplyr::mutate(P = dplyr::if_else(rowid == 1L, -1, P)) |>
    dplyr::select(CHR, POS = POS_37, EffectAllele, OtherAllele, B, SE, P, EAF, N, rowid)

  msgs <- character()
  out2 <- withCallingHandlers(
    tidyGWAS(s2, dbsnp_path = syn_dbsnp, output_dir = file.path(withr::local_tempdir(), "r2")),
    message = \(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_identical(sort(out2$rowid), c(3L, 4L, 5L))
  expect_false(any(grepl("Could not track why some rows were removed", msgs, fixed = TRUE)))

  # Duplicate rowids in finished output must trigger danger alert
  fp_dup <- setup_pipeline_paths(file.path(withr::local_tempdir(), "dup_alert"), "raw", save_raw = FALSE)
  dup_msgs <- character()
  withCallingHandlers(
    identify_removed_rows(
      finished = dplyr::tibble(rowid = c(1L, 2L, 2L)),
      filepaths = fp_dup,
      start_ids = c(1L, 2L)
    ),
    message = \(m) {
      dup_msgs <<- c(dup_msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("Duplicate rowid", dup_msgs, fixed = TRUE)))
})

# -----------------------------------------------------------------------------
# Bug #5 & #12: repair_ids() multi-RSID tie-breaking & unliftable POS_38 = NA
# -----------------------------------------------------------------------------

test_that("repair_ids() selects allele-compatible dbSNP entry at multi-RSID positions", {
  syn_dbsnp <- make_synthetic_dbsnp()
  v155 <- arrow::open_dataset(file.path(syn_dbsnp, "v155")) |> dplyr::collect()
  v155 <- dplyr::bind_rows(
    v155,
    dplyr::tibble(
      POS_38 = 900000L, POS_37 = 890000L, RSID = 888001L,
      REF_38 = "A", REF_37 = "A", ALT_38 = "C", ALT_37 = "C", CHR = "1"
    ),
    dplyr::tibble(
      POS_38 = 900000L, POS_37 = 890000L, RSID = 888002L,
      REF_38 = "A", REF_37 = "A", ALT_38 = "G", ALT_37 = "G", CHR = "1"
    )
  )
  unlink(file.path(syn_dbsnp, "v155"), recursive = TRUE)
  arrow::write_dataset(dplyr::group_by(v155, CHR), file.path(syn_dbsnp, "v155"))

  inp <- dplyr::tibble(
    rowid = 1:2,
    CHR = c("1", "1"),
    POS = c(890000L, 890000L),
    EffectAllele = c("G", "C"),
    OtherAllele = c("A", "A")
  )

  res <- repair_ids(inp, repair = "rsid", build = "37", dbsnp_path = syn_dbsnp)
  expect_identical(nrow(res), 2L)
  expect_identical(res$rowid, 1:2)
  expect_identical(res$RSID, c("rs888002", "rs888001"))
  expect_false(any(res$incompat_alleles))
  expect_false(any(res$no_dbsnp_entry))
})

test_that("repair_ids() flags unliftable GRCh37-only variants (POS_38/REF_38 = NA) as no_dbsnp_entry", {
  syn_dbsnp <- make_synthetic_dbsnp()
  v155 <- arrow::open_dataset(file.path(syn_dbsnp, "v155")) |> dplyr::collect()
  v155 <- dplyr::bind_rows(
    v155,
    dplyr::tibble(
      POS_38 = NA_integer_, POS_37 = 1000L, RSID = 666001L,
      REF_38 = NA_character_, REF_37 = "A", ALT_38 = NA_character_, ALT_37 = "G", CHR = "1"
    ),
    dplyr::tibble(
      POS_38 = NA_integer_, POS_37 = 2000L, RSID = 666002L,
      REF_38 = NA_character_, REF_37 = "A", ALT_38 = NA_character_, ALT_37 = "G", CHR = "1"
    )
  )
  unlink(file.path(syn_dbsnp, "v155"), recursive = TRUE)
  arrow::write_dataset(dplyr::group_by(v155, CHR), file.path(syn_dbsnp, "v155"))

  inp <- dplyr::tibble(
    CHR = c("1", "1"),
    POS = c(1000L, 2000L),
    EffectAllele = c("G", "G"),
    OtherAllele = c("A", "A"),
    B = c(0.1, 0.2),
    SE = c(0.01, 0.01),
    P = c(0.01, 0.02)
  )

  out_dir <- file.path(withr::local_tempdir(), "unliftable")
  res <- tidyGWAS(inp, dbsnp_path = syn_dbsnp, build = "37", output_dir = out_dir)
  expect_identical(nrow(res), 0L)
  expect_valid_tidygwas_output(res, out_dir = out_dir, input_nrow = 2L)
})

# -----------------------------------------------------------------------------
# Bugs #6 & #7: parse_input() fread() ... forwarding, delim, missing/dup errors
# -----------------------------------------------------------------------------

test_that("parse_input() forwards fread() ... args, handles superseded delim, and aborts cleanly on errors", {
  tf <- withr::local_tempfile(fileext = ".tsv")
  writeLines(
    c(
      "CHR\tPOS\tEffectAllele\tOtherAllele\tB\tSE\tP",
      "1\t100000\tG\tA\t0.05\t0.01\t."
    ),
    tf
  )

  p_na <- parse_input(tf, na.strings = c("NA", "."))
  expect_true(is.na(p_na$tbl$P[1L]))
  expect_identical(unname(p_na$md5), unname(tools::md5sum(tf)))

  p_delim <- parse_input(tf, delim = "\t")
  expect_identical(nrow(p_delim$tbl), 1L)

  expect_error(
    parse_input(file.path(withr::local_tempdir(), "does_not_exist.tsv")),
    regexp = "existing local file"
  )

  dup_hdr <- withr::local_tempfile(fileext = ".tsv")
  writeLines(
    c(
      "CHR\tPOS\tEffectAllele\tOtherAllele\tP\tP",
      "1\t100000\tG\tA\t0.01\t0.02"
    ),
    dup_hdr
  )
  expect_error(
    parse_input(dup_hdr),
    regexp = "duplicate column name"
  )
})

# -----------------------------------------------------------------------------
# Bug #8: process_rsid_track() respects explicit build = "38" & infers without_rsid
# -----------------------------------------------------------------------------

test_that("process_rsid_track() respects explicit build = '38' and infers build for without_rsid", {
  syn_dbsnp <- make_synthetic_dbsnp()
  v155 <- arrow::open_dataset(file.path(syn_dbsnp, "v155")) |> dplyr::collect()
  v155 <- dplyr::bind_rows(
    v155,
    dplyr::tibble(
      POS_38 = 950000L, POS_37 = 940000L, RSID = 777001L,
      REF_38 = "A", REF_37 = "T", ALT_38 = "G", ALT_37 = "C", CHR = "1"
    )
  )
  unlink(file.path(syn_dbsnp, "v155"), recursive = TRUE)
  arrow::write_dataset(dplyr::group_by(v155, CHR), file.path(syn_dbsnp, "v155"))

  inp <- dplyr::tibble(
    RSID = "rs777001",
    EffectAllele = "G",
    OtherAllele = "A",
    B = 0.1,
    SE = 0.01,
    P = 1e-5
  )

  out_dir <- file.path(withr::local_tempdir(), "rsid_b38")
  res <- tidyGWAS(inp, dbsnp_path = syn_dbsnp, build = "38", default_build = "37", output_dir = out_dir)
  expect_identical(nrow(res), 1L)
  expect_identical(res$EffectAllele, "G")
  expect_identical(res$OtherAllele, "A")
  expect_identical(yaml::read_yaml(file.path(out_dir, "metadata.yaml"))$inferred_build, "38")

  # All-CHR:POS RSID-only GRCh38 input with build = "NA" infers "38" in metadata
  b38_chrpos_rsid <- make_synthetic_sumstat("38") |>
    dplyr::mutate(RSID = paste0(CHR, ":", POS)) |>
    dplyr::select(-CHR, -POS)
  out_wr <- file.path(withr::local_tempdir(), "without_rsid_b38")
  res_wr <- tidyGWAS(b38_chrpos_rsid, dbsnp_path = syn_dbsnp, default_build = "37", output_dir = out_wr)
  expect_identical(nrow(res_wr), 5L)
  expect_identical(yaml::read_yaml(file.path(out_wr, "metadata.yaml"))$inferred_build, "38")
})

# -----------------------------------------------------------------------------
# Bug #9: beta_from_z_eaf_n() & se_from_z_eaf_n() domain guards on EAF in {0,1}
# -----------------------------------------------------------------------------

test_that("repair_stats() returns NA_real_ rather than Inf/NaN on monomorphic EAF", {
  expect_true(is.na(beta_from_z_eaf_n(3.5, 1.0, 50000L)))
  expect_true(is.na(beta_from_z_eaf_n(3.5, 0.0, 50000L)))
  expect_true(is.na(se_from_z_eaf_n(3.5, 1.0, 50000L)))
  expect_true(is.na(se_from_z_eaf_n(3.5, 0.0, 50000L)))

  r_mono <- repair_stats(
    dplyr::tibble(
      CHR = "1", POS_38 = 119883302L, EffectAllele = "A", OtherAllele = "G",
      Z = 3.5, N = 50000L
    ),
    dbsnp_path = dbsnp_path,
    impute_freq = "EAS"
  )
  expect_true(is.na(r_mono$B) && !is.infinite(r_mono$B) && !is.nan(r_mono$B))
  expect_true(is.na(r_mono$SE) && !is.infinite(r_mono$SE) && !is.nan(r_mono$SE))
})

# -----------------------------------------------------------------------------
# Bugs #10 & #11: BOLT-LMM & SAIGE format templates + SAIGE signature guard
# -----------------------------------------------------------------------------

test_that("guess_names() maps BOLT-LMM BP (not GENPOS) and guards SAIGE Allele2 orientation", {
  bolt <- dplyr::tibble(
    SNP = "rs1000001", CHR = "1", BP = 100000L, GENPOS = 0.45,
    ALLELE1 = "G", ALLELE0 = "A", A1FREQ = 0.25,
    BETA = 0.05, SE = 0.01, P_BOLT_LMM = 1e-6
  )
  g_bolt <- guess_names(bolt)
  expect_identical(g_bolt$POS, 100000L)
  expect_identical(g_bolt$EffectAllele, "G")
  expect_identical(g_bolt$OtherAllele, "A")

  # Positive SAIGE test: SAIGE signature columns present -> Allele2 = EffectAllele
  saige <- dplyr::tibble(
    CHR = "1", POS = 100000L, SNPID = "rs1000001",
    Allele1 = "A", Allele2 = "G", AC_Allele2 = 1000, AF_Allele2 = 0.25,
    imputationInfo = 0.99, N = 50000L, BETA = 0.05, SE = 0.01, p.value = 1e-6
  )
  g_saige <- guess_names(saige)
  expect_identical(g_saige$EffectAllele, "G")
  expect_identical(g_saige$OtherAllele, "A")
  expect_identical(g_saige$EAF, 0.25)
  expect_identical(g_saige$INFO, 0.99)

  # Negative SAIGE guard test: generic Allele1/Allele2 without SAIGE signatures must NOT invert alleles
  generic_a1a2 <- dplyr::tibble(
    CHR = "1", POS = 100000L, SNPID = "rs1000001",
    Allele1 = "G", Allele2 = "A", N = 50000L, BETA = 0.05, SE = 0.01, p.value = 1e-6
  )
  g_gen <- guess_names(generic_a1a2)
  expect_identical(g_gen$EffectAllele, "G")
  expect_identical(g_gen$OtherAllele, "A")
})

# -----------------------------------------------------------------------------
# Bug #13: validate_indel_alleles() rejects garbage/equal alleles, preserves I2/D
# -----------------------------------------------------------------------------

test_that("detect_indels() validates indel alleles while preserving ACGT and PGC I2/I7/D indels", {
  syn_dbsnp <- make_synthetic_dbsnp()
  inp <- dplyr::tibble(
    CHR = rep("1", 7L),
    POS = c(700000L, 700010L, 700020L, 700030L, 700040L, 700050L, 700060L),
    EffectAllele = c("AT", "I2", "I7", "<DEL>", "A,G", "AT", "#NA"),
    OtherAllele = c("A", "D", "D", "A", "T", "AT", "A"),
    B = rep(0.03, 7L),
    SE = rep(0.01, 7L),
    P = rep(0.01, 7L)
  )

  out_dir <- file.path(withr::local_tempdir(), "indel_val")
  res <- tidyGWAS(inp, dbsnp_path = syn_dbsnp, build = "37", indel_strategy = "keep", output_dir = out_dir)
  expect_valid_tidygwas_output(res, out_dir = out_dir, input_nrow = 7L)
  expect_identical(nrow(res), 3L)
  expect_identical(sort(res$rowid), c(1L, 2L, 3L))
  expect_identical(res$EffectAllele[order(res$rowid)], c("AT", "I2", "I7"))
  expect_identical(res$OtherAllele[order(res$rowid)], c("A", "D", "D"))
})

# -----------------------------------------------------------------------------
# Follow-up Patch Items (1), (2), (4), (5), (6): #21, #22, #25, #31, #32, #33
# -----------------------------------------------------------------------------

test_that("guess_names() warns on fallback dictionary REF/ALT mapping but not on FINNGEN template", {
  # Fallback dictionary mapping of uppercase REF/ALT triggers ambiguous orientation warning
  vcf_like <- dplyr::tibble(
    CHR = "1", POS = 100000L, REF = "A", ALT = "G",
    AF = 0.25, BETA = 0.05, SE = 0.01, P = 1e-6
  )
  expect_warning(
    g_vcf <- guess_names(vcf_like),
    regexp = "ambiguous allele column.*column_names"
  )
  expect_identical(g_vcf$EffectAllele, "A")
  expect_identical(g_vcf$OtherAllele, "G")

  # Matched FINNGEN template (lowercase ref/alt) must NOT emit the ambiguous REF/ALT warning
  finngen <- dplyr::tibble(
    `#chrom` = "1", pos = 100000L, rsids = "rs1000001",
    alt = "G", ref = "A", af_alt = 0.25,
    pval = 1e-6, beta = 0.05, sebeta = 0.01
  )
  expect_no_warning(g_fg <- guess_names(finngen))
  expect_identical(g_fg$EffectAllele, "G")
  expect_identical(g_fg$OtherAllele, "A")
})

test_that("repair_stats() sets monomorphic imputed EAF (<=0 or >=1) to NA while flag_discrep_freq keeps 0/1", {
  # Bundled EAF_REF_1KG has EAS EAF = 1.0 at CHR=1, POS_38=119883302
  inp_mono <- dplyr::tibble(
    CHR = "1", POS_38 = 119883302L, EffectAllele = "A", OtherAllele = "G",
    Z = 3.5, N = 50000L
  )
  r_mono <- repair_stats(inp_mono, dbsnp_path = dbsnp_path, impute_freq = "EAS")
  expect_identical(nrow(r_mono), 1L)
  expect_true(is.na(r_mono$EAF))
  expect_true(is.na(r_mono$B))
  expect_true(is.na(r_mono$SE))

  # Custom impute_freq_file with EAF = 0, 1, and 0.25 sets only 0 and 1 to NA
  freq_path <- withr::local_tempfile(fileext = ".parquet")
  arrow::write_parquet(
    dplyr::tibble(
      RSID = c("rs1000001", "rs1000002", "rs1000003"),
      EffectAllele = c("G", "T", "A"),
      OtherAllele = c("A", "C", "G"),
      EAF = c(0.0, 1.0, 0.25)
    ),
    freq_path
  )
  inp_ff <- dplyr::tibble(
    RSID = c("rs1000001", "rs1000002", "rs1000003"),
    EffectAllele = c("G", "T", "A"),
    OtherAllele = c("A", "C", "G")
  )
  r_ff <- repair_stats(inp_ff, dbsnp_path = dbsnp_path, impute_freq_file = freq_path)
  expect_identical(nrow(r_ff), 3L)
  expect_true(is.na(r_ff$EAF[1L]))
  expect_true(is.na(r_ff$EAF[2L]))
  expect_equal(r_ff$EAF[3L], 0.25)

  # add_freq_diff_flag() still uses exact 0/1 reference EAF to flag discrepancies
  inp_flag <- dplyr::tibble(
    CHR = "1", POS_38 = 119883302L, EffectAllele = "A", OtherAllele = "G",
    EAF = 0.50
  )
  r_flag <- add_freq_diff_flag(inp_flag, flag_discrep_freq = "EAS", dbsnp_path = dbsnp_path)
  expect_identical(r_flag$discrep_freq, TRUE)
})

test_that("repair_stats() warns when imputed P from large |Z| underflows to 0 without altering P", {
  inp_big_z <- dplyr::tibble(
    CHR = "1", POS = 100L, EffectAllele = "G", OtherAllele = "A",
    B = 1.0, SE = 0.02
  )
  expect_warning(
    res_big <- repair_stats(inp_big_z),
    regexp = "underflowed to 0"
  )
  expect_identical(res_big$P, 0)

  inp_ok_z <- dplyr::tibble(
    CHR = "1", POS = 100L, EffectAllele = "G", OtherAllele = "A",
    B = 0.03, SE = 0.01
  )
  expect_no_warning(res_ok <- repair_stats(inp_ok_z))
  expect_gt(res_ok$P, 0)
})

test_that("ancestry_comp() sorts after summing recoded ancestries, validates columns, and allows cartesian ref joins", {
  ref_anc <- arrow::read_parquet(file.path(dbsnp_path, "ancestry_data.parquet"))
  mix_eaf <- 0.27 * ref_anc$europe_south_east + 0.27 * ref_anc$europe_north_east + 0.46 * ref_anc$japan
  anc_in <- dplyr::tibble(
    RSID = ref_anc$RSID,
    EffectAllele = ref_anc$EffectAllele,
    OtherAllele = ref_anc$OtherAllele,
    EAF = mix_eaf
  )

  anc_out <- ancestry_comp(anc_in, dbsnp_path)
  expect_identical(anc_out$ancestry[1L], "europe_east")
  expect_gt(anc_out$est[1L], anc_out$est[2L])

  # Missing required column aborts cleanly naming the missing column
  expect_error(
    ancestry_comp(dplyr::select(anc_in, -EAF), dbsnp_path),
    regexp = "EAF"
  )

  # Duplicate RSIDs in reference + input do not trigger data.table Cartesian error
  tmp_dir <- withr::local_tempdir()
  dup_ref <- dplyr::bind_rows(dplyr::slice_head(ref_anc, n = 500L), dplyr::slice_head(ref_anc, n = 10L))
  arrow::write_parquet(dup_ref, file.path(tmp_dir, "ancestry_data.parquet"))
  dup_in <- dplyr::bind_rows(dplyr::slice_head(anc_in, n = 500L), dplyr::slice_head(anc_in, n = 500L))
  res_cart <- ancestry_comp(dup_in, tmp_dir)
  expect_s3_class(res_cart, "tbl_df")
})

test_that("rewrite regressions #25, #31, #32, #33 are fixed cleanly", {
  syn_dbsnp <- make_synthetic_dbsnp()

  # #25: match_alleles_to_dbsnp() never returns NA incompat_alleles on half-NA alleles
  m_na <- match_alleles_to_dbsnp(
    ea = c(NA_character_, "G"),
    oa = c("G", NA_character_),
    ref = c("A", "A"),
    alt = c("G", "G"),
    no_entry = c(FALSE, FALSE)
  )
  expect_identical(m_na$incompat_alleles, c(TRUE, TRUE))
  expect_identical(m_na$strand_flipped, c(FALSE, FALSE))

  # #31: match_eaf_ref() handles integer CHR, int64 POS, missing columns, and NA ref EAF
  eaf_dir <- file.path(syn_dbsnp, "EAF_REF_1KG")
  eaf_df <- arrow::open_dataset(eaf_dir) |> dplyr::collect()
  unlink(eaf_dir, recursive = TRUE)
  eaf_tbl <- arrow::arrow_table(
    POS = arrow::Array$create(as.integer(eaf_df$POS))$cast(arrow::int64()),
    OtherAllele = eaf_df$OtherAllele,
    EffectAllele = eaf_df$EffectAllele,
    EAF = eaf_df$EAF,
    CHR = eaf_df$CHR,
    ancestry = eaf_df$ancestry
  )
  arrow::write_dataset(eaf_tbl, eaf_dir, partitioning = "ancestry")

  syn_38_int <- make_synthetic_sumstat("38") |>
    dplyr::rename(POS_38 = POS) |>
    dplyr::mutate(CHR = as.integer(CHR)) |>
    dplyr::select(-EAF)
  expect_equal(match_eaf_ref(syn_38_int, dbsnp_path = syn_dbsnp, pop = "EUR"), c(0.25, 0.70, 0.15, 0.40, 0.65))
  expect_error(match_eaf_ref(dplyr::select(syn_38_int, -POS_38), dbsnp_path = syn_dbsnp, pop = "EUR"), regexp = "POS_38")

  # #32: map_to_dbsnp(build = "NA", cols = ...) works when cols omits RSID
  m_cols <- map_to_dbsnp(
    dplyr::tibble(RSID = "rs1000001"),
    dbsnp_path = syn_dbsnp,
    build = "NA",
    cols = c("CHR", "POS_38")
  )
  expect_identical(nrow(m_cols), 1L)
  expect_named(m_cols, c("CHR", "POS_38"))
  expect_identical(m_cols$POS_38, 110000L)

  # #33: guess_names() does not emit 'extra column(s)' warning for already-valid tidyGWAS columns
  df_std <- dplyr::tibble(
    MarkerName = "rs1000001", Allele1 = "G", Allele2 = "A",
    Effect = 0.05, SE = 0.01, P = 1e-5, INFO = 0.99
  )
  msgs <- character()
  withCallingHandlers(
    guess_names(df_std),
    message = \(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_false(any(grepl("extra column\\(s\\)", msgs)))
})
