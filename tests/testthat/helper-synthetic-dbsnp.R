# Reusable synthetic dbSNP155 + truth-table GWAS fixture helpers for fast,
# deterministic Tier 1 unit and contract tests.

make_synthetic_dbsnp <- function(
    dir = withr::local_tempdir(.local_envir = parent.frame()),
    include_eaf_dup = FALSE
) {
  v155 <- dplyr::tibble(
    POS_38 = c(
      60000L, 110000L, 210000L, 310000L,
      410000L, 510000L, 610000L, 15100000L, 1000000L
    ),
    POS_37 = c(
      50000L, 100000L, 200000L, 300000L,
      400000L, 500000L, 600000L, 15000000L, 990000L
    ),
    RSID = c(
      1L, 1000001L, 1000002L, 1000003L,
      1000004L, 1000005L, 1000006L, 2100001L, 2300001L
    ),
    REF_38 = c("A", "A", "C", "G", "A", "C", "T", "G", "C"),
    REF_37 = c("A", "A", "C", "G", "A", "C", "T", "G", "C"),
    ALT_38 = c("G", "G", "T", "A,T", "T", "A", "C", "C", "T"),
    ALT_37 = c("G", "G", "T", "A,T", "G", "A", "C", "C", "T"),
    # Include "X" so Arrow infers hive partition CHR as string (matching real dbSNP155)
    CHR = c("1", "1", "1", "1", "1", "1", "1", "21", "X")
  )
  arrow::write_dataset(
    dplyr::group_by(v155, CHR),
    file.path(dir, "v155")
  )

  # refsnp-merged: rs9999001 -> rs1000001
  merged_dir <- file.path(dir, "refsnp-merged")
  dir.create(merged_dir, recursive = TRUE, showWarnings = FALSE)
  arrow::write_parquet(
    dplyr::tibble(old_RSID = "rs9999001", RSID = "rs1000001"),
    file.path(merged_dir, "part-0.parquet")
  )

  # EAF_REF_1KG: EffectAllele = ALT_38, OtherAllele = REF_38 (matching real 1KG ref)
  # Note: rs1000006 (POS_38 = 610000) intentionally omitted to test NA EAF matching.
  eaf_eur <- dplyr::tibble(
    POS = c(110000, 210000, 310000, 410000, 510000, 15100000),
    OtherAllele = c("A", "C", "G", "A", "C", "G"),
    EffectAllele = c("G", "T", "A", "T", "A", "C"),
    EAF = c(0.25, 0.30, 0.15, 0.20, 0.40, 0.35),
    CHR = c("1", "1", "1", "1", "1", "21"),
    ancestry = "EUR"
  )
  if (isTRUE(include_eaf_dup)) {
    eaf_eur <- dplyr::bind_rows(eaf_eur, dplyr::slice(eaf_eur, 1L))
  }
  eaf_afr <- dplyr::mutate(
    eaf_eur,
    EAF = c(0.45, 0.10, 0.50, 0.30, 0.20, 0.60)[seq_len(dplyr::n())],
    ancestry = "AFR"
  )
  arrow::write_dataset(
    dplyr::group_by(dplyr::bind_rows(eaf_eur, eaf_afr), ancestry),
    file.path(dir, "EAF_REF_1KG")
  )

  # dbSNP157_indels (GRCh37 + GRCh38)
  # Include "X" so Arrow infers hive partition CHR as string (matching real dbSNP157_indels)
  indels_37 <- dplyr::tibble(
    CHR = c("1", "1", "21", "X"),
    POS = c(700000L, 800000L, 16000000L, 2000000L),
    RSID = c("rs3000001", "rs3000002", "rs3000003", "rs3000004"),
    ALT = c("AT", "C", "TGA", "GA"),
    REF = c("A", "CG", "T", "G")
  )
  indels_38 <- dplyr::tibble(
    CHR = c("1", "1", "21", "X"),
    POS = c(710000L, 810000L, 16100000L, 2010000L),
    RSID = c("rs3000001", "rs3000002", "rs3000003", "rs3000004"),
    ALT = c("AT", "C", "TGA", "GA"),
    REF = c("A", "CG", "T", "G")
  )
  arrow::write_dataset(
    dplyr::group_by(indels_37, CHR),
    file.path(dir, "dbSNP157_indels", "37")
  )
  arrow::write_dataset(
    dplyr::group_by(indels_38, CHR),
    file.path(dir, "dbSNP157_indels", "38")
  )

  dir
}

make_synthetic_sumstat <- function(build = c("37", "38")) {
  build <- rlang::arg_match(build)
  pos <- if (build == "37") {
    c(100000L, 200000L, 300000L, 500000L, 15000000L)
  } else {
    c(110000L, 210000L, 310000L, 510000L, 15100000L)
  }

  dplyr::tibble(
    CHR = c("1", "1", "1", "1", "21"),
    POS = pos,
    RSID = c("rs1000001", "rs1000002", "rs1000003", "rs1000005", "rs2100001"),
    # Mix of ALT-as-EffectAllele and REF-as-EffectAllele (like real GWAS)
    EffectAllele = c("G", "C", "A", "A", "G"),
    OtherAllele = c("A", "T", "G", "C", "C"),
    B = c(0.05, -0.04, 0.02, -0.01, 0.03),
    SE = c(0.01, 0.02, 0.01, 0.01, 0.015),
    P = c(5.7e-7, 0.0455, 0.0455, 0.3173, 0.0455),
    # True EAF of EffectAllele matching EUR in make_synthetic_dbsnp():
    # rs1000001 G(ALT)=0.25, rs1000002 C(REF)=0.70, rs1000003 A(ALT)=0.15,
    # rs1000005 A(ALT)=0.40, rs2100001 G(REF)=0.65
    EAF = c(0.25, 0.70, 0.15, 0.40, 0.65),
    N = c(50000L, 50000L, 50000L, 50000L, 50000L)
  )
}

make_synthetic_freq_file <- function(
    path = withr::local_tempfile(fileext = ".parquet", .local_envir = parent.frame())
) {
  df <- dplyr::tibble(
    RSID = c("rs1000001", "rs1000002", "rs1000003", "rs1000005", "rs2100001"),
    EffectAllele = c("G", "T", "A", "A", "C"),
    OtherAllele = c("A", "C", "G", "C", "G"),
    EAF = c(0.25, 0.30, 0.15, 0.40, 0.35)
  )
  arrow::write_parquet(df, path)
  path
}
