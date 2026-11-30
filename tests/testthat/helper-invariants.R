# Shared output-invariant assertions for tidyGWAS Tier 1 tests.

expect_valid_tidygwas_output <- function(
    res,
    out_dir = NULL,
    input_nrow = NULL,
    reference_schema = NULL
) {
  testthat::expect_s3_class(res, "tbl_df")

  core_types <- c(
    CHR = "character",
    POS_38 = "integer",
    POS_37 = "integer",
    RSID = "character",
    EffectAllele = "character",
    OtherAllele = "character",
    rowid = "integer",
    multi_allelic = "logical",
    indel = "logical",
    REF_37 = "character",
    REF_38 = "character"
  )
  testthat::expect_true(all(names(core_types) %in% colnames(res)))
  for (col in names(core_types)) {
    testthat::expect_type(res[[col]], core_types[[col]])
  }

  if (!is.null(reference_schema)) {
    testthat::expect_identical(colnames(res), colnames(reference_schema))
    testthat::expect_identical(
      vapply(res, typeof, character(1L)),
      vapply(reference_schema, typeof, character(1L))
    )
  }

  if (nrow(res) > 0L) {
    testthat::expect_true(all(res$EffectAllele != res$OtherAllele))
    if ("SE" %in% colnames(res)) {
      testthat::expect_true(all(is.na(res$SE) | (is.finite(res$SE) & res$SE > 0)))
    }
    if ("B" %in% colnames(res)) {
      testthat::expect_true(all(is.na(res$B) | is.finite(res$B)))
    }
    if ("P" %in% colnames(res)) {
      testthat::expect_true(all(is.na(res$P) | (is.finite(res$P) & res$P >= 0 & res$P <= 1)))
    }
    if ("EAF" %in% colnames(res)) {
      testthat::expect_true(all(is.na(res$EAF) | (is.finite(res$EAF) & res$EAF >= 0 & res$EAF <= 1)))
    }
    if ("N" %in% colnames(res)) {
      testthat::expect_true(all(is.na(res$N) | res$N > 0L))
    }
  }

  if (!is.null(out_dir)) {
    hive_dir <- file.path(out_dir, "tidyGWAS_hivestyle")
    testthat::expect_true(dir.exists(hive_dir))
    disk_ds <- if (nrow(res) > 0L && all(is.na(res$CHR))) {
      arrow::open_dataset(hive_dir, partitioning = arrow::hive_partition(CHR = arrow::utf8()))
    } else {
      arrow::open_dataset(hive_dir)
    }
    disk_df <- dplyr::collect(disk_ds)
    testthat::expect_identical(nrow(disk_df), nrow(res))
    testthat::expect_setequal(colnames(disk_df), colnames(res))

    if (!is.null(input_nrow)) {
      rem_files <- list.files(
        file.path(out_dir, "pipeline_info"),
        pattern = "^removed_.*\\.parquet$",
        full.names = TRUE
      )
      rem_ids <- if (length(rem_files) == 0L) {
        integer()
      } else {
        unique(unlist(lapply(rem_files, \(f) arrow::read_parquet(f, col_select = "rowid")$rowid)))
      }
      accounted <- sort(unique(c(res$rowid, rem_ids)))
      testthat::expect_identical(accounted, seq_len(input_nrow))
    }
  }

  invisible(res)
}
