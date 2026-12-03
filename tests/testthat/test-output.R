test_that("write_finished_tidyGWAS() round-trips hivestyle, parquet, and csv outputs", {
  syn_dbsnp <- make_synthetic_dbsnp()
  syn_tbl <- make_synthetic_sumstat("37")

  for (fmt in c("hivestyle", "parquet", "csv")) {
    out_dir <- file.path(withr::local_tempdir(), paste0("run_", fmt))
    res <- tidyGWAS(syn_tbl, dbsnp_path = syn_dbsnp, output_dir = out_dir, output_format = fmt)

    disk <- if (fmt == "hivestyle") {
      arrow::open_dataset(file.path(out_dir, "tidyGWAS_hivestyle")) |> dplyr::collect()
    } else if (fmt == "parquet") {
      arrow::read_parquet(file.path(out_dir, "tidyGWAS_cleaned.parquet"))
    } else {
      data.table::fread(file.path(out_dir, "tidyGWAS_cleaned.csv")) |> dplyr::as_tibble()
    }

    expect_identical(nrow(disk), nrow(res))
    expect_setequal(disk$RSID, res$RSID)
    expect_setequal(colnames(disk), colnames(res))
  }
})

test_that("setup_pipeline_paths() creates expected directory layout and rejects existing output_dir", {
  out_dir <- file.path(withr::local_tempdir(), "pipe")
  fp <- setup_pipeline_paths(out_dir)

  expect_true(dir.exists(fp$base))
  expect_true(dir.exists(file.path(fp$base, "pipeline_info")))
  expect_true(dir.exists(file.path(fp$base, "raw")))
  expect_error(setup_pipeline_paths(out_dir), "already exists")
})

test_that("write_finished_tidyGWAS() writes a readable empty hivestyle directory for 0-row outputs", {
  syn_dbsnp <- make_synthetic_dbsnp()
  no_match <- dplyr::mutate(make_synthetic_sumstat("37"), POS = POS + 777L)
  out_dir <- file.path(withr::local_tempdir(), "empty_hive")

  res <- suppressWarnings(
    tidyGWAS(no_match, dbsnp_path = syn_dbsnp, output_format = "hivestyle", output_dir = out_dir)
  )
  expect_identical(nrow(res), 0L)
  disk <- arrow::open_dataset(file.path(out_dir, "tidyGWAS_hivestyle")) |> dplyr::collect()
  expect_identical(nrow(disk), 0L)
  expect_identical(colnames(disk), colnames(res))
})

test_that("standardize_column_order() strips classes from classed numeric columns", {
  df <- dplyr::tibble(
    CHR = "1", POS_38 = 110000L, POS_37 = 100000L, RSID = "rs1000001",
    EffectAllele = "G", OtherAllele = "A",
    B = structure(0.05, class = "classed_double"),
    rowid = 1L, multi_allelic = FALSE, REF_37 = "A", REF_38 = "A"
  )
  out <- standardize_column_order(df)
  expect_false(is.object(out$B))
  expect_identical(out$B, 0.05)
})
