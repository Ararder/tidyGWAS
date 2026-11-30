test_that("ancestry_comp() estimates valid ancestry proportions summing to 1 on test_sumstat", {
  res <- ancestry_comp(test_sumstat, dbsnp_path = dbsnp_path)

  expect_s3_class(res, "tbl_df")
  expect_named(res, c("ancestry", "est"))
  expect_true(all(res$est >= 0))
  expect_equal(sum(res$est), 1, tolerance = 1e-4)
  # test_sumstat is predominantly European
  expect_true(res$ancestry[1L] == "europe_north_west")
  expect_gt(res$est[1L], 0.5)
})

test_that("ancestry_comp() validates arguments and missing reference file", {
  empty_dir <- withr::local_tempdir()
  expect_error(
    ancestry_comp(test_sumstat, dbsnp_path = empty_dir),
    "Reference data not found"
  )
  expect_error(
    ancestry_comp(test_sumstat, dbsnp_path = dbsnp_path, min_cor = "high"),
    "min_cor"
  )
  expect_error(
    ancestry_comp(test_sumstat, dbsnp_path = dbsnp_path, sum_to_one = "yes"),
    "sum_to_one"
  )
})

test_that("ancestry_comp() aborts clearly when fewer than 2 variants match reference or EAF has zero variance", {
  empty_tbl <- dplyr::slice(test_sumstat, 0L)
  expect_error(
    ancestry_comp(empty_tbl, dbsnp_path = dbsnp_path),
    regexp = "Too few variants"
  )

  const_eaf <- dplyr::mutate(test_sumstat, EAF = 0.25)
  expect_error(
    ancestry_comp(const_eaf, dbsnp_path = dbsnp_path),
    regexp = "zero variance"
  )
})
