test_that("get_study_id_url() constructs exact GWAS Catalog FTP range folder paths", {
  expect_match(
    get_study_id_url("GCST000001"),
    "summary_statistics/+GCST00000001-GCST00001000/GCST000001$"
  )
  expect_match(
    get_study_id_url("GCST001000"),
    "summary_statistics/+GCST00000001-GCST00001000/GCST001000$"
  )
  expect_match(
    get_study_id_url("GCST90475332"),
    "summary_statistics/+GCST90475001-GCST90476000/GCST90475332$"
  )
})

test_that(".pick_sumstats() prefers harmonised files and falls back cleanly", {
  urls_with_harm <- c(
    "https://ftp.ebi.ac.uk/study/raw.tsv.gz",
    "https://ftp.ebi.ac.uk/study/raw.tsv.gz-meta.yaml",
    "https://ftp.ebi.ac.uk/study/harmonised/harm.h.tsv.gz",
    "https://ftp.ebi.ac.uk/study/harmonised/harm.h.tsv.gz-meta.yaml"
  )

  picked_h <- .pick_sumstats(urls_with_harm, harmonised = TRUE)
  expect_identical(picked_h$gwas, "https://ftp.ebi.ac.uk/study/harmonised/harm.h.tsv.gz")
  expect_identical(picked_h$yaml, "https://ftp.ebi.ac.uk/study/harmonised/harm.h.tsv.gz-meta.yaml")

  picked_raw <- .pick_sumstats(urls_with_harm, harmonised = FALSE)
  expect_identical(picked_raw$gwas, "https://ftp.ebi.ac.uk/study/raw.tsv.gz")

  urls_no_harm <- urls_with_harm[1:2]
  picked_fb <- .pick_sumstats(urls_no_harm, harmonised = TRUE)
  expect_identical(picked_fb$gwas, "https://ftp.ebi.ac.uk/study/raw.tsv.gz")

  expect_error(.pick_sumstats(character()), "No .tsv/.txt")
})

test_that("tidy_catalog_json() parses embedded association rows and converts NULL fields to NA", {
  mock_json <- list(
    `_embedded` = list(
      associations = list(
        list(
          variant_id = "rs1000001",
          base_pair_location = 100000L,
          effect_allele = "G",
          other_allele = "A",
          beta = 0.05,
          se = 0.01,
          p_value = 1e-6,
          odds_ratio = NULL
        ),
        list(
          variant_id = "rs1000002",
          base_pair_location = 200000L,
          effect_allele = "C",
          other_allele = "T",
          beta = -0.02,
          se = 0.01,
          p_value = 0.04,
          odds_ratio = NULL
        )
      )
    )
  )

  res <- tidy_catalog_json(mock_json)
  expect_identical(nrow(res), 2L)
  expect_identical(res$variant_id, c("rs1000001", "rs1000002"))
  expect_equal(res$beta, c(0.05, -0.02))
  expect_true(all(is.na(res$odds_ratio)))
})

test_that("from_gwas_catalog() live download", {
  skip("requires network access to EBI FTP")
  expect_no_error(from_gwas_catalog("GCST002222"))
  expect_no_error(from_gwas_catalog("GCST90013868"))
})
