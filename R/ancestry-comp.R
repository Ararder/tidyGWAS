utils::globalVariables(c("ancestry", "est"))
#' Estimate ancestry composition from allele frequencies
#'
#'
#' This function implements the `bigsnpr::snp_ancestry_summary()`
#' written by Florian Prive.
#'
#' The function and reference data is based on
#' <https://doi.org/10.1093/bioinformatics/btac348>
#'
#' [ancestry_comp()] requires additional reference data. This data is
#' only available if you have downloaded the updated reference tidyGWAS data
#' The reference file `ancestry_data.parquet` is expected to exist in the
#' same dbSNP folder that is used with [tidyGWAS()]
#'
#' @param tbl a data.frame with atleast columns `RSID`, `EffectAllele`, `OtherAllele`, and `EAF`.
#' @param dbsnp_path filepath to the dbSNP reference data. Same path as for [tidyGWAS()]
#' @param min_cor minimum correlation between predicted and observed allele frequencies.
#' @param sum_to_one Force ancestry coefficients to sum to 1?
#'
#' @returns a tibble with columns `est` and `ancestry`
#' @export
#'
#' @examples \dontrun{
#' ancestry_comp(tbl, "path_to_data")
#'
#' }
ancestry_comp <- function(tbl, dbsnp_path, min_cor = 0.4, sum_to_one=TRUE) {
  # NOTE: this is almost a straight copy of the function from the bigsnpr package,
  # all credit to @privefl
  rlang::check_required(tbl)
  rlang::is_scalar_double(min_cor) || cli::cli_abort("`min_cor` must be a single numeric value.")
  rlang::is_scalar_logical(sum_to_one) || cli::cli_abort("`sum_to_one` must be a single logical value.")
  rlang::check_installed("quadprog")
  rlang::check_installed("Matrix")

  ref_data_path <- file.path(dbsnp_path, "ancestry_data.parquet")
  if(!file.exists(ref_data_path)) {
    cli::cli_abort("Reference data not found at {ref_data_path}. Please download it using `get_data(dbsnp_path)`")
  }

  # -------------------------------------------------------------------------
  data <- format_anc_comp_data(tbl, path = ref_data_path)

  projection <- data$projections
  correction <- data$correction
  freq <- data$gwas_freq
  X0 <- data$ref_freq
  if (length(freq) < 2L) {
    cli::cli_abort("Too few variants ({length(freq)}) matched ancestry reference data to estimate ancestry composition.")
  }
  if (is.na(stats::sd(freq)) || stats::sd(freq) == 0) {
    cli::cli_abort("Matched variant allele frequencies have zero variance; cannot estimate ancestry composition.")
  }
  cors <- stats::cor(X0, freq)
  if (all(is.na(cors))) {
    cli::cli_abort("Could not compute finite correlations with ancestry reference allele frequencies.")
  }
  if (mean(cors, na.rm = TRUE) < -0.2) {
    cli::cli_abort("Frequencies seem all reversed; switch reference allele?")
  }
  # project allele frequencies onto the PCA space
  X <- crossprod(projection, X0)
  y <- crossprod(projection, freq) * correction

  cp_X_pd <- Matrix::nearPD(crossprod(X), base.matrix = TRUE)
  if (!isTRUE(cp_X_pd$converged)) {
    cli::cli_abort("Could not find nearest positive definite matrix.")
  }

  # solve QP problem using https://stats.stackexchange.com/a/21566/135793
  res <- quadprog::solve.QP(
    Dmat = cp_X_pd$mat,
    dvec = crossprod(y, X),
    Amat = cbind(-1, diag(ncol(X))),
    bvec = c(-1, rep(0, ncol(X))),
    meq  = if (sum_to_one) 1 else 0
  )

  cor_pred <- drop(stats::cor(drop(X0 %*% res$solution), freq))
  if (!is.finite(cor_pred) || cor_pred < min_cor) {
    cli::cli_abort("Correlation between frequencies is too low: {cor_pred}, check matching between variants.")
  }
  if (cor_pred < 0.99) {
    cli::cli_alert_warning("The solution does not perfectly match the frequencies.")

  }



  dplyr::tibble(
    est = round(res$solution, 7),
    ancestry = colnames(X0),
    allele_freq_corr = drop(cors),
    cor_pred = cor_pred
  ) |>
    # dplyr::arrange(dplyr::desc(est))
    dplyr::mutate(
      # recode ancestry as in tutorial: https://privefl.github.io/bigsnpr/articles/ancestry.html
      ancestry = dplyr::case_when(
        ancestry %in% c("scandinavia", "united_kingdom", "ireland") ~ "europe_north_west",
        ancestry %in% c("europe_south_east", "europe_north_east") ~ "europe_east",
        .default = ancestry
      )
    ) |>
    dplyr::summarise(est = sum(est), .by = "ancestry") |>
    dplyr::arrange(dplyr::desc(est))


}




# -------------------------------------------------------------------------


format_anc_comp_data <- function(tbl, path) {
  check_columns(c("RSID", "EffectAllele", "OtherAllele", "EAF"), tbl)
  ref_ds <- arrow::open_dataset(path)
  n_ref <- nrow(ref_ds)
  pcs_names <- paste0("pc", seq_len(16L))
  correction <- c(
    1, 1, 1, 1.008, 1.021, 1.034, 1.052, 1.074, 1.099,
    1.123, 1.15, 1.195, 1.256, 1.321, 1.382, 1.443
  )
  freq_ref_names <- names(ref_ds)[4:24]

  snps <- data.table::data.table(
    RSID = as.character(tbl$RSID),
    EffectAllele = as.character(tbl$EffectAllele),
    OtherAllele = as.character(tbl$OtherAllele),
    EAF = as.double(tbl$EAF)
  )
  keep_non_na <- !is.na(snps[["RSID"]]) & !is.na(snps[["EffectAllele"]]) &
    !is.na(snps[["OtherAllele"]]) & !is.na(snps[["EAF"]])
  snps <- snps[keep_non_na]
  cli::cli_alert_info("dropped {nrow(tbl) - nrow(snps)} rows with missing values.")

  if (nrow(snps) == 0L) {
    cli::cli_alert_success(
      "Started with 0 variants in GWAS data and {n_ref} in reference data, found 0 matching variants."
    )
    cli::cli_alert_info("0 variants were reversed to match effect allele frequency, 0 were kept as is.")
    return(list(
      gwas_freq = numeric(),
      ref_freq = matrix(numeric(), nrow = 0L, ncol = length(freq_ref_names)),
      projections = matrix(numeric(), nrow = 0L, ncol = length(pcs_names)),
      correction = correction
    ))
  }

  ref_matched <- ref_ds |>
    dplyr::semi_join(arrow::arrow_table(RSID = snps[["RSID"]]), by = "RSID") |>
    dplyr::collect() |>
    data.table::as.data.table()

  if (nrow(ref_matched) == 0L) {
    n_direct <- 0L
    n_swapped <- 0L
    ref_rows <- integer()
    gwas_freq <- numeric()
  } else {
    ref_keys <- ref_matched[, c("RSID", "EffectAllele", "OtherAllele"), with = FALSE]
    ref_keys[["ref_row"]] <- seq_len(nrow(ref_keys))
    data.table::setnames(snps, c("EffectAllele", "OtherAllele"), c("EA_in", "OA_in"))
    j <- ref_keys[snps, on = "RSID", nomatch = NULL, allow.cartesian = TRUE]
    ref_ok <- !is.na(j[["EffectAllele"]]) & !is.na(j[["OtherAllele"]])
    direct <- ref_ok & j[["EA_in"]] == j[["EffectAllele"]] & j[["OA_in"]] == j[["OtherAllele"]]
    swapped <- ref_ok & j[["EA_in"]] == j[["OtherAllele"]] & j[["OA_in"]] == j[["EffectAllele"]]
    keep <- direct | swapped
    n_direct <- sum(direct)
    n_swapped <- sum(swapped)
    ref_rows <- j[["ref_row"]][keep]
    gwas_freq <- if (length(ref_rows) > 0L) {
      ifelse(direct[keep], j[["EAF"]][keep], 1 - j[["EAF"]][keep])
    } else {
      numeric()
    }
  }

  cli::cli_alert_success(
    "Started with {nrow(snps)} variants in GWAS data and {n_ref} in reference data, found {length(ref_rows)} matching variants."
  )
  cli::cli_alert_info(
    "{n_swapped} variants were reversed to match effect allele frequency, {n_direct} were kept as is."
  )

  list(
    gwas_freq = gwas_freq,
    ref_freq = as.matrix(ref_matched[ref_rows, freq_ref_names, with = FALSE]),
    projections = as.matrix(ref_matched[ref_rows, pcs_names, with = FALSE]),
    correction = correction
  )
}

