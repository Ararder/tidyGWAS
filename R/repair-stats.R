utils::globalVariables(c("MAF", "discrep_freq", "base_EAF"))
#' Repair statistics column in a GWAS summary statistics tibble
#'
#' `repair_stats()` is a collection of functions that can be used to
#' infer missing columns in GWAS summary statistics. The functions are based on
#' functionality found online.
#' @inheritParams tidyGWAS
#'
#' @return a tibble
#' @export
#'
#' @examples \dontrun{
#' updated <- repair_stats(my_gwas)
#' }
repair_stats <- function(tbl, dbsnp_path, impute_freq = c("None", "EUR", "AMR", "AFR", "SAS", "EAS"), impute_freq_file = NULL, impute_n=FALSE) {

  start_cols <- colnames(tbl)
  impute_freq <- rlang::arg_match(impute_freq)

  # check if allele frequency should be repaired
  repair_eaf <- impute_freq != "None" || !is.null(impute_freq_file)
  if (repair_eaf && "EAF" %in% colnames(tbl)) {
    cli::cli_warn(
      "Skipping allele frequency imputation because {.field EAF} is already present in the input."
    )
  } else if (repair_eaf && nrow(tbl) == 0L) {
    tbl <- dplyr::mutate(tbl, EAF = double())
    cli::cli_alert_success("Was able to add allele frequency for 0 / 0 SNPs")
  } else if (repair_eaf) {
    if (impute_freq != "None" && is.null(impute_freq_file)) {
      cli::cli_alert_info("Imputing allele frequency using 1000G data, using population: {impute_freq}")
      df_eaf <- arrow::open_dataset(paste0(dbsnp_path, "/EAF_REF_1KG")) |>
        dplyr::filter(.data[["ancestry"]] == impute_freq) |>
        dplyr::select(CHR, POS_38 = POS, EffectAllele, OtherAllele, EAF) |>
        dplyr::collect()
      join_id <- c("CHR", "POS_38")
    } else {
      cli::cli_alert_info("Imputing allele frequency using custom frequency file")
      df_eaf <- arrow::read_parquet(impute_freq_file)
      stopifnot(all(c("RSID", "EffectAllele", "OtherAllele", "EAF") %in% colnames(df_eaf)))
      df_eaf <- dplyr::select(df_eaf, RSID, EffectAllele, OtherAllele, EAF)
      join_id <- "RSID"
    }

    join_cols <- c(join_id, "EffectAllele", "OtherAllele")
    df_eaf <- dplyr::distinct(df_eaf, dplyr::pick(dplyr::all_of(join_cols)), .keep_all = TRUE)
    key_tbl <- dplyr::distinct(tbl, dplyr::pick(dplyr::all_of(join_cols)))

    tbl1 <- dplyr::inner_join(key_tbl, df_eaf, by = join_cols) |>
      dplyr::select(dplyr::all_of(c(join_cols, "EAF")))

    swapped_by <- c(join_id, "EffectAllele" = "OtherAllele", "OtherAllele" = "EffectAllele")
    tbl2 <- dplyr::inner_join(key_tbl, df_eaf, by = swapped_by) |>
      dplyr::mutate(EAF = 1 - EAF) |>
      dplyr::select(dplyr::all_of(c(join_cols, "EAF")))

    final_eaf <- dplyr::bind_rows(tbl1, tbl2) |>
      dplyr::distinct(dplyr::pick(dplyr::all_of(join_cols)), .keep_all = TRUE)

    tbl <- dplyr::left_join(tbl, final_eaf, by = join_cols, relationship = "many-to-one")
    n_matched <- sum(!is.na(tbl$EAF))
    cli::cli_alert_success("Was able to add allele frequency for {n_matched} / {nrow(tbl)} SNPs")
  }
  if(impute_n & !"N" %in% colnames(tbl) & all(c("EAF", "SE") %in% colnames(tbl))) {
    cli::cli_alert_info("N missing: Calculating N using the formula:  N = 4/( (2 * MAF * (1-MAF)) * SE^2)")
    tbl <- impute_N(tbl)
  }

  if(all(c("B", "SE") %in% colnames(tbl)) & !"Z" %in% colnames(tbl)) {
    cli::cli_alert_info("Z missing: Calculating Z using the formula:  Z = B / SE")
    tbl <- dplyr::mutate(tbl, Z = B / SE)
  }

  if(all(c("B", "P") %in% colnames(tbl)) & !"Z" %in% colnames(tbl)) {
    cli::cli_alert_info("Found B and P but not Z. Imputing Z using:
                        sign(beta) * sqrt(stats::qchisq(pvalue,1,lower=FALSE))")
    tbl <- dplyr::mutate(tbl, Z = z_from_p_b(P, B))
  }

  if(all(c("B", "Z") %in% colnames(tbl)) & !"SE" %in% colnames(tbl)) {
    cli::cli_alert_info("Found B and Z but not SE. Calculating SE using:
                        B / Z = SE")
    tbl <- dplyr::mutate(
      tbl,
      SE = dplyr::if_else(!is.finite(Z) | Z == 0 | B == 0, NA_real_, abs(B / Z))
    )
  }


  if(all(c("Z", "N", "EAF") %in% colnames(tbl)) & all(!c("B", "SE") %in% colnames(tbl))) {
    cli::cli_alert_info("{.strong Imputing B and SE, using Z, EAF and N }. The B and SE will correspond to a standardized scale, which might not always be the same scale that the original betas was on.")
    # check variable N
    if(length(unique(tbl$N)) == 1) cli::cli_alert_danger("Attempting to repair B and SE from Z,EAF and N. However, N does not not vary across SNPs, indicating it's the study-wide N and not SNP-wise N. This will introduce issues with the conversion")
    tbl <- dplyr::mutate(tbl,
                         B = beta_from_z_eaf_n(Z,EAF,N),
                         SE = se_from_z_eaf_n(Z,EAF,N)
    )
  }
  if("Z" %in% colnames(tbl) & !"P" %in% colnames(tbl)){
    cli::cli_alert("Imputing P based on Z")
    tbl <- dplyr::mutate(tbl,P = stats::pnorm(-abs(tbl$Z)) *2)

  }



  # end message -------------------------------------------------------------

  end_cols <- colnames(tbl)
  new_cols <- end_cols[!end_cols %in% start_cols]
  if(length(new_cols) > 0) {
    cli::cli_h3("Finished repair_stats: ")
    cli::cli_alert_info("Added {length(new_cols)} new columns: {new_cols}")

  }


  # finished - return tibble ---------------------------------------------------
  tbl

}


beta_from_z_eaf_n <- function(Z, EAF, N) {
  # ref https://www.biostars.org/p/319584/
  # and https://www.nature.com/articles/ng.3538
  Z / sqrt((2*EAF*(1 - EAF)) * (N + (Z^2)))
}

se_from_z_eaf_n <- function(Z, EAF, N) {
  # ref https://www.biostars.org/p/319584/
  # https://www.nature.com/articles/ng.3538
  1/sqrt((2*EAF)*(1-(EAF))*(N+(Z^2)))
}

z_from_p_b <- function(pvalue, beta) {
  sign(beta) * sqrt(stats::qchisq(pvalue,1,lower=FALSE))
}

impute_N <- function(tbl) {
  # source: https://github.com/GenomicSEM/GenomicSEM/wiki/2.1-Calculating-Sum-of-Effective-Sample-Size-and-Preparing-GWAS-Summary-Statistics
  columns <- colnames(tbl)
  stopifnot("EAF" %in% columns)
  stopifnot("SE" %in% columns)

  maf <- dplyr::if_else(tbl$EAF > 0.5, 1 - tbl$EAF, tbl$EAF)
  n_raw <- 4 / ((2 * maf * (1 - maf)) * tbl$SE^2)
  overflow <- !is.na(n_raw) & (!is.finite(n_raw) | n_raw > .Machine$integer.max)
  if (any(overflow)) {
    cli::cli_warn(
      "{sum(overflow)} variant(s) had imputed N exceeding 32-bit integer range and were set to NA."
    )
    n_raw[overflow] <- NA_real_
  }

  dplyr::mutate(tbl, N = as.integer(n_raw))
}

read_freq_ref <- function(flag_discrep_freq, dbsnp_path) {
  arrow::open_dataset(paste0(dbsnp_path, "/EAF_REF_1KG")) |>
    dplyr::filter(.data[["ancestry"]] == flag_discrep_freq) |>
    dplyr::select(CHR, POS_38 = POS, EffectAllele, OtherAllele, EAF) |>
    dplyr::collect()
}

add_freq_diff_flag <- function(main, flag_discrep_freq, dbsnp_path) {
  if (nrow(main) == 0L) {
    main <- dplyr::mutate(main, discrep_freq = logical())
    cli::cli_alert_info("Using allele frequencies from: {flag_discrep_freq}")
    cli::cli_alert_success("Matched 0/0 variants with reference data allele frequency.")
    cli::cli_alert_info("0% (0) variants with absolute allele frequency difference of >= 20%")
    return(main)
  }

  df_eaf <- read_freq_ref(flag_discrep_freq, dbsnp_path) |>
    dplyr::distinct(CHR, POS_38, EffectAllele, OtherAllele, .keep_all = TRUE)

  sub <- main |>
    dplyr::mutate(.freq_row_id = dplyr::row_number()) |>
    dplyr::select(".freq_row_id", CHR, POS_38, EffectAllele, OtherAllele, base_EAF = EAF)

  direct <- dplyr::inner_join(
    sub,
    df_eaf,
    by = c("CHR", "POS_38", "EffectAllele", "OtherAllele")
  )
  swapped <- dplyr::inner_join(
    sub,
    df_eaf,
    by = c("CHR", "POS_38", "EffectAllele" = "OtherAllele", "OtherAllele" = "EffectAllele")
  ) |>
    dplyr::mutate(EAF = 1 - EAF)

  matched <- dplyr::bind_rows(direct, swapped) |>
    dplyr::distinct(.data[[".freq_row_id"]], .keep_all = TRUE) |>
    dplyr::mutate(
      diff = abs(base_EAF - EAF),
      discrep_freq = diff >= 0.2
    ) |>
    dplyr::select(".freq_row_id", "discrep_freq")

  final <- main |>
    dplyr::mutate(.freq_row_id = dplyr::row_number()) |>
    dplyr::left_join(matched, by = ".freq_row_id") |>
    dplyr::select(-".freq_row_id")

  n_total <- nrow(final)
  n_matched <- sum(!is.na(final$discrep_freq))
  n_discrep <- sum(final$discrep_freq, na.rm = TRUE)
  pct_discrep <- if (n_total > 0L) round(n_discrep / n_total, 3) * 100 else 0

  cli::cli_alert_info("Using allele frequencies from: {flag_discrep_freq}")
  cli::cli_alert_success(
    "Matched {n_matched}/{n_total} variants with reference data allele frequency."
  )
  cli::cli_alert_info(
    "{pct_discrep}% ({n_discrep}) variants with absolute allele frequency difference of >= 20%"
  )

  final
}
