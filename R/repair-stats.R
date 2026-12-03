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
      tbl$EAF <- match_eaf_ref(tbl, dbsnp_path = dbsnp_path, pop = impute_freq)
    } else {
      cli::cli_alert_info("Imputing allele frequency using custom frequency file")
      tbl$EAF <- match_eaf_ref(tbl, dbsnp_path = dbsnp_path, impute_freq_file = impute_freq_file)
    }
    mono <- !is.na(tbl$EAF) & (tbl$EAF <= 0 | tbl$EAF >= 1)
    if (any(mono)) {
      tbl$EAF[mono] <- NA_real_
      cli::cli_alert_info(
        "Set {sum(mono)} monomorphic imputed allele frequenc{?y/ies} (EAF <= 0 or >= 1) to NA"
      )
    }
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
    p_imp <- stats::pnorm(-abs(tbl$Z)) * 2
    underflow <- is.finite(tbl$Z) & !is.na(p_imp) & p_imp == 0
    if (any(underflow)) {
      cli::cli_warn(
        "{sum(underflow)} variant{?s} had large |Z| scores whose imputed P-value underflowed to 0."
      )
    }
    tbl <- dplyr::mutate(tbl, P = p_imp)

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
  valid <- is.finite(Z) & is.finite(EAF) & EAF > 0 & EAF < 1 & is.finite(N) & N > 0
  out <- rep(NA_real_, length(valid))
  if (any(valid)) {
    out[valid] <- Z[valid] / sqrt((2 * EAF[valid] * (1 - EAF[valid])) * (N[valid] + (Z[valid]^2)))
  }
  out
}

se_from_z_eaf_n <- function(Z, EAF, N) {
  # ref https://www.biostars.org/p/319584/
  # https://www.nature.com/articles/ng.3538
  valid <- is.finite(Z) & is.finite(EAF) & EAF > 0 & EAF < 1 & is.finite(N) & N > 0
  out <- rep(NA_real_, length(valid))
  if (any(valid)) {
    out[valid] <- 1 / sqrt((2 * EAF[valid]) * (1 - EAF[valid]) * (N[valid] + (Z[valid]^2)))
  }
  out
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

match_eaf_ref <- function(tbl, dbsnp_path, pop = NULL, impute_freq_file = NULL) {
  n <- nrow(tbl)
  if (n == 0L) {
    return(double())
  }

  if (is.null(impute_freq_file)) {
    check_columns(c("CHR", "POS_38", "EffectAllele", "OtherAllele"), tbl)
    valid_in <- !is.na(tbl$CHR) & !is.na(tbl$POS_38) &
      !is.na(tbl$EffectAllele) & !is.na(tbl$OtherAllele)
    if (!any(valid_in)) {
      return(rep(NA_real_, n))
    }

    dset <- arrow::open_dataset(file.path(dbsnp_path, "EAF_REF_1KG"))
    pos_type <- dset$schema$GetFieldByName("POS")$type
    pos_arr <- arrow::Array$create(as.integer(tbl$POS_38[valid_in]))$cast(pos_type)
    keys <- arrow::arrow_table(
      CHR = as.character(tbl$CHR[valid_in]),
      POS = pos_arr
    )

    ref_df <- dset |>
      dplyr::filter(.data[["ancestry"]] == pop) |>
      dplyr::select("CHR", "POS", "EffectAllele", "OtherAllele", "EAF") |>
      dplyr::semi_join(keys, by = c("CHR", "POS")) |>
      dplyr::collect()
    if (nrow(ref_df) == 0L) {
      return(rep(NA_real_, n))
    }

    ref_dt <- data.table::as.data.table(ref_df)
    ref_dt[["POS_38"]] <- as.integer(ref_dt[["POS"]])
    ref_dt[["POS"]] <- NULL
    key_cols <- c("CHR", "POS_38", "EffectAllele", "OtherAllele")
  } else {
    check_columns(c("RSID", "EffectAllele", "OtherAllele"), tbl)
    valid_in <- !is.na(tbl$RSID) & !is.na(tbl$EffectAllele) & !is.na(tbl$OtherAllele)
    if (!any(valid_in)) {
      return(rep(NA_real_, n))
    }

    dset <- arrow::open_dataset(impute_freq_file)
    stopifnot(all(c("RSID", "EffectAllele", "OtherAllele", "EAF") %in% names(dset)))
    keys <- arrow::arrow_table(RSID = unique(as.character(tbl$RSID[valid_in])))

    ref_df <- dset |>
      dplyr::select("RSID", "EffectAllele", "OtherAllele", "EAF") |>
      dplyr::semi_join(keys, by = "RSID") |>
      dplyr::collect()
    if (nrow(ref_df) == 0L) {
      return(rep(NA_real_, n))
    }

    ref_dt <- data.table::as.data.table(ref_df)
    key_cols <- c("RSID", "EffectAllele", "OtherAllele")
  }

  # Drop NA keys/EAF and deduplicate reference so lookup is strictly many-to-one
  ref_valid <- Reduce(`&`, lapply(key_cols, \(col) !is.na(ref_dt[[col]]))) & !is.na(ref_dt[["EAF"]])
  ref_dt <- ref_dt[ref_valid]
  if (nrow(ref_dt) == 0L) {
    return(rep(NA_real_, n))
  }
  ref_dt <- unique(ref_dt, by = key_cols)

  in_idx <- which(valid_in)
  query_direct <- data.table::as.data.table(lapply(key_cols, \(col) {
    if (col == "POS_38") as.integer(tbl[[col]][in_idx]) else as.character(tbl[[col]][in_idx])
  }))
  data.table::setnames(query_direct, key_cols)
  idx1 <- ref_dt[query_direct, on = key_cols, mult = "first", which = TRUE]
  eaf_matched <- ref_dt[["EAF"]][idx1]

  miss <- which(is.na(idx1))
  if (length(miss) > 0L) {
    query_swapped <- query_direct[miss]
    ea_tmp <- query_swapped[["EffectAllele"]]
    query_swapped[["EffectAllele"]] <- query_swapped[["OtherAllele"]]
    query_swapped[["OtherAllele"]] <- ea_tmp
    idx2 <- ref_dt[query_swapped, on = key_cols, mult = "first", which = TRUE]
    eaf_matched[miss] <- 1 - ref_dt[["EAF"]][idx2]
  }

  out <- rep(NA_real_, n)
  out[in_idx] <- eaf_matched
  out
}

add_freq_diff_flag <- function(main, flag_discrep_freq, dbsnp_path) {
  if (nrow(main) == 0L) {
    main <- dplyr::mutate(main, discrep_freq = logical())
    cli::cli_alert_info("Using allele frequencies from: {flag_discrep_freq}")
    cli::cli_alert_success("Matched 0/0 variants with reference data allele frequency.")
    cli::cli_alert_info("0% (0) variants with absolute allele frequency difference of >= 20%")
    return(main)
  }

  ref_eaf <- match_eaf_ref(main, dbsnp_path = dbsnp_path, pop = flag_discrep_freq)
  main$discrep_freq <- abs(main$EAF - ref_eaf) >= 0.2

  n_total <- nrow(main)
  n_matched <- sum(!is.na(main$discrep_freq))
  n_discrep <- sum(main$discrep_freq, na.rm = TRUE)
  pct_discrep <- if (n_total > 0L) round(n_discrep / n_total, 3) * 100 else 0

  cli::cli_alert_info("Using allele frequencies from: {flag_discrep_freq}")
  cli::cli_alert_success(
    "Matched {n_matched}/{n_total} variants with reference data allele frequency."
  )
  cli::cli_alert_info(
    "{pct_discrep}% ({n_discrep}) variants with absolute allele frequency difference of >= 20%"
  )

  main
}
