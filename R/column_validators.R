utils::globalVariables(c("P", "p_was_0", "B", "EAF", "N", "missing_ea_oa", "SE", "non_acgt", "Z", "indel", "OR", "invalid_Z", "CaseN", "ControlN"))
impl_validators <- c("CHR", "POS", "EffectAllele", "OtherAllele","EAF", "SE", "P", "B", "Z", "N", "CaseN", "ControlN","EffectiveN", "INFO")



# -------------------------------------------------------------------------

#' Validate statistics columns in a GWAS summary statistics file
#'
#' @param tbl a [dplyr::tibble()]
#' @param remove_cols Columns that should not be validated
#' @param filter_func handles reporting and writing removed files to disk
#' @inheritParams tidyGWAS
#'
#' @return a tbl
#' @export
#'
#' @examples \dontrun{
#' validate_sumstat(sumstat, remove_cols = "EffectAllele", convert_p = 0)
#' }
#'
validate_sumstat <- function(tbl, remove_cols = c(""), filter_func, convert_p) {


  stopifnot("remove_cols can only be a character vector" = is.character(remove_cols))

  if (is.null(tbl) || nrow(tbl) == 0L) {
    return(tbl)
  }


  # check that column validators and implemented, and which ones exist in tbl
  impl_validators <- impl_validators[!impl_validators %in% remove_cols]
  cols_in_sumstat <- colnames(tbl)[colnames(tbl) %in% impl_validators]

  for(colname in cols_in_sumstat) {
    tbl <- validate_columns(tbl = tbl, col = colname, convert_p = convert_p)
  }

  # use filter func if passed
  if(!missing(filter_func))  tbl <- filter_func(tbl)

  # finished ----------------------------------------------------------------

  tbl


}


#' Validate format of the RSID column in a GWAS summary statistics file
#'
#' @inheritParams tidyGWAS
#' @param filepath filepath to write out removed rows
#'
#' @return a tbl
#' @export
#'
#' @examples \dontrun{
#' validate_rsid(sumstat, "~/invalid_rsid.parquet")
#' }
validate_rsid <- function(tbl, filepath) {

  check_columns(c("RSID", "EffectAllele", "OtherAllele"), tbl)
  if(any(c("CHR", "POS") %in% colnames(tbl))) {
    stop("`validate_rsid should only be run on data.frames without CHR and POS")
  }

  tbl$RSID <- trimws(as.character(tbl$RSID))
  tbl <- flag_invalid_rsid(tbl)
  invalid_rsid_format <- dplyr::filter(tbl, invalid_rsid)


  # No invalid RSIDs --------------------------------------------------------

  if(nrow(invalid_rsid_format) == 0) {

    cli::cli_alert_success("All rows pass RSID validation")
    return(list("main" = tbl, "without_rsid" = NULL))

  }



  # -------------------------------------------------------------------------

  cli::cli_alert_info("Found {nrow(invalid_rsid_format)} rows with invalid RSID format: ")
  cli::cli_alert_info("Attempting to parse format...")


  # use EffectAllele and OtherAllele from sumstats, not from parsed format
  without_rsid <- split_rsid_by_regex(invalid_rsid_format) |>
    dplyr::select(-EffectAllele, -OtherAllele) |>
    dplyr::inner_join(dplyr::select(invalid_rsid_format, -RSID), by = "rowid")


  # print results to user, if any rows have been parsed correctly
  if(nrow(without_rsid) > 0) {
    cli::cli_alert_info("Parsed format")
    first_five_rows <- utils::head(dplyr::select(without_rsid, RSID, CHR, POS, EffectAllele, OtherAllele), 5)
    cli::cat_print(first_five_rows, file = stderr())
  }


  # -------------------------------------------------------------------------


  failed <- dplyr::anti_join(invalid_rsid_format, without_rsid, by = "rowid")


  if(nrow(failed) > 0 ) {

    cli::cli_alert_danger("{nrow(failed)} rows had invalid RSID that could not be parsed and are removed.")
    cli::cli_inform("{.file {filepath}}")
    arrow::write_parquet(failed, filepath)

  }


  # clean up flags
  main <- dplyr::filter(tbl, !invalid_rsid) |> dplyr::select(-invalid_rsid)
  without_rsid <- dplyr::select(without_rsid, -RSID, -invalid_rsid)



  # failed parsed are removed

  list(
    "main" = main,
    "without_rsid" = without_rsid
  )

}





validate_columns <- function(tbl, col, convert_p) {

  if(col == "B") {

    tbl <- validate_b(tbl)

  } else if(col == "SE") {

    tbl <- validate_se(tbl)

  } else if(col == "EAF") {

    tbl <- validate_eaf(tbl)

  } else if(col == "N"){

    tbl <- validate_n(tbl)

  } else if(col == "CaseN"){

    tbl <- validate_casen(tbl)

  } else if(col == "ControlN"){

    tbl <- validate_controln(tbl)

  } else if(col == "EffectiveN"){

    tbl <- validate_effectiven(tbl)

  } else if(col == "Z") {

    tbl <- validate_z(tbl)

  } else if(col == "P") {

    tbl <- validate_p(tbl, convert_p = convert_p)

  } else if(col == "POS") {

    tbl <- validate_pos(tbl)

  } else if(col == "CHR") {
    tbl <- validate_chr(tbl)

  } else if(col == "EffectAllele") {
    tbl <- validate_effectallele(tbl)

  } else if(col == "OtherAllele") {
    tbl <- validate_otherallele(tbl)

  } else if(col == "INFO") {
    tbl <- validate_info(tbl)
  }

  # finished ----------------------------------------------------------------
  end_message(tbl, col = col)
  tbl

}




end_message <- function(tbl, col) {

  check <- !glue::glue("invalid_{col}") %in% colnames(tbl)
  if(check) {
    stop(cli::format_error(
      "Cannot print end msg for a column that has not been validated,
      invalid_{col} is not in {colnames(tbl)}
      ")
    )
  }

  n_invalid <- sum(tbl[[glue::glue("invalid_{col}")]])
  if(n_invalid > 0) {
    cli::cli_alert_warning("{n_invalid} rows failed {col} validation")
  } else {

  }

}


# -------------------------------------------------------------------------
# -------------------------------------------------------------------------
# -------------------------------------------------------------------------



validate_chr <- function(tbl) {
  valid_chr <- c(1:22, "X", "Y", "MT", "XY")
  dplyr::mutate(
    tbl,
    CHR = trimws(as.character(CHR)),
    CHR = stringr::str_to_upper(CHR),
    # can sometimes be chr22, or ch22
    CHR = stringr::str_remove(CHR, "CHR"),
    CHR = stringr::str_remove(CHR, "CH"),
    # can now handle
    CHR = dplyr::if_else(CHR == "M", "MT", CHR),
    CHR = dplyr::if_else(CHR == "23", "X", CHR),
    CHR = dplyr::if_else(CHR == "24", "Y", CHR),
    CHR = dplyr::if_else(CHR == "25", "XY", CHR),
    CHR = dplyr::if_else(CHR == "26", "MT", CHR),
    invalid_CHR = dplyr::if_else(!CHR %in% valid_chr | is.na(CHR), TRUE, FALSE)
  )
}


validate_effectallele <- function(tbl) {
  possible_alleles <- c("A", "C","G","T")
  dplyr::mutate(
    tbl,
    EffectAllele = stringr::str_to_upper(trimws(EffectAllele)),
    invalid_EffectAllele = dplyr::if_else(!EffectAllele %in% possible_alleles, TRUE, FALSE)

  )


}

validate_otherallele <- function(tbl) {
  possible_alleles <- c("A", "C","G","T")
  dplyr::mutate(
    tbl,
    OtherAllele = stringr::str_to_upper(trimws(OtherAllele)),
    invalid_OtherAllele = dplyr::if_else(!OtherAllele %in% possible_alleles | OtherAllele == EffectAllele, TRUE, FALSE)
  )

}

validate_pos <- function(tbl) {
  dplyr::mutate(
    tbl,
    POS = as.integer(POS),
    invalid_POS = dplyr::if_else(POS <= 0 | !is.finite(POS) | POS >= 10^9, TRUE, FALSE)
  )
}



validate_b <- function(tbl) {
  tbl$B <- as.double(tbl$B)
  median_b <- round(stats::median(tbl$B, na.rm = TRUE), 5)
  if (is.na(median_b)) {
    cli::cli_alert_warning("WARNING: All values of B are missing or non-numeric")
  } else {
    if (dplyr::between(median_b, left = 0.9, right = 1.1)) {
      cli::cli_alert_danger("WARNING: The median value of B is {median_b}, indicating that B has been mislabelled and contains odds-ratios")
    }
    if (abs(median_b) > 0.1) {
      cli::cli_alert_danger("WARNING: The median value of B is {median_b}, which seems high")
    }
    if (abs(median_b) <= 0.1) {
      cli::cli_alert_info("The median value of B is {median_b}, which seems reasonable")
    }
  }
  dplyr::mutate(tbl, invalid_B = dplyr::if_else(!is.finite(B), TRUE, FALSE))
}

validate_p <- function(tbl, convert_p) {
  dplyr::mutate(
    .data = tbl,
    P = as.double(P), p_was_0 = dplyr::if_else(P == 0, "Yes", "No"),
    P = dplyr::if_else(p_was_0 == "Yes", convert_p, P),
    invalid_P = dplyr::if_else(!is.finite(P) | P > 1 | P < 0, TRUE, FALSE)
  ) |>
    dplyr::select(-p_was_0)

}

validate_z <- function(tbl) {
  tbl <- dplyr::mutate(tbl, Z = as.double(Z))
  tbl <- dplyr::mutate(tbl, invalid_Z = dplyr::if_else(!is.finite(Z), TRUE, FALSE))
  valid_z <- tbl$Z[!tbl$invalid_Z]

  if (length(valid_z) == 0L) {
    cli::cli_alert_warning("WARNING: All values of Z are missing or non-finite")
  } else {
    maxval <- max(abs(valid_z))
    if (maxval < 100) {
      cli::cli_alert_info("Found {maxval} as largest absolute Z score, which seems reasonable")
    } else {
      cli::cli_alert_warning("WARNING: Found {maxval} as largest absolute Z score, which seems highy unlikely")
    }
  }

  tbl
}


validate_se <- function(tbl) {
  dplyr::mutate(
    tbl,
    SE = as.double(SE),
    invalid_SE = dplyr::if_else(SE <= 0 | !is.finite(SE), TRUE, FALSE)
  )
}
validate_eaf <- function(tbl) {
  dplyr::mutate(
    tbl,
    EAF = as.double(EAF),
    invalid_EAF = dplyr::if_else(EAF <= 0 | EAF >= 1 | !is.finite(EAF), TRUE, FALSE)
  )
}

validate_n <- function(tbl) {
  dplyr::mutate(
    tbl,
    N = as.integer(N),
    invalid_N = dplyr::if_else(N <= 0 | !is.finite(N), TRUE, FALSE)
  )
}

validate_casen <- function(tbl) {
  dplyr::mutate(
    tbl,
    CaseN = as.integer(CaseN),
    invalid_CaseN = dplyr::if_else(CaseN <= 0 | !is.finite(CaseN), TRUE, FALSE)
  )

}

validate_controln <- function(tbl) {
  dplyr::mutate(
    tbl,
    ControlN = as.integer(ControlN),
    invalid_ControlN = dplyr::if_else(ControlN <= 0 | !is.finite(ControlN), TRUE, FALSE)
  )
}

validate_effectiven <- function(tbl) {
  dplyr::mutate(
    tbl,
    EffectiveN = as.integer(EffectiveN),
    invalid_EffectiveN = dplyr::if_else(EffectiveN <= 0 | !is.finite(EffectiveN), TRUE, FALSE)
  )
}

validate_info <- function(tbl) {
  dplyr::mutate(
    tbl,
    INFO = as.double(INFO),
    # some leeway here, info is sometimes about 1
    invalid_INFO = dplyr::if_else(INFO <= 0 | INFO > 2 | !is.finite(INFO), TRUE, FALSE)
  )
}

make_callback <- function(id) {
  outpath <- paste0(id, ".parquet")

  callback <- function(tbl) {
    flags <- dplyr::select(tbl, rowid, dplyr::where(is.logical))
    if (ncol(flags) == 1) {
      cli::cli_inform("Found no flags to filter on")
      return(tbl)
    }

    remove <- dplyr::filter(
      flags,
      dplyr::if_any(dplyr::where(is.logical), \(x) x)
    )
    count_by_flag <-
      purrr::map(dplyr::select(remove, -rowid), \(x) sum(x, na.rm = TRUE)) |>
      purrr::keep(\(x) x > 0)

    if (nrow(remove) > 0) {
      cli::cli_h3("Listing how many rows are removed per flag: ")
      cli::cli_dl(purrr::list_simplify(count_by_flag))
      cli::cli_li("Removed a total of {nrow(remove)} rows: {.file {outpath}}")
    } else {
      cli::cli_h3("{.emph All rows passed validation}")
    }

    arrow::write_parquet(remove, outpath)

    dplyr::select(tbl, -dplyr::where(is.logical)) |>
      dplyr::filter(!rowid %in% remove$rowid)
  }

  callback
}
