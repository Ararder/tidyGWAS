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
  valid_chr <- c(as.character(1:22), "X", "Y", "MT", "XY")
  chr_remap <- c(M = "MT", "23" = "X", "24" = "Y", "25" = "XY", "26" = "MT")
  chr_raw <- as.character(tbl$CHR)
  u_chr <- unique(chr_raw)
  norm_chr <- toupper(trimws(u_chr))
  norm_chr <- sub("CHR", "", norm_chr, fixed = TRUE)
  norm_chr <- sub("CH", "", norm_chr, fixed = TRUE)
  hit <- match(norm_chr, names(chr_remap))
  if (any(!is.na(hit))) {
    norm_chr[!is.na(hit)] <- unname(chr_remap[hit[!is.na(hit)]])
  }
  chr_out <- norm_chr[match(chr_raw, u_chr)]
  tbl$CHR <- chr_out
  tbl$invalid_CHR <- !(chr_out %in% valid_chr) | is.na(chr_out)
  tbl
}


validate_effectallele <- function(tbl) {
  possible_alleles <- c("A", "C", "G", "T")
  ea <- if (is.character(tbl$EffectAllele) && !is.object(tbl$EffectAllele)) {
    tbl$EffectAllele
  } else {
    as.character(tbl$EffectAllele)
  }
  bad <- !(ea %in% possible_alleles)
  if (any(bad)) {
    ea[bad] <- toupper(trimws(ea[bad]))
    bad[bad] <- !(ea[bad] %in% possible_alleles)
  }
  tbl$EffectAllele <- ea
  tbl$invalid_EffectAllele <- bad
  tbl
}

validate_otherallele <- function(tbl) {
  possible_alleles <- c("A", "C", "G", "T")
  oa <- if (is.character(tbl$OtherAllele) && !is.object(tbl$OtherAllele)) {
    tbl$OtherAllele
  } else {
    as.character(tbl$OtherAllele)
  }
  bad <- !(oa %in% possible_alleles)
  if (any(bad)) {
    oa[bad] <- toupper(trimws(oa[bad]))
    bad[bad] <- !(oa[bad] %in% possible_alleles)
  }
  tbl$OtherAllele <- oa
  tbl$invalid_OtherAllele <- bad | (!is.na(tbl$EffectAllele) & oa == tbl$EffectAllele)
  tbl
}

validate_pos <- function(tbl) {
  pos <- if (is.integer(tbl$POS) && !is.object(tbl$POS)) tbl$POS else as.integer(tbl$POS)
  tbl$POS <- pos
  tbl$invalid_POS <- !is.finite(pos) | pos <= 0L | pos >= 1e9L
  tbl
}


validate_b <- function(tbl) {
  b <- if (is.double(tbl$B) && !is.object(tbl$B)) tbl$B else as.double(tbl$B)
  tbl$B <- b
  median_b <- round(stats::median(b, na.rm = TRUE), 5)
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
  tbl$invalid_B <- !is.finite(b)
  tbl
}

validate_p <- function(tbl, convert_p) {
  p <- if (is.double(tbl$P) && !is.object(tbl$P)) tbl$P else as.double(tbl$P)
  is_zero <- !is.na(p) & p == 0
  if (any(is_zero)) {
    p[is_zero] <- convert_p
  }
  tbl$P <- p
  tbl$invalid_P <- !is.finite(p) | p > 1 | p < 0
  tbl
}

validate_z <- function(tbl) {
  z <- if (is.double(tbl$Z) && !is.object(tbl$Z)) tbl$Z else as.double(tbl$Z)
  inv <- !is.finite(z)
  tbl$Z <- z
  tbl$invalid_Z <- inv
  valid_z <- z[!inv]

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
  se <- if (is.double(tbl$SE) && !is.object(tbl$SE)) tbl$SE else as.double(tbl$SE)
  tbl$SE <- se
  tbl$invalid_SE <- !is.finite(se) | se <= 0
  tbl
}

validate_eaf <- function(tbl) {
  eaf <- if (is.double(tbl$EAF) && !is.object(tbl$EAF)) tbl$EAF else as.double(tbl$EAF)
  tbl$EAF <- eaf
  tbl$invalid_EAF <- !is.finite(eaf) | eaf <= 0 | eaf >= 1
  tbl
}

validate_positive_int <- function(tbl, col) {
  v <- if (is.integer(tbl[[col]]) && !is.object(tbl[[col]])) tbl[[col]] else as.integer(tbl[[col]])
  tbl[[col]] <- v
  tbl[[paste0("invalid_", col)]] <- !is.finite(v) | v <= 0L
  tbl
}

validate_n <- function(tbl) validate_positive_int(tbl, "N")
validate_casen <- function(tbl) validate_positive_int(tbl, "CaseN")
validate_controln <- function(tbl) validate_positive_int(tbl, "ControlN")
validate_effectiven <- function(tbl) validate_positive_int(tbl, "EffectiveN")

validate_info <- function(tbl) {
  info <- if (is.double(tbl$INFO) && !is.object(tbl$INFO)) tbl$INFO else as.double(tbl$INFO)
  tbl$INFO <- info
  # some leeway here, info is sometimes about 1
  tbl$invalid_INFO <- !is.finite(info) | info <= 0 | info > 2
  tbl
}

make_callback <- function(id) {
  outpath <- paste0(id, ".parquet")

  callback <- function(tbl) {
    lgl_cols <- names(tbl)[vapply(tbl, is.logical, logical(1L))]
    if (length(lgl_cols) == 0L) {
      cli::cli_inform("Found no flags to filter on")
      return(tbl)
    }

    any_bad <- Reduce(`|`, as.list(tbl)[lgl_cols])
    any_bad[is.na(any_bad)] <- FALSE

    if (any(any_bad)) {
      remove <- dplyr::select(tbl[any_bad, , drop = FALSE], dplyr::all_of(c("rowid", lgl_cols)))
      counts <- vapply(as.list(remove)[lgl_cols], \(x) sum(x, na.rm = TRUE), numeric(1L))
      counts <- counts[counts > 0]
      cli::cli_h3("Listing how many rows are removed per flag: ")
      cli::cli_dl(counts)
      cli::cli_li("Removed a total of {nrow(remove)} rows: {.file {outpath}}")
      arrow::write_parquet(remove, outpath)
      return(dplyr::select(tbl[!any_bad, , drop = FALSE], -dplyr::all_of(lgl_cols)))
    }

    cli::cli_h3("{.emph All rows passed validation}")
    arrow::write_parquet(
      dplyr::select(tbl[0L, , drop = FALSE], dplyr::all_of(c("rowid", lgl_cols))),
      outpath
    )
    dplyr::select(tbl, -dplyr::all_of(lgl_cols))
  }

  callback
}
