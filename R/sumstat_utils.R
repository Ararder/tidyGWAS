utils::globalVariables(c("new_RSID", "old_RSID"))

#' Find all rows which are part of a set of duplicated rows
#' @description
#' Many duplication tools such as [base::duplicated()] or [dplyr::distinct()]
#' identify rows which are duplications. It is often useful to see ALL rows
#' which are part of the duplication set, and not just the second row.
#'
#' creates new column: `dup_rsid` or `dup_chr_pos`, a T/F flag.
#' Specifically, flags both rows in a duplication pair, and not just first or
#' last duplicate row, making it easy to work with all rows that are part of a
#' duplication
#'
#' @param tbl a [dplyr::tibble()]
#' @param column Which columns should be used to form a unique ID?
#'
#' @return a tibble with a new column marking duplicates
#' @export
#'
#' @examples \dontrun{
#'
#' # will tag multi-allelics as duplications
#' flag_duplicates(tbl, column = "rsid")
#' flag_duplicates(tbl, column = "chr_pos")
#' # if you are interested in rows that are variant duplications
#' flag_duplicates(tbl, column = "rsid_ref_alt")
#' flag_duplicates(tbl, column = "chr_pos_ref_alt")
#'
#' }
flag_duplicates <- function(tbl, column = c("rsid", "chr_pos", "chr_pos_ref_alt", "rsid_ref_alt")) {
  column <- rlang::arg_match(column)
  new_name <- glue::glue("dup_{column}")

  columns <- switch(
    column,
    rsid = "RSID",
    chr_pos = c("CHR", "POS"),
    chr_pos_ref_alt = c("CHR", "POS", "EffectAllele", "OtherAllele"),
    rsid_ref_alt = c("RSID", "EffectAllele", "OtherAllele")
  )

  check_columns(columns, tbl)

  if (nrow(tbl) == 0L) {
    tbl[[new_name]] <- logical()
    return(tbl)
  }

  if (length(columns) == 1L) {
    x <- tbl[[columns]]
    has_na <- is.na(x)
    if (!anyDuplicated(x)) {
      is_dup <- logical(length(x))
    } else {
      is_dup <- (duplicated(x) | duplicated(x, fromLast = TRUE)) & !has_na
    }
  } else {
    key_dt <- data.table::as.data.table(as.list(tbl)[columns])
    has_na <- Reduce(`|`, lapply(key_dt, is.na))
    if (!anyDuplicated(key_dt)) {
      is_dup <- logical(nrow(tbl))
    } else {
      is_dup <- (duplicated(key_dt) | duplicated(key_dt, fromLast = TRUE)) & !has_na
    }
  }

  tbl[[new_name]] <- is_dup
  tbl
}

#' Detect "indels" in GWAS summary statistics
#'
#' @param tbl a [dplyr::tibble()] with columns `EffectAllele` and `OtherAllele`
#'
#' @return a [dplyr::tibble()] with a TRUE/FALSE column `indel` added, where
#' indel == TRUE corresponds to a row marked as an indel.
#' @export
#'
#' @examples \dontrun{
#' all_indels <-
#'   flag_indels(tbl) |>
#'   dplyr::filter(indels)
#' }
flag_indels <- function(tbl) {
  stopifnot(all(c("EffectAllele", "OtherAllele") %in% colnames(tbl)))
  acgt <- c("A", "C", "G", "T")
  ea <- if (is.character(tbl$EffectAllele) && !is.object(tbl$EffectAllele)) {
    tbl$EffectAllele
  } else {
    as.character(tbl$EffectAllele)
  }
  oa <- if (is.character(tbl$OtherAllele) && !is.object(tbl$OtherAllele)) {
    tbl$OtherAllele
  } else {
    as.character(tbl$OtherAllele)
  }

  bad_ea <- !(ea %in% acgt)
  bad_oa <- !(oa %in% acgt)
  if (any(bad_ea)) ea[bad_ea] <- toupper(trimws(ea[bad_ea]))
  if (any(bad_oa)) oa[bad_oa] <- toupper(trimws(oa[bad_oa]))

  tbl$EffectAllele <- ea
  tbl$OtherAllele <- oa

  if (!any(bad_ea) && !any(bad_oa)) {
    tbl$indel <- logical(nrow(tbl))
  } else {
    cand <- bad_ea | bad_oa
    is_indel <- logical(nrow(tbl))
    indel_allele_codes <- c("D", "I", "R")
    ea_c <- ea[cand]
    oa_c <- oa[cand]
    is_long <- (nchar(ea_c, type = "bytes") + nchar(oa_c, type = "bytes")) > 2L
    is_code <- ea_c %in% indel_allele_codes | oa_c %in% indel_allele_codes
    is_indel[cand] <- ifelse(is.na(is_long), ifelse(is_code, TRUE, NA), is_long | is_code)
    tbl$indel <- is_indel
  }

  tbl
}

#' Detect entries that are not valid rsID's in GWAS summary statistics
#'
#' @param tbl a [dplyr::tibble()] with column `RSID`.
#' @param regex regex used to detect non-RSIDs
#'
#' @return a [dplyr::tibble()] with column `invalid_rsid`
#' @export
#'
#' @examples \dontrun{
#' flag_invalid_rsid(tbl) |>
#' dplyr::filter(invalid_rsid)
#' }
flag_invalid_rsid <- function(tbl, regex = "^[rR][sS]\\d{1,10}$") {
  stopifnot("RSID" %in% colnames(tbl))
  dplyr::mutate(tbl, invalid_rsid = stringr::str_detect(trimws(.data[["RSID"]]), regex, negate = TRUE))
}


split_rsid_by_regex <- function(tbl) {
  stopifnot(all(c("RSID", "rowid") %in% colnames(tbl)))

  df <- dplyr::select(tbl, dplyr::all_of(c("rowid", "RSID")))

  sep_regex <- "[:_-]"
  regex <- list(
    "^(?:[1-9]|1[0-9]|2[0-2]|[XxYy])[:_-][1-9][0-9]{0,9}[:_-][A-Za-z]{1,100}[:_-][A-Za-z]{1,100}$",
    "^(?:[1-9]|1[0-9]|2[0-2]|[XxYy])[:_-][1-9][0-9]{0,9}$",
    "^[Cc][Hh][Rr](?:[1-9]|1[0-9]|2[0-2]|[XxYy])[:_-][1-9][0-9]{0,9}$"
  )

  colnames <- list(
    c("CHR","POS", "EffectAllele", "OtherAllele"),
    c("CHR","POS"),
    c("CHR","POS")
  )



  out <- purrr::map2(regex, colnames, \(reg, column_names)
              # only attempt to separate wider when rows match regex
              dplyr::filter(df ,stringr::str_detect(.data[["RSID"]], reg)) |>
                tidyr::separate_wider_delim(
                  cols = RSID,
                  delim = stringr::regex(sep_regex),
                  names = column_names,
                  cols_remove = FALSE
                )
              ) |>
  # remove empty lists and rowbind results
  purrr::keep(\(x) nrow(x) > 0) |>
  purrr::list_rbind() |>
  dplyr::tibble()

  cli::cli_alert_success("Succeded in parsing {nrow(out)} out of {nrow(tbl)} rows")

  # Need to provide a consistent out format.
  if(!"EffectAllele" %in% colnames(out)) out$EffectAllele <- NA_character_
  if(!"OtherAllele" %in% colnames(out)) out$OtherAllele <- NA_character_
  if(!"CHR" %in% colnames(out)) out$CHR <- NA_character_
  if(!"POS" %in% colnames(out)) out$POS <- NA_integer_
  if(!"rowid" %in% colnames(out)) out$rowid <- NA_integer_
  if(!"RSID" %in% colnames(out)) out$RSID <- NA_character_

  out

}




#' Strand flip alleles
#'
#' @param tbl a [dplyr::tibble()] with columns `EffectAllele` and `OtherAllele`
#'
#' @return a [dplyr::tibble()] with columns `EffectAllele` and `OtherAllele` flipped
#' @export
#'
#' @examples \dontrun{
#' tbl <- strand_flip(tbl)
#' }
strand_flip <- function(tbl) {
  stopifnot("Requires columns EffectAllele & OtherAllele" =
              all(c("EffectAllele", "OtherAllele") %in% colnames(tbl))
  )
  dplyr::mutate(tbl,
                EffectAllele = dplyr::case_when(
                  EffectAllele == "A" ~ "T",
                  EffectAllele == "T" ~ "A",
                  EffectAllele == "G" ~ "C",
                  EffectAllele == "C" ~ "G",
                  .default = EffectAllele
                ),
                OtherAllele = dplyr::case_when(
                  OtherAllele == "A" ~ "T",
                  OtherAllele == "T" ~ "A",
                  OtherAllele == "G" ~ "C",
                  OtherAllele == "C" ~ "G",
                  .default = OtherAllele
                )
  )
}



