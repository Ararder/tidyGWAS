parse_input <- function(tbl, ...) {
  args <- rlang::list2(...)
  if ("delim" %in% names(args)) {
    cli::cli_alert_warning(
      "
          The use of the delim argument has been superceded.
          tidyGWAS now uses data.table::fread() for parsing files.
          In most instances this should result in automatic detection of the delimiter.
          Arguments can still be passed from tidyGWAS() to fread() with ..."
    )
    args$delim <- NULL
  }

  local_path <- NULL
  if (is_data_frame(tbl)) {
    gwas <- tbl
  } else if (is_gwas_catalog(tbl)) {
    cli::cli_alert_success(
      "Detected a study ID: {.emph {tbl}}. Fetching data from the GWAS Catalog"
    )
    fp <- from_gwas_catalog(study_id = tbl)
    local_path <- fp
    gwas <- arrow::read_delim_arrow(fp, delim = "\t")
  } else if (is_url(tbl)) {
    clean_url <- sub("[?#].*$", "", tbl)
    dest <- file.path(tempdir(), basename(clean_url))
    cli::cli_alert_info(
      "Detected a URL: {.emph {tbl}}. Attempting to download the file.,
      Saving to {.path {dest}}
      "
    )
    curl::curl_download(
      url = tbl,
      destfile = dest,
      quiet = FALSE
    )
    local_path <- dest
    gwas <- do.call(data.table::fread, c(list(input = dest), args))
  } else if (is_local_filepath(tbl)) {
    local_path <- tbl
    gwas <- do.call(data.table::fread, c(list(input = tbl), args))
  } else {
    cli::cli_abort(
      "Input {.val {tbl}} is not a data.frame, GWAS Catalog study ID, URL, or existing local file."
    )
  }

  if (!is.null(local_path)) {
    filename <- basename(local_path)
    md5 <- tools::md5sum(local_path)
  } else {
    filename <- "raw"
    md5 <- NULL
  }

  if (anyDuplicated(colnames(gwas)) > 0L) {
    dups <- unique(colnames(gwas)[duplicated(colnames(gwas))])
    cli::cli_abort("Input data contains duplicate column name(s): {.val {dups}}.")
  }

  if (!"rowid" %in% colnames(gwas)) {
    gwas$rowid <- seq_len(nrow(gwas))
  }

  list("tbl" = dplyr::tibble(gwas), "filename" = filename, "md5" = md5)
}



#
is_gwas_catalog <- function(char) {
  stringr::str_detect(char, "^GCST\\d+$")
}



#
is_url <- function(x) {


  url_regex <- paste0(
    "^(?:[A-Za-z][A-Za-z0-9+.-]{1,}://)",
    "(?:[^@/\\s]+@)?",
    "(?:\\[[0-9a-fA-F:]+\\]|",
    "(?:[A-Za-z0-9.-]+))",
    "(?::[0-9]{1,5})?",
    "(?:[/?#][^\\s]*)?$"
  )

  result <- grepl(url_regex, x, perl = TRUE)

  # Treat NA or empty strings as FALSE
  result[is.na(x) | x == ""] <- FALSE
  result

}


#
is_data_frame <- function(x) {
  "data.frame" %in% class(x)

}



#
is_local_filepath <- function(obj) {
  file.exists(obj)

}

# Part 1: column standardization & extra-column extraction --------------------

prepare_input_columns <- function(
    tbl,
    column_names = NULL,
    keep_columns = FALSE,
    CaseN = NULL,
    ControlN = NULL,
    N = NULL
) {
  orig_cols <- colnames(tbl)

  if (!is.null(CaseN)) tbl <- dplyr::mutate(tbl, CaseN = {{ CaseN }})
  if (!is.null(ControlN)) tbl <- dplyr::mutate(tbl, ControlN = {{ ControlN }})
  if (!is.null(N)) tbl <- dplyr::mutate(tbl, N = {{ N }})

  user_mapped_other <- !is.null(column_names) && ("OtherAllele" %in% names(column_names))
  if (!user_mapped_other && !("OtherAllele" %in% colnames(tbl))) {
    upper_cols <- toupper(colnames(tbl))
    is_plink2_no_omitted <- (
      all(c("#CHROM", "POS", "A1", "REF", "ALT") %in% upper_cols) ||
        (
          all(c("CHROM", "POS", "A1", "REF", "ALT") %in% upper_cols) &&
            any(c("OBS_CT", "T_STAT", "Z_STAT", "LOG(OR)_SE", "TEST") %in% upper_cols)
        )
    ) && !any(c("OMITTED", "AX", "A2") %in% upper_cols)

    if (is_plink2_no_omitted) {
      a1_col <- colnames(tbl)[match("A1", upper_cols)]
      ref_col <- colnames(tbl)[match("REF", upper_cols)]
      alt_col <- colnames(tbl)[match("ALT", upper_cols)]
      a1_v <- trimws(toupper(as.character(tbl[[a1_col]])))
      ref_v <- trimws(toupper(as.character(tbl[[ref_col]])))
      alt_v <- trimws(toupper(as.character(tbl[[alt_col]])))
      multi_alt <- !is.na(alt_v) & grepl(",", alt_v, fixed = TRUE)
      tbl$OtherAllele <- dplyr::case_when(
        multi_alt ~ NA_character_,
        !is.na(a1_v) & !is.na(alt_v) & a1_v == alt_v ~ ref_v,
        !is.na(a1_v) & !is.na(ref_v) & a1_v == ref_v ~ alt_v,
        TRUE ~ NA_character_
      )
      n_na_other <- sum(is.na(tbl$OtherAllele))
      cli::cli_alert_info(
        paste0(
          "Detected PLINK2 `.glm` format without `OMITTED`/`AX`; derived {.field OtherAllele} ",
          "from `REF`, `ALT`, and `A1` ({n_na_other} row{?s} with multi-allelic `ALT` or ",
          "unmatched alleles set to NA and will be filtered)."
        )
      )
    }
  }

  if (is.null(column_names)) {
    tbl <- guess_names(tbl, orig_cols = orig_cols)
  } else {
    nm <- names(column_names)
    if (is.null(nm) || any(is.na(nm) | nm == "")) {
      cli::cli_abort("All entries in {.arg column_names} must be named with target tidyGWAS column names.")
    }
    if (anyDuplicated(nm)) {
      dups <- unique(nm[duplicated(nm)])
      cli::cli_abort("{.arg column_names} contains duplicate target column name(s): {.val {dups}}.")
    }
    src_vals <- unname(unlist(column_names))
    if (length(src_vals) != length(column_names) || anyDuplicated(src_vals)) {
      dups <- unique(src_vals[duplicated(src_vals)])
      cli::cli_abort("{.arg column_names} maps the same source column more than once: {.val {dups}}.")
    }
    check_columns(column_names, tbl)
    overwritten <- intersect(
      setdiff(nm, src_vals),
      colnames(tbl)
    )
    if (length(overwritten) > 0L) {
      cli::cli_warn(
        "Dropping existing column(s) {.val {overwritten}} because {.arg column_names} maps another column to the same name."
      )
      tbl <- dplyr::select(tbl, -dplyr::all_of(overwritten))
    }
    tbl <- dplyr::rename(tbl, !!!column_names)
    tbl <- guess_names(tbl, orig_cols = orig_cols)
  }

  extra_columns <- character()
  extra_tbl <- NULL
  if (keep_columns) {
    extra_columns <- setdiff(colnames(tbl), valid_column_names)
  }

  tbl <- validate_keep_columns(tbl, extra_columns)

  if (keep_columns && length(extra_columns) > 0L) {
    cli::cli_alert_info(
      "Keeping {length(extra_columns)} extra column(s): {.val {extra_columns}}"
    )
    extra_tbl <- dplyr::select(tbl, rowid, dplyr::all_of(extra_columns))
  }

  tbl <- select_correct_columns(tbl)

  list(tbl = tbl, extra_tbl = extra_tbl, extra_columns = extra_columns)
}

validate_keep_columns <- function(tbl, extra_columns = character()) {
  if (!"rowid" %in% colnames(tbl)) {
    cli::cli_abort("The input must contain a {.field rowid} column.")
  }

  if (anyNA(tbl$rowid)) {
    cli::cli_abort("The {.field rowid} column cannot contain missing values.")
  }

  if (anyDuplicated(tbl$rowid)) {
    cli::cli_abort("The {.field rowid} column must contain unique values.")
  }

  collisions <- intersect(extra_columns, tidyGWAS_new_columns)
  if (length(collisions) > 0) {
    cli::cli_abort(
      "Cannot keep column(s) {.val {collisions}} because tidyGWAS reserves these output column names."
    )
  }

  tbl
}

select_correct_columns <- function(tbl) {
  cli::cli_h3("Checking that columns follow tidyGWAS format")
  cli::cli_alert_success(
    "The following columns are used for further steps: {.emph {colnames(tbl)[colnames(tbl) %in% valid_column_names]}}"
  )

  n_invalid_cols <- length(
    colnames(tbl)[!colnames(tbl) %in% valid_column_names]
  )
  if (n_invalid_cols) {
    cli::cli_alert_danger(
      "{.strong Removed columns:  {colnames(tbl)[!colnames(tbl) %in% valid_column_names]}}"
    )
  }
  tbl <- dplyr::select(tbl, dplyr::any_of(valid_column_names))

  cli::cli_h3("Checking for columns with all NA")
  na_cols <- if (nrow(tbl) > 0L) {
    colnames(tbl)[vapply(tbl, \(x) all(is.na(x)), logical(1L))]
  } else {
    character()
  }
  tbl <- dplyr::select(tbl, -dplyr::all_of(na_cols))

  if (length(na_cols) > 0) {
    cli::cli_alert_danger(
      "The following columns were removed as they contained only NA's:
                         {.emph {na_cols}}"
    )
  } else {
    cli::cli_alert_success("Found no columns with all NA")
  }

  no_chr_pos <- !all(c("CHR", "POS") %in% colnames(tbl))
  missing_rsid <- !"RSID" %in% colnames(tbl)
  if (no_chr_pos & missing_rsid) {
    stop("Either CHR and POS or RSID are required columns")
  }
  if (!all(c("EffectAllele", "OtherAllele") %in% colnames(tbl))) {
    stop("EffectAllele and OtherAllele are required columns")
  }

  # handle B/OR -------------------------------------------------------------
  if ("OR" %in% colnames(tbl) & !"B" %in% colnames(tbl)) {
    cli::cli_alert_info(
      "Found OR but not BETA. converting to B using {.code base::log(OR)}"
    )
    or_num <- suppressWarnings(as.double(tbl$OR))
    tbl$B <- dplyr::if_else(!is.na(or_num) & or_num > 0, suppressWarnings(log(or_num)), NA_real_)
    tbl <- dplyr::select(tbl, -OR)
  }

  if ("OR" %in% colnames(tbl) & "B" %in% colnames(tbl)) {
    cli::cli_alert_info("found OR and B, removing OR")
    tbl <- dplyr::select(tbl, -OR)
  }

  # handle N ----------------------------------------------------------------
  if (all(c("CaseN", "ControlN") %in% colnames(tbl))) {
    case_num <- suppressWarnings(as.double(tbl$CaseN))
    ctrl_num <- suppressWarnings(as.double(tbl$ControlN))

    if (!"EffectiveN" %in% colnames(tbl)) {
      cli::cli_alert_info(
        "Found CaseN and ControlN, and no effective N:
                          Calculating EffectiveN by {.code EffectiveN = 4 / (1 / ControlN + 1 / CaseN)}"
      )
      tbl$EffectiveN <- round(4 / (1 / ctrl_num + 1 / case_num))
    }

    if (!"N" %in% colnames(tbl)) {
      cli::cli_alert_info(
        "Found CaseN and ControlN, Calculating N by {.code N = ControlN + CaseN}"
      )
      tbl$N <- case_num + ctrl_num
    }
  }

  if (!"N" %in% colnames(tbl)) {
    cli::cli_alert_danger(
      "Found no N column. It is highly recommended to supply a value for N, as many downstream GWAS applications rely on this information"
    )
  }

  tbl
}

