filter_min_eaf <- function(tbl, min_EAF, filepaths) {
  if (is.null(min_EAF)) {
    return(tbl)
  }

  "EAF" %in% colnames(tbl) ||
    rlang::abort("EAF column is missing from the data.frame. Cannot prefilter on allele frequency without EAF")
  cli::cli_inform("Filtering rows with EAF < {min_EAF}")
  eaf_num <- suppressWarnings(as.double(tbl$EAF))
  keep <- !is.na(eaf_num) & eaf_num >= min_EAF & eaf_num <= (1 - min_EAF)
  removed_eaf <- tbl[!keep, , drop = FALSE]
  tbl <- tbl[keep, , drop = FALSE]
  if (nrow(removed_eaf) > 0L) {
    arrow::write_parquet(removed_eaf, filepaths$removed_min_eaf)
    cli::cli_alert_info("Removed {nrow(removed_eaf)} rows with EAF < {min_EAF}")
    cli::cli_inform("{.file {filepaths$removed_min_eaf}}")
  } else {
    cli::cli_alert_info("Removed 0 rows with EAF < {min_EAF}")
  }

  tbl
}

remove_rows_with_na <- function(tbl, columns, filepath) {
  if (nrow(tbl) == 0L) {
    cli::cli_alert_success("No rows contained missing values in {columns}")
    return(tbl)
  }

  is_na <- Reduce(`|`, lapply(as.list(tbl)[columns], is.na))
  if (any(is_na)) {
    na_rows <- dplyr::tibble(rowid = tbl$rowid[is_na])
    cli::cli_alert_danger("Found {nrow(na_rows)} rows with missing values in {columns}. These are removed: ")
    cli::cli_inform("{.file {filepath}}")
    arrow::write_parquet(na_rows, filepath)
    tbl <- tbl[!is_na, , drop = FALSE]
  } else {
    cli::cli_alert_success("No rows contained missing values in {columns}")
  }

  tbl
}


remove_duplicates <- function(tbl, columns = NULL, filepath) {
  if (is.null(columns)) {
    if (all(c("CHR", "POS") %in% colnames(tbl))) {
      columns <- c("CHR", "POS", "EffectAllele", "OtherAllele")
    } else {
      columns <- c("RSID", "EffectAllele", "OtherAllele")
    }
  }

  cli::cli_alert_info("Looking for duplications with columns: {columns}")
  if (nrow(tbl) <= 1L) {
    cli::cli_alert_success("Found no duplications")
    return(tbl)
  }

  dt_keys <- data.table::as.data.table(as.list(tbl)[columns])
  if (!anyDuplicated(dt_keys)) {
    cli::cli_alert_success("Found no duplications")
    return(tbl)
  }

  if ("P" %in% colnames(tbl)) {
    dup_idx <- which(duplicated(dt_keys) | duplicated(dt_keys, fromLast = TRUE))
    p_sub <- suppressWarnings(as.double(tbl$P[dup_idx]))
    dup_idx_ord <- dup_idx[order(p_sub, na.last = TRUE)]
    drop_idx <- dup_idx_ord[duplicated(dt_keys[dup_idx_ord])]
  } else {
    drop_idx <- which(duplicated(dt_keys))
  }

  removed <- tbl[drop_idx, , drop = FALSE]
  cli::cli_alert_danger("Removed {nrow(removed)} rows flagged as duplications")
  cli::cli_li("{.file {filepath}}")
  arrow::write_parquet(removed, filepath)

  tbl[-drop_idx, , drop = FALSE]
}


validate_indel_alleles <- function(tbl) {
  ea <- trimws(toupper(as.character(tbl$EffectAllele)))
  oa <- trimws(toupper(as.character(tbl$OtherAllele)))
  valid_pat <- "^(?:[ACGT]+|[DI][0-9]*|R)$"
  bad_ea <- is.na(ea) | !grepl(valid_pat, ea)
  bad_oa <- is.na(oa) | !grepl(valid_pat, oa) | (!is.na(ea) & oa == ea)
  tbl$EffectAllele <- ea
  tbl$OtherAllele <- oa
  tbl$invalid_indel_alleles <- bad_ea | bad_oa
  tbl
}

detect_indels <- function(tbl, indel_strategy, filepaths, convert_p, dbsnp_path) {
  cli::cli_ol(c(
    "EffectAllele or OtherAllele, character length > 1: A vs AA",
    "EffectAllele or OtherAllele coded as 'D', 'I', or 'R'"
  ))

  tbl <- flag_indels(tbl)
  is_indel <- !is.na(tbl$indel) & tbl$indel
  tbl$indel <- NULL

  if (any(is_indel)) {
    indels <- tbl[is_indel, , drop = FALSE]
    without_indels <- tbl[!is_indel, , drop = FALSE]
  } else {
    indels <- tbl[0L, , drop = FALSE]
    without_indels <- tbl
  }
  cli::cli_alert_success("Detected {nrow(indels)} rows as indels")


  if(indel_strategy == "remove") {

    if(!is.null(indels)) {
      arrow::write_parquet(indels, filepaths$removed_indels)
      cli::cli_alert_warning("{.code indel_strategy = 'remove'}. Removed {nrow(indels)} rows as indels")
      cli::cli_inform("{.file {filepaths$removed_indels}}")
    }
    # yes this is intentional, to return an empty tibble of same format
    indels <- dplyr::filter(indels, FALSE)
  } else if(nrow(indels) > 0 & indel_strategy == "keep") {

    indels <- validate_indel_alleles(indels)
    indels <- validate_sumstat(
      tbl = indels,
      remove_cols = c("EffectAllele", "OtherAllele"),
      filter_func = make_callback(filepaths$removed_validate_indels),
      convert_p = convert_p
    )

  } else if(nrow(indels) > 0 & indel_strategy == "qc") {
    indels <- validate_indel_alleles(indels)
    indels <- validate_sumstat(
      tbl = indels,
      remove_cols = c("EffectAllele", "OtherAllele"),
      filter_func = make_callback(filepaths$removed_validate_indels),
      convert_p = convert_p
    )

    if (nrow(indels) > 0L) {
      if (all(c("CHR", "POS") %in% colnames(indels))) {
        match_by <- "chr:pos"
      } else {
        match_by <- "rsid"
      }

      indels_qc <- map_indels_dbsnp(
        indels,
        by = match_by,
        dbsnp_path = dbsnp_path
      )
      rm_rows <- dplyr::anti_join(indels, indels_qc, by = "rowid")

      if (!is.null(rm_rows)) {
        arrow::write_parquet(rm_rows, filepaths$removed_indels)
        cli::cli_alert_warning("Removed {nrow(rm_rows)} rows when matching indels to dbSNP")
        cli::cli_inform("{.file {filepaths$removed_indels}}")
      }

      indels <- indels_qc
    }


  }


  list("main" = without_indels, "indels" = indels)

}
