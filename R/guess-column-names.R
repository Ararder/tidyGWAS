



guess_names <- function(tbl, orig_cols = colnames(tbl)) {

  # find best mapping
  cols <- colnames(tbl)
  cols <- cols[cols != "rowid"]
  score_cols <- orig_cols[orig_cols != "rowid"]

  # Only allow SAIGE template (Allele2 = EffectAllele) when SAIGE signature columns are present
  eligible_formats <- formats
  saige_sig <- c("AF_Allele2", "AC_Allele2", "imputationInfo", "Tstat")
  if (!any(toupper(saige_sig) %in% toupper(score_cols))) {
    eligible_formats$SAIGE <- NULL
  }
  # Only allow FINNGEN template (alt = EffectAllele, ref = OtherAllele) when FinnGen signature columns are present
  finngen_sig <- c("RSIDS", "AF_ALT", "MLOGP", "NEAREST_GENES", "AF_ALT_CASES", "AF_ALT_CONTROLS")
  if (!any(finngen_sig %in% toupper(score_cols))) {
    eligible_formats$FINNGEN <- NULL
  }
  scores <- purrr::map_dbl(eligible_formats, \(x) count_matches(score_cols, x))
  best_format_name <- names(scores)[which.max(scores)]
  best_format      <- eligible_formats[[best_format_name]]

  success <- match_template_cols(best_format, cols)
  # Avoid renaming into a target column name that already exists under a different source column
  keep_template <- purrr::imap_lgl(success, \(src, target) {
    !(target %in% cols && src != target)
  })
  success <- success[keep_template]
  missing <- cols[!cols %in% unname(unlist(success))]

  cli::cli_h3("The detected format is {.val {best_format_name}}")
  cli::cli_inform("Was able to map {length(success)} out of {length(cols)} to the {.val {best_format_name}} format")
  for(i in seq_along(success)) cli::cli_alert_success("{names(success)[i]} -> {success[i]}")

  if(length(missing) > 0) cli::cli_alert_warning("Failed to map: {.val {missing}}")

  if(length(missing)) {
    cli::cli_alert_info("Attempting to map: {.val {missing}} to a dictionary of column names")

    mapped <- purrr::map(missing,\(x) find_match(x, colname_dict))
    first_match <- purrr::map_chr(
      mapped,
      \(x) if (rlang::is_empty(x)) NA_character_ else x[[1L]]
    )

    occupied_targets <- unique(c(
      names(success),
      setdiff(cols, unname(unlist(success)))
    ))
    keep_dict <- !is.na(first_match) & !(first_match %in% occupied_targets)
    if (any(keep_dict)) {
      idx <- which(keep_dict)
      priority <- purrr::map2_int(
        missing[idx],
        first_match[idx],
        \(col, target) match(toupper(col), colname_dict[[target]])
      )
      ord <- order(priority)
      winners <- idx[ord][!duplicated(first_match[idx[ord]])]
      keep_dict <- seq_along(missing) %in% winners
    }

    succesful_mapping <- missing[keep_dict] |>
      purrr::set_names(first_match[keep_dict])

    if(length(succesful_mapping) > 0) {
      for(i in seq_along(succesful_mapping)) cli::cli_alert_success("{names(succesful_mapping)[i]} -> {succesful_mapping[i]}")
      ambig_allele_cols <- c("REF", "REFERENCE_ALLELE", "REF_ALLELE", "REFERENCEALLELE", "ALT", "ALT_ALLELE")
      ambig_mapped <- succesful_mapping[toupper(unname(succesful_mapping)) %in% ambig_allele_cols]
      if (length(ambig_mapped) > 0L) {
        mapped_pairs <- paste0("`", names(ambig_mapped), "` <- `", unname(ambig_mapped), "`")
        cli::cli_warn(c(
          "Mapped ambiguous allele column(s) via the fallback dictionary: {paste(mapped_pairs, collapse = ', ')}.",
          "i" = "Many GWAS formats (e.g. VCF, Pan-UKB, OpenGWAS) report effects relative to `ALT` as `EffectAllele`, which is the opposite orientation.",
          "i" = "Verify effect allele direction or pass explicit {.arg column_names} (e.g. `column_names = list(EffectAllele = \"ALT\", OtherAllele = \"REF\")`)."
        ))
      }
      success <- c(success, succesful_mapping)
    } else {
      cli::cli_alert_danger("No additional mappings found")
    }

  }




  missing <- setdiff(cols, unname(unlist(success)))
  # Already-valid tidyGWAS columns (and rowid) are kept directly, not unmapped extras
  missing <- setdiff(missing, valid_column_names)
  if (length(missing)) cli::cli_alert_warning(
    "extra column(s) {.val {missing}} were not mapped to a tidyGWAS column"
  )



  # finished ----------------------------------------------------------------
  dplyr::rename(tbl, !!!success)



}

count_matches <- function(cnames, fmt) {
  fmt_cols <- unname(unlist(fmt))
  sum(toupper(fmt_cols) %in% toupper(cnames))
}

match_template_cols <- function(fmt, cols) {
  cols_upper <- toupper(cols)
  matched <- purrr::map_chr(fmt, \(src_tmpl) {
    if (src_tmpl %in% cols) {
      return(src_tmpl)
    }
    idx <- match(toupper(src_tmpl), cols_upper)
    if (is.na(idx)) NA_character_ else cols[[idx]]
  })
  matched[!is.na(matched)]
}

find_match <- function(name, dict) {
  upper_name <- toupper(name)
  names(dict)[purrr::map_lgl(dict, \(potential_col_names) upper_name %in% potential_col_names)]
}

check_columns <- function(columns, df) {
  missing <- columns[!columns %in% colnames(df)]
  name_missing <- names(columns[!columns %in% colnames(df)])
  if (!rlang::is_empty(missing)) {
    cli::cli_abort(
      "Provided column name are missing from data.frame:
      {.arg {missing}} = {.arg {name_missing}}.
      {.arg {missing}} is not in {colnames(df)}
      "
    )
  }
}


