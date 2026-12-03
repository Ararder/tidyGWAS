# Pipeline output paths, standardization, disk writing, removal accounting, and metadata

setup_pipeline_paths <- function(outdir, filename, save_raw = TRUE) {
  if (missing(filename)) filename <- "raw"
  stopifnot("The provided output folder already exists" = !dir.exists(outdir))
  pipeline_info <- paste(outdir, "pipeline_info", sep = "/")
  dir.create(outdir, recursive = TRUE)
  dir.create(pipeline_info, recursive = TRUE)
  if (isTRUE(save_raw)) {
    dir.create(paste(outdir, "raw", sep = "/"))
  }

  list(
    "base" = outdir,
    "logfile" = paste0(outdir, "/tidyGWAS_logfile.txt"),
    "cleaned" = paste(outdir, "tidyGWAS_hivestyle", sep = "/"),
    "raw_sumstats" = paste0(outdir, "/raw/", filename, ".parquet"),
    "metadata" = paste0(outdir, "/metadata.yaml"),
    "updated_rsid" = paste(pipeline_info, "updated_rsid.parquet", sep = "/"),

    "removed_missing_alleles" =                  paste(pipeline_info, "removed_missing_alleles.parquet", sep = "/"),
    "removed_indels" =                           paste(pipeline_info, "removed_indels.parquet", sep = "/"),
    "removed_validate_indels" =                  paste(pipeline_info, "removed_validate_indels.parquet", sep = "/"),

    "removed_missing_critical" =                 paste(pipeline_info, "removed_missing_critical.parquet", sep = "/"),
    "removed_min_eaf" =                          paste(pipeline_info, "removed_min_eaf.parquet", sep = "/"),
    "removed_duplicates" =                       paste(pipeline_info, "removed_duplicates.parquet", sep = "/"),
    "removed_duplicates_post_norm" =             paste(pipeline_info, "removed_duplicates_post_norm.parquet", sep = "/"),

    "removed_invalid_rsid" =                     paste(pipeline_info, "removed_invalid_rsid.parquet", sep = "/"),
    "removed_validate_rsid" =                    paste(pipeline_info, "removed_validate_rsid_path.parquet", sep = "/"),
    "removed_validate_rsid_without_rsid" =       paste(pipeline_info, "removed_without_rsid.parquet", sep = "/"),
    "removed_duplications_chr_pos_in_rsid_col" = paste(pipeline_info, "removed_duplications_chr_pos_in_rsid_col.parquet", sep = "/"),

    "removed_validate_chr_pos" =                 paste(pipeline_info, "removed_validate_chr_pos_path.parquet", sep = "/"),

    "removed_no_dbsnp" =                         paste(pipeline_info, "removed_nodbsnp.parquet", sep = "/")
  )
}

restore_extra_columns <- function(main, extra_tbl, extra_columns) {
  if (is.null(extra_tbl)) {
    return(main)
  }

  collisions <- intersect(extra_columns, setdiff(colnames(main), "rowid"))
  if (length(collisions) > 0) {
    cli::cli_abort(
      "Cannot keep column(s) {.val {collisions}} because tidyGWAS creates output column(s) with the same name."
    )
  }

  dplyr::left_join(main, extra_tbl, by = "rowid")
}

standardize_column_order <- function(tbl, extra_columns = character()) {
  char_cols <- c("CHR", "EffectAllele", "OtherAllele")
  integer_cols <- c(
    "N",
    "CaseN",
    "ControlN",
    "EffectiveN",
    "POS_37",
    "POS_38",
    "rowid"
  )
  double <- c("B", "P", "EAF", "Z", "SE", "INFO")
  logical <- c("multi_allelic", "indel")

  first <- c("CHR", "POS_38", "POS_37", "RSID", "EffectAllele", "OtherAllele")
  second <- c(
    "B",
    "SE",
    "P",
    "EAF",
    "N",
    "CaseN",
    "ControlN",
    "EffectiveN",
    "Z",
    "INFO",
    "indel",
    "discrep_freq"
  )
  end <- c("rowid", "multi_allelic", "REF_37", "REF_38")

  out <- dplyr::select(
    tbl,
    dplyr::all_of(first),
    dplyr::any_of(second),
    dplyr::all_of(end),
    dplyr::all_of(extra_columns)
  )
  for (col in intersect(char_cols, colnames(out))) {
    if (!is.character(out[[col]]) || is.object(out[[col]])) out[[col]] <- as.character(out[[col]])
  }
  for (col in intersect(integer_cols, colnames(out))) {
    if (!is.integer(out[[col]]) || is.object(out[[col]])) out[[col]] <- as.integer(out[[col]])
  }
  for (col in intersect(double, colnames(out))) {
    if (!is.double(out[[col]]) || is.object(out[[col]])) out[[col]] <- as.double(out[[col]])
  }
  for (col in intersect(logical, colnames(out))) {
    if (!is.logical(out[[col]]) || is.object(out[[col]])) out[[col]] <- as.logical(out[[col]])
  }
  out
}

write_finished_tidyGWAS <- function(
    df,
    output_format,
    filepaths,
    extra_columns = character()
) {
  df <- standardize_column_order(df, extra_columns = extra_columns)

  if (output_format == "hivestyle") {
    if (nrow(df) == 0L) {
      dir.create(filepaths$cleaned, recursive = TRUE, showWarnings = FALSE)
      arrow::write_parquet(df, file.path(filepaths$cleaned, "part-0.parquet"))
    } else {
      arrow::write_dataset(dplyr::group_by(df, CHR), filepaths$cleaned)
    }
  } else if (output_format == "parquet") {
    arrow::write_parquet(
      df,
      paste(filepaths$base, "tidyGWAS_cleaned.parquet", sep = "/")
    )
  } else if (output_format == "csv") {
    arrow::write_csv_arrow(
      df,
      paste(filepaths$base, "tidyGWAS_cleaned.csv", sep = "/")
    )
  }
}

identify_removed_rows <- function(finished, filepaths, rows_start = NULL, start_ids = NULL) {
  start_ids <- if (!is.null(start_ids)) {
    start_ids
  } else if (!is.null(rows_start)) {
    seq_len(rows_start)
  } else {
    arrow::read_parquet(filepaths$raw_sumstats, col_select = "rowid")$rowid
  }
  if (anyDuplicated(finished$rowid) > 0L) {
    cli::cli_alert_danger(
      "WARNING: Duplicate rowid(s) detected in cleaned output ({sum(duplicated(finished$rowid))} extra rows). A join may have multiplied rows."
    )
  }
  removed_ids <- setdiff(start_ids, finished$rowid)

  files_in_dir <- list.files(
    paste0(filepaths$base, "/pipeline_info/"),
    pattern = "^removed_.*\\.parquet$",
    full.names = TRUE
  )

  if (length(files_in_dir) == 0L) {
    removed_rows_with_flags <- dplyr::tibble(rowid = integer(), reason = character())
  } else {
    removed_rows_with_flags <-
      files_in_dir |>
      purrr::set_names(base::basename) |>
      purrr::map(\(f) arrow::read_parquet(f, col_select = "rowid")) |>
      purrr::list_rbind(names_to = "reason") |>
      dplyr::select(rowid, reason) |>
      dplyr::mutate(reason = stringr::str_remove(reason, "removed_")) |>
      dplyr::mutate(reason = stringr::str_remove(reason, ".parquet"))
  }

  if (any(!removed_ids %in% removed_rows_with_flags$rowid)) {
    cli::cli_alert_danger(
      "WARNING: Could not track why some rows were removed. This means that some rows were removed
      that has not been accounted for. possibly unintended rows were removed."
    )
  }

  breakdown <-
    removed_rows_with_flags |>
    dplyr::filter(rowid %in% removed_ids) |>
    dplyr::count(reason)

  vec <- c(breakdown$n)
  names(vec) <- breakdown$reason
  cli::cli_h3("Listing final breakdown of removed rows: ")
  cli::cli_dl(vec)
}

write_tidyGWAS_metadata <- function(metadata, column_names_missing, column_names, filepaths) {
  cli::cli_inform("Saving metadata from analysis to {.file {filepaths$metadata}}")
  out_meta <- if (column_names_missing) metadata else c(metadata, column_names)
  yaml::write_yaml(out_meta, filepaths$metadata)
}
