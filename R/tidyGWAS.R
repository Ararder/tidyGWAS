utils::globalVariables(c(
  "chr_pos", "n", "n_chr_pos", "dup_rsid",
  ".data", "invalid_rsid", "new_rsid",
  "has_rsid", "head", "CHR_37", "POS_37",
  "reason", "filter_callback", "no_dbsnp_entry", "logfile",
  "alt_allele"
))

#' Execute validation and quality control of GWAS summmary statistics
#'
#' @description
#' `tidyGWAS()` performs a set of validations on input colummns, repairs missing
#' columns, and can add missing CHR/POS or RSID. In addition, CHR and POS is
#' standardised to GRCh38, with coordinates on GRCh37 added in as well.
#'
#' Briefly, `tidyGWAS()` updates RSID if possible using the
#' [refsnp-merged](https://ftp.ncbi.nih.gov/snp/latest_release/JSON/) file
#' from dbSNP. Each inputed column is then validated and coerced to
#' the correct type.
#'
#' If statistis such as `P`, `B` are missing, `tidyGWAS()` will attempt to impute
#' them if possible using [repair_stats()]
#'
#' Standard column names are assumed, BEFORE inputting into the function. This is
#' a deliberate decision as automatic parsing of some important column names
#' can be ambiguous For example, in some sumstats, A1 referes to effect allele,
#' while other formats use A1 as non-effect allele.
#'
#' @param tbl a `data.frame` or `character()` vector
#' @param dbsnp_path filepath to the dbSNP155 directory
#' @param ... pass additional arguments to [arrow::read_delim_arrow()], if tbl is a filepath.
#' @param output_dir filepath to a folder where tidyGWAS output will be stored.
#'   The folder should not yet exist. Note that the default argument is `tempfile()`,
#'   meaning that tidyGWAS output will not be saved by default over R sessions.
#' @param output_format How should the finished cleaned file be saved?
#'  * 'csv' corresponds to [arrow::write_csv_arrow()]
#'  * 'parquet' corresponds to [arrow::write_parquet()]
#'  * 'hivestyle' corresponds to [arrow::write_dataset()] split by `CHR`
#'
#' @param logfile Should messages be redirected to a logfile?
#' @param save_raw Should the raw parsed input be written to `raw/<filename>.parquet`?
#'  Defaults to `TRUE`. Set to `FALSE` to skip writing the raw parquet backup on
#'  large files; removal accounting still runs using in-memory row IDs.
#' @param column_names a named list of column names:
#' `list(RSID = "SNP", POS = "BP")`
#' @param CaseN manually input number of cases
#' @param ControlN manually input number of controls
#' @param N manually input sample size
#' @param est_ancestry Should [ancestry_comp()] be run at the end of tidyGWAS to
#' estimate the ancestry of the summary statistics?
#' @param impute_freq one of c("None", "EUR", "AMR", "AFR", "SAS", "EAS"). If None, no imputation is done.
#'  Otherwise precomputed alleles frequence from 1000KG, selected ancestry is used
#' @param impute_freq_file filepath to a .parquet file with custom allele frequencies.
#'  The file needs to be a tabular dataframe with columns RSID, EffectAllele, OtherAllele, EAF.
#'  EAF should correspond to the frequency of the EffectAllele.
#' @param min_EAF Apply a filter on allele frequency prior to applying the algorithm. Useful to speed up cleaning of very large files
#' @param flag_discrep_freq Should variants with allele frequency discrepancies be flagged?
#' @param impute_n Should N be imputed if it's missing?
#' @param allow_duplications Should duplicated variants be allowed? Useful if the munged sumstats are QTL sumstats
#' @param build If you are sure of what genome build ('37' or '38'), can be used to skip [infer_build()] and speed up computation
#' @param convert_p What value should be used for when P-value has been rounded to 0?
#' @param indel_strategy Should indels be kept or removed?
#' @param repair_cols Should any missing statistical columns be repaired if possible? calls [repair_stats()] if TRUE
#' @param keep_columns Should input columns that are not part of the tidyGWAS
#' standard format be retained in the cleaned output?
#' @param default_build If only RSID exists, the build cannot be inferred. Nonetheless,
#' tidyGWAS applies a filter on incompatible alleles with GRCh37/38. In such a case,
#' tidyGWAS needs to decide on which reference genome to compare alleles with.
#'
#' @return a [dplyr::tibble()]
#'
#' @export
#'
#' @examples \dontrun{
#' tidyGWAS(
#'   tbl = "path/to/GWAS_trait_X_.tsv.gz", logfile = TRUE,
#'   output_dir = "/store/GWAS/tidyGWAS/trait_X"
#'   )
#' }
tidyGWAS <- function(
    tbl,
    dbsnp_path,
    ...,
    column_names = NULL,
    output_format = c("hivestyle", "parquet", "csv"),
    output_dir = tempfile(),
    CaseN = NULL,
    ControlN = NULL,
    N = NULL,
    est_ancestry = FALSE,
    impute_freq = c("None", "EUR", "AMR", "AFR", "SAS", "EAS"),
    impute_freq_file = NULL,
    impute_n = FALSE,
    min_EAF = NULL,
    flag_discrep_freq = c("None", "EUR", "AMR", "AFR", "SAS", "EAS"),
    allow_duplications = FALSE,
    build = c("NA", "37", "38"),
    default_build = c("37", "38"),
    indel_strategy = c("keep", "qc", "remove"),
    convert_p = 2.225074e-308,
    repair_cols = TRUE,
    keep_columns = FALSE,
    logfile = FALSE,
    save_raw = TRUE
) {
  rlang::check_required(tbl)
  rlang::check_required(dbsnp_path)
  output_format <- rlang::arg_match(output_format)
  impute_freq <- rlang::arg_match(impute_freq)
  flag_discrep_freq <- rlang::arg_match(flag_discrep_freq)
  build <- rlang::arg_match(build)
  default_build <- rlang::arg_match(default_build)
  indel_strategy <- rlang::arg_match(indel_strategy)

  validate_tidyGWAS_args(
    tbl = tbl, dbsnp_path = dbsnp_path,
    output_dir = output_dir,
    CaseN = CaseN, ControlN = ControlN, N = N,
    est_ancestry = est_ancestry, impute_freq = impute_freq,
    impute_freq_file = impute_freq_file, min_EAF = min_EAF,
    allow_duplications = allow_duplications,
    convert_p = convert_p,
    repair_cols = repair_cols, keep_columns = keep_columns,
    logfile = logfile, save_raw = save_raw
  )

  # Part 1: Input parse & column standardization ------------------------------
  cli::cli_inform("Parsing input summary statistics...")
  parsed <- parse_input(tbl, ...)
  tbl <- parsed$tbl
  rows_start <- nrow(tbl)
  start_ids <- tbl$rowid
  filepaths <- setup_pipeline_paths(output_dir, parsed$filename, save_raw = save_raw)

  if (isTRUE(logfile)) {
    cli::cli_alert_info("Output is redirected to logfile: {.file {filepaths$logfile}}")
    withr::local_message_sink(filepaths$logfile)
    withr::local_output_sink(filepaths$logfile)
  }

  start_time <- Sys.time()
  cli::cli_h1("Running {.pkg tidyGWAS {utils::packageVersion('tidyGWAS')}}")
  cli::cli_inform("Starting at {start_time}")
  cli::cli_inform("with {rows_start} rows in input data.frame")
  cli::cli_alert_info("Saving output in folder: {.file {filepaths$base}}")

  if (isTRUE(save_raw)) {
    arrow::write_parquet(tbl, filepaths$raw_sumstats)
  }

  prep <- prepare_input_columns(
    tbl = tbl,
    column_names = column_names,
    keep_columns = keep_columns,
    CaseN = CaseN,
    ControlN = ControlN,
    N = N
  )
  tbl <- prep$tbl

  # Part 2: Filter, validate, align to dbSNP, and repair stats ----------------
  tbl <- filter_min_eaf(tbl, min_EAF, filepaths)

  cli::cli_h2("1) Scanning for rows with NA in critical columns")
  if (all(c("RSID", "CHR", "POS") %in% colnames(tbl))) {
    tbl$RSID <- NULL
    critical_cols <- c("CHR", "POS", "EffectAllele", "OtherAllele")
  } else if ("RSID" %in% colnames(tbl) && !all(c("CHR", "POS") %in% colnames(tbl))) {
    critical_cols <- c("RSID", "EffectAllele", "OtherAllele")
  } else {
    critical_cols <- c("CHR", "POS", "EffectAllele", "OtherAllele")
  }
  tbl <- remove_rows_with_na(tbl, critical_cols, filepath = filepaths$removed_missing_critical)

  if (allow_duplications) {
    cli::cli_alert_warning("Skipping the check for duplicated variants, as `allow_duplications` is set to TRUE")
  } else {
    cli::cli_h2("2) Scanning for rows with duplications")
    tbl <- remove_duplicates(tbl, columns = critical_cols, filepath = filepaths$removed_duplicates)
  }

  if ("RSID" %in% colnames(tbl)) {
    tbl$RSID <- trimws(as.character(tbl$RSID))
  }

  cli::cli_h2("3) Scanning for indels")
  indel_split <- detect_indels(
    tbl,
    indel_strategy = indel_strategy,
    filepaths = filepaths,
    convert_p = convert_p,
    dbsnp_path = dbsnp_path
  )
  indels <- if (nrow(indel_split$indels) == 0L) NULL else indel_split$indels
  tbl <- indel_split$main

  chr_pos_available <- all(c("CHR", "POS") %in% colnames(tbl))
  aligned <- if (chr_pos_available) {
    process_chrpos_track(
      tbl,
      build = build,
      default_build = default_build,
      dbsnp_path = dbsnp_path,
      filepaths = filepaths,
      convert_p = convert_p,
      allow_duplications = allow_duplications
    )
  } else {
    process_rsid_track(
      tbl,
      build = build,
      default_build = default_build,
      dbsnp_path = dbsnp_path,
      filepaths = filepaths,
      convert_p = convert_p,
      allow_duplications = allow_duplications
    )
  }

  main <- merge_indels_and_flag_multiallelic(aligned$main, indels, aligned$inferred_build)

  if (repair_cols) {
    cli::cli_h2("6) Repairing missings statistics columns if possible")
    main <- repair_stats(
      main,
      dbsnp_path = dbsnp_path,
      impute_freq = impute_freq,
      impute_freq_file = impute_freq_file,
      impute_n = impute_n
    )
  }

  # Part 3 (optional): Downstream QC / ancestry + Output ----------------------
  if (est_ancestry) {
    if (!"EAF" %in% colnames(main)) {
      cli::cli_abort("Cannot run `est_ancestry = TRUE` without an {.field EAF} column. Supply EAF or set `impute_freq`.")
    }
    if (nrow(main) == 0L) {
      cli::cli_warn("Skipping ancestry composition estimation because 0 variants survived QC.")
    } else {
      cli::cli_h2("Estimating ancestry composition")
      anc_res <- ancestry_comp(main, dbsnp_path)
      data.table::fwrite(anc_res, fs::path(filepaths$base, "ancestry_estimates.tsv"), sep = "\t")
      cli::cli_inform("printing top five ancestries")
      cli::cat_print(utils::head(anc_res))
    }
  }

  identify_removed_rows(
    dplyr::select(main, rowid),
    filepaths,
    rows_start = rows_start,
    start_ids = start_ids
  )

  if (flag_discrep_freq != "None") {
    if (!"EAF" %in% colnames(main)) {
      cli::cli_abort("Cannot run `flag_discrep_freq` without an {.field EAF} column. Supply EAF or set `impute_freq`.")
    }
    cli::cli_h2("7) Adding allele frequency discrepancies flag")
    main <- add_freq_diff_flag(main, flag_discrep_freq, dbsnp_path)
  }

  main <- restore_extra_columns(main, prep$extra_tbl, prep$extra_columns)
  main <- standardize_column_order(main, extra_columns = prep$extra_columns)

  write_finished_tidyGWAS(
    df = main,
    output_format = output_format,
    filepaths = filepaths,
    extra_columns = prep$extra_columns
  )

  fmt <- prettyunits::pretty_dt(Sys.time() - start_time)
  cli::cli_h1("Finished tidyGWAS")
  cli::cli_alert_info("A total of {rows_start - nrow(main)} rows were removed")
  cli::cli_alert_info("Total running time: {fmt}")

  metadata <- list(
    date = as.character(Sys.Date()),
    tidyGWAS_version = as.character(utils::packageVersion("tidyGWAS")),
    rows_start = rows_start,
    rows_end = nrow(main),
    basename = parsed$filename,
    raw_md5 = parsed$md5,
    dbsnp_path = dbsnp_path,
    output_format = output_format,
    build = build,
    outdir = output_dir,
    impute_freq = impute_freq,
    impute_n = impute_n,
    convert_p = convert_p,
    indel_strategy = indel_strategy,
    repair_cols = repair_cols,
    keep_columns = keep_columns,
    logfile = logfile,
    save_raw = save_raw,
    default_build = default_build,
    inferred_build = aligned$inferred_build,
    study_ControlN = ControlN,
    study_N = N,
    study_CaseN = CaseN
  )
  write_tidyGWAS_metadata(metadata, missing(column_names), column_names, filepaths)

  main
}

# Internal orchestrator helpers -----------------------------------------------

validate_tidyGWAS_args <- function(
    tbl, dbsnp_path, output_dir,
    CaseN, ControlN, N, est_ancestry, impute_freq, impute_freq_file,
    min_EAF, allow_duplications, convert_p, repair_cols, keep_columns, logfile,
    save_raw = TRUE,
    call = rlang::caller_env()
) {
  (rlang::is_scalar_character(tbl) | "data.frame" %in% class(tbl)) ||
    cli::cli_abort("tbl must be a character vector with length 1, or a data.frame", call = call)
  rlang::is_scalar_character(dbsnp_path) ||
    cli::cli_abort("dbsnp_path must be a single character string", call = call)
  file.exists(dbsnp_path) ||
    cli::cli_abort("The dbsnp_path provided does not exist", call = call)

  if (!is.null(CaseN)) stopifnot(rlang::is_scalar_integerish(CaseN))
  if (!is.null(ControlN)) stopifnot(rlang::is_scalar_integerish(ControlN))
  if (!is.null(N)) stopifnot(rlang::is_scalar_integerish(N))
  rlang::is_scalar_logical(est_ancestry) ||
    cli::cli_abort("est_ancestry must be one of `TRUE` or `FALSE", call = call)

  if (!is.null(impute_freq_file) && impute_freq != "None") {
    cli::cli_abort(
      "If `impute_freq_file` is provided, `impute_freq` must be `None`.
      Impute_freq is used to add allele frequency from the provided 1000kg reference files.
      impute_freq_file is used to pass a custom file - Using both are imcompatible.",
      call = call
    )
  }
  if (!is.null(impute_freq_file)) {
    stopifnot(rlang::is_scalar_character(impute_freq_file) && file.exists(impute_freq_file))
  }

  if (!is.null(min_EAF)) {
    if (!rlang::is_scalar_double(min_EAF) || !is.finite(min_EAF)) {
      cli::cli_abort("{.arg min_EAF} must be a single finite double.", call = call)
    }
    if (min_EAF <= 0 || min_EAF >= 0.5) {
      cli::cli_abort("{.arg min_EAF} must be strictly between 0 and 0.5 (0 < min_EAF < 0.5).", call = call)
    }
  }

  if (!(rlang::is_scalar_double(convert_p) || rlang::is_scalar_integer(convert_p)) ||
      !is.finite(convert_p) || convert_p < 0 || convert_p > 1) {
    cli::cli_abort("{.arg convert_p} must be a single finite number in [0, 1].", call = call)
  }
  stopifnot(rlang::is_bool(repair_cols))
  stopifnot(rlang::is_bool(keep_columns))
  stopifnot(rlang::is_bool(allow_duplications))
  stopifnot("logfile can only be TRUE or FALSE" = rlang::is_bool(logfile))
  stopifnot("save_raw can only be TRUE or FALSE" = rlang::is_bool(save_raw))
  stopifnot("The `output_dir` specified already exists" = !dir.exists(output_dir))

  invisible(TRUE)
}

empty_aligned_tbl <- function(tbl = NULL) {
  base <- dplyr::tibble(
    CHR = character(),
    POS_38 = integer(),
    POS_37 = integer(),
    RSID = character(),
    EffectAllele = character(),
    OtherAllele = character(),
    REF_37 = character(),
    REF_38 = character(),
    rowid = integer(),
    no_dbsnp_entry = logical(),
    incompat_alleles = logical()
  )
  if (is.null(tbl)) {
    return(base)
  }

  drop_cols <- c(colnames(base), "POS", "OR")
  extra_cols <- setdiff(colnames(tbl), drop_cols)
  if ("OR" %in% colnames(tbl) && !"B" %in% extra_cols) {
    extra_cols <- c("B", extra_cols)
  }
  double_cols <- c("B", "SE", "P", "EAF", "Z", "INFO")
  integer_cols <- c("N", "CaseN", "ControlN", "EffectiveN")

  for (col in extra_cols) {
    base[[col]] <- if (col %in% double_cols) {
      double()
    } else if (col %in% integer_cols) {
      integer()
    } else {
      tbl[[col]][0L]
    }
  }
  base
}

process_chrpos_track <- function(
    tbl, build, default_build, dbsnp_path, filepaths, convert_p, allow_duplications = FALSE
) {
  cli::cli_h3("4) Validating columns")
  main_callback <- make_callback(filepaths$removed_validate_chr_pos)
  tbl <- validate_sumstat(tbl, filter_func = main_callback, convert_p = convert_p)

  if (nrow(tbl) == 0L) {
    inferred_build <- if (build == "NA") default_build else build
    main <- apply_dbsnp_filter(empty_aligned_tbl(tbl), filepaths)
    return(list(main = main, inferred_build = inferred_build))
  }

  cli::cli_h3("5) Adding RSID based on CHR:POS. Adding dbSNP based QC flags")
  inferred_build <- if (build == "NA") infer_build(tbl, dbsnp_path = dbsnp_path) else build

  main <- repair_ids(tbl, build = inferred_build, dbsnp_path = dbsnp_path)
  main <- apply_dbsnp_filter(main, filepaths)

  if (!allow_duplications && nrow(main) > 0L) {
    main <- remove_duplicates(
      main,
      columns = c("CHR", "POS_38", "EffectAllele", "OtherAllele"),
      filepath = filepaths$removed_duplicates_post_norm
    )
  }

  list(main = main, inferred_build = inferred_build)
}

process_rsid_track <- function(
    tbl, build, default_build, dbsnp_path, filepaths, convert_p, allow_duplications
) {
  effective_build <- if (build == "NA") default_build else build
  tbl <- dplyr::select(tbl, -dplyr::any_of(c("CHR", "POS")))
  orig_tbl <- tbl
  tbl <- update_rsid(tbl, dbsnp_path = dbsnp_path, filepath = filepaths$updated_rsid)

  rsid_split <- validate_rsid(tbl, filepath = filepaths$removed_invalid_rsid)
  without_rsid <- rsid_split$without_rsid
  tbl <- rsid_split$main

  if (nrow(tbl) > 0L) {
    cli::cli_h3("4a) Validating columns with a valid RSID")
    cli::cli_inform("Number of rows with valid RSID: {nrow(tbl)}")
    main_callback <- make_callback(filepaths$removed_validate_rsid)
    tbl <- validate_sumstat(tbl, filter_func = main_callback, convert_p = convert_p)
  }

  if (!is.null(without_rsid) && nrow(without_rsid) > 0L) {
    cli::cli_h3("4b) Validating columns with CHR:POS in RSID column")
    cli::cli_inform("Number of rows with CHR:POS in RSID column: {nrow(without_rsid)}")
    without_rsid_callback <- make_callback(filepaths$removed_validate_rsid_without_rsid)
    without_rsid <- validate_sumstat(without_rsid, filter_func = without_rsid_callback, convert_p = convert_p)
  }

  if (build == "NA" && !is.null(without_rsid) && nrow(without_rsid) > 0L) {
    effective_build <- infer_build(without_rsid, dbsnp_path = dbsnp_path)
    if (nrow(tbl) > 0L && effective_build != default_build) {
      cli::cli_warn(
        paste0(
          "CHR:POS entries in {.field RSID} inferred genome build GRCh{effective_build} ",
          "(differing from {.arg default_build} = {.val {default_build}}). ",
          "Aligning the entire RSID track to GRCh{effective_build} to avoid split-build alignment."
        )
      )
    }
  }

  main <- NULL
  if (nrow(tbl) > 0L) {
    main <- repair_ids(tbl, dbsnp_path = dbsnp_path, repair = "pos", build = effective_build)
  }

  if (!is.null(without_rsid) && nrow(without_rsid) > 0L) {
    without_rsid <- repair_ids(without_rsid, dbsnp_path = dbsnp_path, repair = "rsid", build = effective_build)
    main <- dplyr::bind_rows(main, without_rsid)
  }

  if (is.null(main)) {
    main <- empty_aligned_tbl(orig_tbl)
  }

  main <- apply_dbsnp_filter(main, filepaths)

  if (allow_duplications) {
    cli::cli_alert_warning(
      "Skipping the check for duplicated variants.
      This means that variants with CHR:POS in RSID columns are allowed to have the same RSID as existing RSIDs in the dataset.
      Change this by setting `allow_duplications` to FALSE"
    )
  } else {
    cli::cli_h3("6) Scanning for rows with duplications")
    main <- remove_duplicates(
      main,
      columns = c("CHR", "POS_38", "EffectAllele", "OtherAllele"),
      filepath = filepaths$removed_duplications_chr_pos_in_rsid_col
    )
  }

  list(main = main, inferred_build = effective_build)
}

merge_indels_and_flag_multiallelic <- function(main, indels, inferred_build) {
  if (!is.null(indels)) {
    if ("POS" %in% colnames(indels)) {
      renamed_pos <- list("POS")
      names(renamed_pos) <- paste0("POS_", inferred_build)
      indels <- dplyr::rename(indels, !!!renamed_pos)
    }
    main <- dplyr::bind_rows(
      dplyr::mutate(main, indel = FALSE),
      dplyr::mutate(indels, indel = TRUE)
    )
  } else {
    main$indel <- FALSE
  }

  flag_duplicates(main, column = "rsid") |>
    dplyr::rename(multi_allelic = dup_rsid)
}
