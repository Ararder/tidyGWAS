utils::globalVariables(c(
  "RSID", "POS", "CHR", "EffectAllele", "OtherAllele",
  "seqnames", "pos", "RefSNP_id", "ref_allele", "alt_alleles","REF_38",
  "a1_is_ref", "a2_is_ref","incompat_alleles", "rowid", "RSID.x", "POS_38", ":=", "RSID.y","convert_p"
  ))



#' Infer what genome build a GWAS summary statistics file is on.
#' @inheritParams tidyGWAS
#' @param n_snps number of snps to check CHR and POS for
#'
#' @return either "37" or "38"
#' @export
#'
#' @examples \dontrun{
#' genome_build <- infer_build(gwas_sumstats)
#' }
infer_build <- function(tbl, dbsnp_path, n_snps = 10000) {
  stopifnot("Need 'CHR' and 'POS' in tbl" = all(c("CHR", "POS") %in% colnames(tbl)))
  if (nrow(tbl) == 0L) {
    cli::cli_warn("0 rows provided to `infer_build()`; defaulting inferred build to {.val 38}.")
    return("38")
  }
  cli::cli_alert_info("Inferring build by matching {n_snps} rows to GRCh37 and GRCh38")

  # try with only CHR 21 (smallest chrom, so much faster)
  subset <- dplyr::slice_sample(dplyr::filter(tbl, CHR == "21"), n = {{ n_snps }})
  if(nrow(subset) != n_snps) subset <- dplyr::slice_sample(tbl, n = {{ n_snps }})

  b38 <- map_to_dbsnp(tbl = subset, build = "38", dbsnp_path = dbsnp_path)
  b37 <- map_to_dbsnp(tbl = subset, build = "37", dbsnp_path = dbsnp_path)

  if (nrow(b37) == 0L && nrow(b38) == 0L) {
    cli::cli_warn(
      "0 sampled SNPs matched either GRCh37 or GRCh38 in dbSNP; defaulting inferred build to {.val 38}."
    )
  }
  if (nrow(b37) > nrow(b38)) build <- "37" else build <- "38"
  cli::cli_inform("{nrow(b38)} snps matched GRCh38, {nrow(b37)} for GRCh37, inferring build to be {build}")

  build


}


# workhorse of performing joins between the ~1 billion rows of dbSNP and summary statistics to be clenaed
map_to_dbsnp <- function(tbl, dbsnp_path, build = c("NA", "37", "38")) {


  rlang::check_required(tbl)
  rlang::check_required(dbsnp_path)
  build <- rlang::arg_match(build)


  if(!dplyr::is.tbl(tbl)) tbl <- dplyr::tibble(tbl)
  stopifnot("Cannot map 0 length tibble to dbsnp" = nrow(tbl) > 0)




  dset <- arrow::open_dataset(paste0(dbsnp_path, "/v155"))


  # join with dbsnp ----------------------------------------------------------
  if(build == "NA") {
    stopifnot("When mapping with RSID, RSID needs to present" = "RSID" %in% colnames(tbl))
    stopifnot(is.character(tbl$RSID))

    # RSID is stored as integer with "rs" suffix removed for better performance
    tbl$RSID <- as.integer(stringr::str_sub(tbl$RSID, start = 3))

    # batching by CHR gives SIGNIFICANTLY better performance even though we check ALL rows against each chromosome
    chrom <- c(1:22, "X", "Y", "MT")

    res <-
      purrr::map(chrom, \(chrom) dplyr::filter(dset, CHR == {{ chrom }} & RSID %in% tbl$RSID) |> dplyr::collect()) |>
      purrr::list_rbind()


  } else {

    stopifnot("'CHR' and 'POS' need to be present in tbl" =  all(c("CHR", "POS") %in% colnames(tbl)))
    tbl$CHR <- as.character(tbl$CHR)
    tbl$POS <- as.integer(tbl$POS)

    # we remove variants that do not have the same chromosome across builds - therefore we can use CHR_38 regardless of build
    if(build == "37")
      res <-
      split(tbl, tbl$CHR) |>
      purrr::imap(\(df, chrom) dplyr::filter(dset, CHR == {{ chrom }} & POS_37 %in% df$POS) |> dplyr::collect()) |>
      purrr::list_rbind()
    else {
      res <-
        split(tbl, tbl$CHR) |>
        purrr::imap(\(df, chrom) dplyr::filter(dset, CHR == {{ chrom }} & POS_38 %in% df$POS) |> dplyr::collect()) |>
        purrr::list_rbind()

    }

  }



  res |>
    dplyr::mutate(RSID = stringr::str_c("rs", RSID)) |>
    # ensure correct types
    dplyr::mutate(
      dplyr::across(c("CHR", "REF_38", "ALT_38", "REF_37", "ALT_37"), as.character),
      POS_37 = as.integer(POS_37),
      POS_38 = as.integer(POS_38)
    )



}








#' Augment a data.frame with information from dbSNP
#'
#' @param tbl a [dplyr::tibble()] with columns CHR, POS, EffectAllele, OtherAllele
#' or RSID, EffectAllele, OtherAllele2.
#' @param repair "rsid" to repair RSID, "pos" to repair CHR and POS
#' @param build used if repair = "rsid" to specify genome build
#' @param dbsnp_path path to the directory containing the dbSNP dataset
#'
#' @return a [dplyr::tibble()] with added columns CHR, POS_37, POS_38 RSID, REF_37, ALT_37, REF_38, ALT_38, no_dbsnp_entry, incompat_alleles
#' @export
#'
#' @examples \dontrun{
#' repair_ids(gwas_sumstats, repair = "rsid", build = "38", dbsnp_path = "/path/to/dbsnp")
#' }
repair_ids <- function(tbl, repair = c("rsid", "pos"), build = c("NA", "37", "38"), dbsnp_path) {
  repair <- rlang::arg_match(repair)
  build <- rlang::arg_match(build)
  rlang::check_required(dbsnp_path)
  if (!"rowid" %in% colnames(tbl)) tbl$rowid <- seq_len(nrow(tbl))

  if(repair == "rsid") {
    tbl <- dplyr::select(tbl, -dplyr::any_of("RSID"))
    if(build == "NA") build <- infer_build(tbl, dbsnp_path = dbsnp_path)
    merge_cols <- c("CHR", paste0("POS_", build))
    cols_for_allele_check <- c("CHR", paste0("POS_", build), "RSID", "REF_37", "REF_38")
    dbsnp <- map_to_dbsnp(tbl, build = build, dbsnp_path = dbsnp_path)

    new_name <- paste0("POS_", build)
    tbl <- dplyr::rename(tbl, {{ new_name }} := "POS")
  } else {
    merge_cols <- c("RSID")
    # if matching by RSID, there is no concept of genome build. However,
    # there's a subset of entries where dbSNP ref allele differs by build.
    # most GWASes are still on GRCh37, so default to "37" when build is "NA"
    if (build == "NA") build <- "37"
    tbl <- dplyr::select(tbl, -dplyr::any_of(c("CHR", "POS"))) |>
      dplyr::mutate(RSID = tolower(trimws(as.character(RSID))))
    dbsnp <- map_to_dbsnp(tbl = tbl, dbsnp_path = dbsnp_path)

  }

  # append CHR/POS or RSID
  tbl <-
    dplyr::left_join(
      tbl,
      dplyr::select(dbsnp, dplyr::all_of(c("CHR", "POS_38", "POS_37", "RSID", "REF_37", "REF_38"))),
      by = merge_cols
    ) |>
    # merge_cols can be either length 1 or 2 depending on matching by rsid or CHR-POS
    dplyr::mutate(no_dbsnp_entry = dplyr::if_else(is.na(REF_38), TRUE, FALSE))




  flags <- check_incompat_alleles(tbl, dbsnp_df = dbsnp, build = build)

  # Flip non-palindromic reverse-strand alleles to forward strand so downstream
  # EAF matching and reference alignment work consistently.
  if (any(flags$strand_flipped)) {
    is_flipped <- tbl$rowid %in% flags$rowid[flags$strand_flipped]
    flipped_sub <- strand_flip(tbl[is_flipped, , drop = FALSE])
    tbl$EffectAllele[is_flipped] <- flipped_sub$EffectAllele
    tbl$OtherAllele[is_flipped] <- flipped_sub$OtherAllele
  }

  # merge in flag
  dplyr::left_join(tbl, dplyr::select(flags, dplyr::all_of(c("rowid", "incompat_alleles"))), by = "rowid")

}


check_incompat_alleles <- function(tbl, dbsnp_df, build = c("37", "38")) {

  build <- rlang::arg_match(build)
  req_cols1 <- c("rowid", "EffectAllele", "OtherAllele", "RSID")
  stopifnot("Missing mandatory columns from tbl" = all(req_cols1 %in% colnames(tbl)))
  req_cols <- c("RSID", "CHR","POS_37","POS_38", "REF_38", "REF_37", "ALT_37", "ALT_38")
  stopifnot("Missing mandatory columns from dbsnp_df" = all(req_cols %in% colnames(dbsnp_df)))

  if(build == "37") {
    dbsnp_cols <- c("CHR", "POS" = "POS_37", "RSID", "ref_allele" = "REF_37", "alt_alleles" = "ALT_37")
  } else {
    dbsnp_cols <- c("CHR", "POS" = "POS_38", "RSID", "ref_allele" = "REF_38", "alt_alleles" = "ALT_38")
  }


  # correct cols
  tbl <- dplyr::select(tbl, dplyr::all_of(c("rowid", "RSID", "EffectAllele", "OtherAllele")))

  # handle multi-allelics
  dbsnp_df <- dplyr::select(dbsnp_df, dplyr::all_of(dbsnp_cols)) |>
    # multi-allelic SNPs into separate rows
    tidyr::separate_longer_delim(alt_alleles, delim =",")



  # check that EffectAllele and OtherAllele is either REF/ALT, or ALT/REF
  no_strand_flip <- flag_incompat_alleles(tbl, dbsnp_df)
  failed <- dplyr::anti_join(tbl, no_strand_flip, by = "rowid")
  strand_flipped_rows <- flag_incompat_alleles(strand_flip(failed), dbsnp_df)
  flipped_ids <- unique(strand_flipped_rows$rowid)
  matched_ids <- unique(c(no_strand_flip$rowid, flipped_ids))

  cli::cli_alert_info(
    "{length(flipped_ids)} rows had EffectAllele and OtherAllele not matching dbSNP REF/ALT alleles, but matched after strand-flipping"
  )

  # finished ----------------------------------------------------------------
  dplyr::mutate(
    tbl,
    incompat_alleles = !rowid %in% matched_ids,
    strand_flipped = rowid %in% flipped_ids
  ) |>
    dplyr::select(dplyr::all_of(c("rowid", "incompat_alleles", "strand_flipped")))


}

# -------------------------------------------------------------------------


flag_incompat_alleles <- function(tbl, dbsnp_df) {
  # if input contains
  dplyr::inner_join(tbl, dbsnp_df, by = "RSID", relationship = "many-to-many") |>
    dplyr::mutate(
      a1_is_ref = dplyr::if_else(EffectAllele == ref_allele & OtherAllele == alt_alleles, TRUE, FALSE),
      a2_is_ref = dplyr::if_else(OtherAllele == ref_allele & EffectAllele == alt_alleles, TRUE, FALSE),
    ) |>
    dplyr::mutate(incompat_alleles = dplyr::if_else(a1_is_ref | a2_is_ref, FALSE, TRUE)) |>
    dplyr::select(-a1_is_ref, -a2_is_ref, -ref_allele, -alt_alleles) |>
    dplyr::filter(!incompat_alleles)
}

update_rsid <- function(tbl, filepath, dbsnp_path) {
  if (nrow(tbl) == 0L) {
    return(tbl)
  }

  tbl <- dplyr::mutate(
    tbl,
    RSID = trimws(as.character(RSID)),
    RSID = dplyr::if_else(grepl("^rs", RSID, ignore.case = TRUE), tolower(RSID), RSID)
  )
  dset <- arrow::open_dataset(paste(
    dbsnp_path,
    "refsnp-merged/part-0.parquet",
    sep = "/"
  ))
  updates <- dplyr::select(tbl, dplyr::all_of(c("rowid", "RSID"))) |>
    dplyr::semi_join(dset, y = _, by = c("old_RSID" = "RSID")) |>
    dplyr::collect()

  rsid_info <-
    dplyr::left_join(tbl, updates, by = c("RSID" = "old_RSID")) |>
    dplyr::mutate(
      new_RSID = dplyr::if_else(!is.na(RSID.y), RSID.y, RSID),
      old_RSID = dplyr::if_else(!is.na(RSID.y), RSID, NA_character_)
    ) |>
    dplyr::select(rowid, RSID = new_RSID, old_RSID, -RSID.y)

  tbl <- dplyr::inner_join(
    dplyr::select(tbl, -RSID),
    rsid_info,
    by = "rowid"
  ) |>
    dplyr::select(-old_RSID)

  updated_rows <- sum(!is.na(rsid_info$old_RSID))

  if (updated_rows > 0) {
    cli::cli_alert_success("{updated_rows} rows with updated RSID")
    cli::cli_li("{.file {filepath}}")
    arrow::write_parquet(dplyr::filter(rsid_info, !is.na(old_RSID)), filepath)
  } else {
    cli::cli_li("Found no RSIDs that has been merged")
  }

  tbl
}

apply_dbsnp_filter <- function(tbl, filepaths) {
  before_filters <- tbl
  tbl <- dplyr::filter(tbl, !no_dbsnp_entry & !incompat_alleles) |>
    dplyr::select(-dplyr::all_of(c("no_dbsnp_entry", "incompat_alleles")))

  removed_no_dbsnp <- dplyr::anti_join(before_filters, tbl, by = "rowid")
  if (nrow(removed_no_dbsnp) > 0) {
    cli::cli_alert_warning(
      "Removed {nrow(removed_no_dbsnp)} rows with no dbSNP entry or with incompat alleles"
    )
    cli::cli_inform("{.file {filepaths$removed_no_dbsnp}}")
    arrow::write_parquet(removed_no_dbsnp, filepaths$removed_no_dbsnp)
  }

  tbl
}






