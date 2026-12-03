utils::globalVariables(c("CHR_38","ALT"))
map_indels_dbsnp <- function(tbl, by = "chr:pos", dbsnp_path) {

  p1 <- fs::path(dbsnp_path, "dbSNP157_indels", "37")
  p2 <- fs::path(dbsnp_path, "dbSNP157_indels", "38")
  cli::cli_h2("Attempting to align indels to reference data..")
  file.exists(p1) || cli::cli_abort("Could not find the expected indel reference data. Have you updated the reference data?")
  file.exists(p2) || cli::cli_abort("Could not find the expected indel reference data. Have you updated the reference data?")
  dset_37 <- arrow::open_dataset(p1)
  dset_38 <- arrow::open_dataset(p2)

  if (by == "rsid") {
    id  <- "RSID"
    tbl <- dplyr::select(tbl, -dplyr::any_of(c("CHR", "POS"))) |>
      dplyr::mutate(RSID = tolower(trimws(as.character(RSID))))

    # aligning to both builds
    cli::cli_inform("Getting information on GRCh37")
    ref_37 <- match_by(tbl, "RSID", dset_37)
    cli::cli_inform("Getting information on GRCh38")
    ref_38 <- match_by(tbl, "RSID", dset_38)



    ref <- dplyr::inner_join(
      ref_37, ref_38,
      by = c("RSID", "EffectAllele", "OtherAllele"),
      suffix = c("_37", "_38"),
      relationship = "many-to-many"
    ) |>
      dplyr::filter(!is.na(CHR_37) & !is.na(CHR_38) & CHR_37 == CHR_38) |>
      dplyr::rename(CHR = CHR_38) |>
      dplyr::select(-dplyr::any_of(c("CHR_37"))) |>
      dplyr::arrange(
        dplyr::desc(.data[["REF_37"]] == .data[["REF_38"]]),
        CHR,
        POS_38,
        POS_37
      ) |>
      dplyr::distinct(RSID, EffectAllele, OtherAllele, .keep_all = TRUE)

    merged <- dplyr::inner_join(
      tbl, ref,
      by = c("RSID", "EffectAllele", "OtherAllele"),
      relationship = "many-to-one"
    )



  } else {

    tbl <- dplyr::select(tbl, -dplyr::any_of(c("RSID")))
    build <- get_build(tbl, dbsnp_path)

    if(build == "37") {
      dset <- dset_37
      other_path <- dset_38
    } else {
      dset <- dset_38
      other_path <- dset_37
    }
    other_build <- ifelse(build == "38", "37", "38")

    cli::cli_inform("Getting information on GRCh {build}")
    ref_data <- match_by(tbl, c("CHR", "POS"), dset)

    cli::cli_inform("Getting information on GRCh {other_build}")
    other_b <- match_by(
      dplyr::select(ref_data, CHR, RSID, OtherAllele, EffectAllele),
      c("CHR", "RSID"),
      other_path
    )
    suffix <- c(paste0("_", build), paste0("_", other_build))
    pos_b <- paste0("POS_", build)
    pos_other <- paste0("POS_", other_build)

    # Require same chromosome in both builds and deduplicate to strictly many-to-one
    ref <- dplyr::inner_join(
      ref_data, other_b,
      by = c("CHR", "RSID", "EffectAllele", "OtherAllele"),
      suffix = suffix,
      relationship = "many-to-many"
    ) |>
      dplyr::filter(!is.na(CHR)) |>
      dplyr::arrange(
        dplyr::desc(.data[["REF_37"]] == .data[["REF_38"]]),
        RSID,
        .data[[pos_other]]
      ) |>
      dplyr::distinct(
        dplyr::across(dplyr::all_of(c("CHR", pos_b, "EffectAllele", "OtherAllele"))),
        .keep_all = TRUE
      )

    join_by_cols <- stats::setNames(
      c("CHR", pos_b, "EffectAllele", "OtherAllele"),
      c("CHR", "POS", "EffectAllele", "OtherAllele")
    )
    merged <-
      dplyr::inner_join(tbl, ref, by = join_by_cols, relationship = "many-to-one") |>
      dplyr::rename_with(\(x) pos_b, "POS")


  }

  cli::cli_alert_info(
    "Removed a total of {nrow(tbl) - nrow(merged)} variants.
		Possible reasons for removal:
		(1) Could not find a match in dbSNP
		(2) Different chromosomes across builds
		(3) Not present in both builds"
  )

  merged

}




match_by <- function(tbl, vec, dset) {

  vec <- c(vec, "REF", "ALT")

  ref_ALT_EFF <- dset |>
    dplyr::semi_join(
      dplyr::rename(tbl, REF = OtherAllele, ALT = EffectAllele),
      by = vec
    ) |>
    dplyr::collect()


  ref_REF_EFF <- dset |>
    dplyr::semi_join(
      dplyr::rename(tbl, REF=EffectAllele, ALT = OtherAllele),
      by = vec
    ) |>
    dplyr::collect()


  cli::cli_inform("Found {nrow(ref_ALT_EFF)} matches using ALT as EffectAllele, and {nrow(ref_REF_EFF)} matches using REF as EffectAllele")
  alt_eff <- dplyr::mutate(ref_ALT_EFF, tmp = REF) |>
    dplyr::rename(EffectAllele = ALT, OtherAllele = REF) |>
    dplyr::rename(REF = tmp)

  ref_eff <- dplyr::mutate(ref_REF_EFF, tmp = REF) |>
    dplyr::rename(EffectAllele = REF, OtherAllele = ALT) |>
    dplyr::rename(REF = tmp)

  dplyr::bind_rows(alt_eff, ref_eff) |>
    dplyr::distinct()

}

get_build <- function(tbl, dbsnp_path, n_snps = 10000) {
  subset <- dplyr::slice_sample(dplyr::filter(tbl, CHR == "21"), n = {{ n_snps }})
  if(nrow(subset) != n_snps) subset <- dplyr::slice_sample(tbl, n = {{ n_snps }})

  cli::cli_inform("Inferring genome build for InDels")
  p37 <- fs::path(dbsnp_path, "dbSNP157_indels","37")
  p38 <- fs::path(dbsnp_path, "dbSNP157_indels","38")

  cli::cli_alert_info("Testing GRCh37: ")
  b37 <- match_by(subset, c("CHR", "POS"), arrow::open_dataset(p37))
  cli::cli_alert_info("Testing GRCh38: ")
  b38 <- match_by(subset, c("CHR", "POS"), arrow::open_dataset(p38))

  if(nrow(b38) > nrow(b37)) {
    cli::cli_alert_info("Build detected as GRCh38")
    return("38")
  } else {
    cli::cli_alert_info("Build detected as GRCh37")
    return("37")
  }


}
