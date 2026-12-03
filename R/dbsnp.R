utils::globalVariables(c(
  "RSID", "POS", "CHR", "EffectAllele", "OtherAllele",
  "REF_38", "incompat_alleles", "rowid", "POS_38", ":="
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
  if (nrow(subset) != n_snps) subset <- dplyr::slice_sample(tbl, n = {{ n_snps }})

  b38 <- map_to_dbsnp(tbl = subset, build = "38", dbsnp_path = dbsnp_path, cols = c("CHR", "POS_38"))
  b37 <- map_to_dbsnp(tbl = subset, build = "37", dbsnp_path = dbsnp_path, cols = c("CHR", "POS_37"))

  if (nrow(b37) == 0L && nrow(b38) == 0L) {
    cli::cli_warn(
      "0 sampled SNPs matched either GRCh37 or GRCh38 in dbSNP; defaulting inferred build to {.val 38}."
    )
  }
  if (nrow(b37) > nrow(b38)) build <- "37" else build <- "38"
  cli::cli_inform("{nrow(b38)} snps matched GRCh38, {nrow(b37)} for GRCh37, inferring build to be {build}")

  sub_chr <- as.character(subset$CHR)
  sub_pos <- as.integer(subset$POS)
  valid_sub <- !is.na(sub_chr) & !is.na(sub_pos)
  if (any(valid_sub)) {
    sub_keys <- unique(paste0(sub_chr[valid_sub], ":", sub_pos[valid_sub]))
    b37_keys <- if (nrow(b37) > 0L) unique(paste0(as.character(b37$CHR), ":", as.integer(b37$POS_37))) else character()
    b38_keys <- if (nrow(b38) > 0L) unique(paste0(as.character(b38$CHR), ":", as.integer(b38$POS_38))) else character()
    in_37 <- sub_keys %in% b37_keys
    in_38 <- sub_keys %in% b38_keys
    b37_only <- sum(in_37 & !in_38)
    b38_only <- sum(in_38 & !in_37)
    if (b37_only >= 10L && b38_only >= 10L && min(b37_only, b38_only) / max(b37_only, b38_only) >= 0.1) {
      cli::cli_warn(c(
        "Input appears to contain variants from BOTH GRCh37 and GRCh38!",
        "!" = "{b37_only} sampled coordinate{?s} matched only GRCh37 and {b38_only} matched only GRCh38.",
        "i" = "Proceeding with GRCh{build}; variants on the other genome build may be misaligned or dropped. Split input by genome build before running {.fn tidyGWAS}."
      ))
    }
  }

  build
}


empty_dbsnp_tbl <- function(cols) {
  proto <- list(
    CHR = character(),
    POS_37 = integer(),
    POS_38 = integer(),
    RSID = character(),
    REF_37 = character(),
    REF_38 = character(),
    ALT_37 = character(),
    ALT_38 = character()
  )
  dplyr::as_tibble(proto[cols])
}

# workhorse of performing joins between the ~1 billion rows of dbSNP and summary statistics to be cleaned
map_to_dbsnp <- function(tbl, dbsnp_path, build = c("NA", "37", "38"), cols = NULL) {
  rlang::check_required(tbl)
  rlang::check_required(dbsnp_path)
  build <- rlang::arg_match(build)

  if (!dplyr::is.tbl(tbl)) tbl <- dplyr::tibble(tbl)
  stopifnot("Cannot map 0 length tibble to dbsnp" = nrow(tbl) > 0)

  all_cols <- c("CHR", "POS_37", "POS_38", "RSID", "REF_37", "REF_38", "ALT_37", "ALT_38")
  sel_cols <- if (is.null(cols)) all_cols else cols
  dset <- arrow::open_dataset(file.path(dbsnp_path, "v155"))

  if (build == "NA") {
    stopifnot("When mapping with RSID, RSID needs to present" = "RSID" %in% colnames(tbl))
    stopifnot(is.character(tbl$RSID))

    # RSID is stored as int32 with "rs" prefix removed for compact parquet storage
    rs_int <- suppressWarnings(as.integer(substr(tbl$RSID, 3L, 20L)))
    rs_int <- unique(rs_int[!is.na(rs_int)])
    if (length(rs_int) == 0L) {
      return(empty_dbsnp_tbl(sel_cols))
    }

    q <- dset |>
      dplyr::semi_join(arrow::arrow_table(RSID = rs_int), by = "RSID") |>
      dplyr::select(dplyr::all_of(sel_cols))
    if ("RSID" %in% sel_cols) {
      q <- dplyr::mutate(q, RSID = paste0("rs", RSID))
    }
    res <- dplyr::collect(q)
  } else {
    stopifnot("'CHR' and 'POS' need to be present in tbl" = all(c("CHR", "POS") %in% colnames(tbl)))
    chr_vec <- as.character(tbl$CHR)
    pos_vec <- as.integer(tbl$POS)
    ok <- !is.na(chr_vec) & !is.na(pos_vec)
    if (!any(ok)) {
      return(empty_dbsnp_tbl(sel_cols))
    }

    pos_col <- paste0("POS_", build)
    res <- split(pos_vec[ok], chr_vec[ok]) |>
      purrr::imap(\(pos_chr, chrom) {
        pos_u <- unique(pos_chr)
        lo <- min(pos_u)
        hi <- max(pos_u)
        q <- dset |>
          dplyr::filter(
            .data[["CHR"]] == chrom,
            .data[[pos_col]] >= lo,
            .data[[pos_col]] <= hi,
            .data[[pos_col]] %in% pos_u
          ) |>
          dplyr::select(dplyr::all_of(sel_cols))
        if ("RSID" %in% sel_cols) {
          q <- dplyr::mutate(q, RSID = paste0("rs", RSID))
        }
        dplyr::collect(q)
      }) |>
      purrr::list_rbind()
  }

  if (nrow(res) == 0L) {
    return(empty_dbsnp_tbl(sel_cols))
  }

  char_cols <- intersect(c("CHR", "RSID", "REF_38", "ALT_38", "REF_37", "ALT_37"), colnames(res))
  int_cols <- intersect(c("POS_37", "POS_38"), colnames(res))
  for (col in char_cols) {
    if (!is.character(res[[col]])) res[[col]] <- as.character(res[[col]])
  }
  for (col in int_cols) {
    if (!is.integer(res[[col]])) res[[col]] <- as.integer(res[[col]])
  }
  res
}

allele_in_alt <- function(al, alt) {
  out <- !is.na(al) & !is.na(alt) & al == alt
  multi <- which(!out & !is.na(al) & !is.na(alt) & nchar(alt, type = "bytes") > 1L)
  if (length(multi) > 0L) {
    out[multi] <- stringr::str_detect(
      paste0(",", alt[multi], ","),
      stringr::fixed(paste0(",", al[multi], ","))
    )
  }
  out
}

match_alleles_to_dbsnp <- function(ea, oa, ref, alt, no_entry, quiet = FALSE) {
  if (!is.character(ea) || is.object(ea)) ea <- as.character(ea)
  if (!is.character(oa) || is.object(oa)) oa <- as.character(oa)
  valid_in <- !no_entry & !is.na(ea) & !is.na(oa) & !is.na(ref)
  ok_direct <- valid_in & (
    (ea == ref & allele_in_alt(oa, alt)) |
      (oa == ref & allele_in_alt(ea, alt))
  )
  need_flip <- which(valid_in & !ok_direct)
  flipped_ok <- integer()

  if (length(need_flip) > 0L) {
    comp <- c(A = "T", T = "A", G = "C", C = "G")
    ea_f <- unname(comp[ea[need_flip]])
    oa_f <- unname(comp[oa[need_flip]])
    ref_f <- ref[need_flip]
    alt_f <- alt[need_flip]
    is_f <- !is.na(ea_f) & !is.na(oa_f) & !is.na(ref_f) & (
      (ea_f == ref_f & allele_in_alt(oa_f, alt_f)) |
        (oa_f == ref_f & allele_in_alt(ea_f, alt_f))
    )
    flipped_ok <- need_flip[which(is_f)]
  }

  incompat <- !ok_direct
  if (length(flipped_ok) > 0L) {
    incompat[flipped_ok] <- FALSE
  }
  strand_flipped <- logical(length(ea))
  if (length(flipped_ok) > 0L) {
    strand_flipped[flipped_ok] <- TRUE
  }

  if (!isTRUE(quiet)) {
    cli::cli_alert_info(
      "{length(flipped_ok)} rows had EffectAllele and OtherAllele not matching dbSNP REF/ALT alleles, but matched after strand-flipping"
    )
  }

  list(incompat_alleles = incompat, strand_flipped = strand_flipped)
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

  if (repair == "rsid") {
    tbl <- dplyr::select(tbl, -dplyr::any_of("RSID"))
    if (build == "NA") build <- infer_build(tbl, dbsnp_path = dbsnp_path)
    pos_col <- paste0("POS_", build)
    other_pos_col <- if (build == "37") "POS_38" else "POS_37"
    merge_cols <- c("CHR", pos_col)
    alt_col <- paste0("ALT_", build)
    dbsnp <- map_to_dbsnp(
      tbl,
      build = build,
      dbsnp_path = dbsnp_path,
      cols = c("CHR", "POS_37", "POS_38", "RSID", "REF_37", "REF_38", alt_col)
    )
    tbl <- dplyr::rename(tbl, {{ pos_col }} := "POS")
    tbl$CHR <- as.character(tbl$CHR)
    tbl[[pos_col]] <- as.integer(tbl[[pos_col]])
  } else {
    merge_cols <- "RSID"
    # if matching by RSID, there is no concept of genome build. However,
    # there's a subset of entries where dbSNP ref allele differs by build.
    # most GWASes are still on GRCh37, so default to "37" when build is "NA"
    if (build == "NA") build <- "37"
    alt_col <- paste0("ALT_", build)
    tbl <- dplyr::select(tbl, -dplyr::any_of(c("CHR", "POS"))) |>
      dplyr::mutate(RSID = tolower(trimws(as.character(RSID))))
    dbsnp <- map_to_dbsnp(
      tbl = tbl,
      dbsnp_path = dbsnp_path,
      cols = c("CHR", "POS_37", "POS_38", "RSID", "REF_37", "REF_38", alt_col)
    )
  }

  n <- nrow(tbl)
  idx <- rep(NA_integer_, n)
  ref_col <- paste0("REF_", build)
  if (nrow(dbsnp) > 0L) {
    dt_ref <- data.table::as.data.table(dbsnp)
    ref_ok <- Reduce(`&`, lapply(merge_cols, \(col) !is.na(dt_ref[[col]])))
    dt_ref <- dt_ref[ref_ok]
    if (nrow(dt_ref) > 0L) {
      in_ok <- Reduce(`&`, lapply(merge_cols, \(col) !is.na(tbl[[col]])))
      if (any(in_ok)) {
        in_idx <- which(in_ok)
        query <- data.table::as.data.table(lapply(merge_cols, \(col) tbl[[col]][in_idx]))
        data.table::setnames(query, merge_cols)
        idx[in_idx] <- dt_ref[query, on = merge_cols, mult = "first", which = TRUE]

        # When multiple dbSNP entries share the same key (e.g. multi-RSID sites),
        # resolve ambiguous rows by selecting the allele-compatible candidate.
        if (anyDuplicated(dt_ref, by = merge_cols) > 0L) {
          dup_ref_keys <- unique(dt_ref[duplicated(dt_ref, by = merge_cols), merge_cols, with = FALSE])
          hit_dup <- !is.na(dup_ref_keys[query, on = merge_cols, mult = "first", which = TRUE])
          if (any(hit_dup)) {
            ambig_pos <- in_idx[hit_dup]
            ambig_q <- query[hit_dup]
            ambig_q[["..qrow"]] <- ambig_pos
            dt_ref_id <- dt_ref[, merge_cols, with = FALSE]
            dt_ref_id[["..ref_idx"]] <- seq_len(nrow(dt_ref))
            cands <- dt_ref_id[ambig_q, on = merge_cols, allow.cartesian = TRUE, nomatch = NULL]
            if (nrow(cands) > 0L) {
              q_i <- cands[["..qrow"]]
              r_i <- cands[["..ref_idx"]]
              m_res <- match_alleles_to_dbsnp(
                ea = tbl$EffectAllele[q_i],
                oa = tbl$OtherAllele[q_i],
                ref = dt_ref[[ref_col]][r_i],
                alt = dt_ref[[alt_col]][r_i],
                no_entry = rep(FALSE, length(r_i)),
                quiet = TRUE
              )
              has_b38 <- !is.na(dt_ref[["POS_38"]][r_i]) & !is.na(dt_ref[["REF_38"]][r_i])
              rank_val <- ifelse(!m_res$incompat_alleles & !m_res$strand_flipped, 0L,
                ifelse(!m_res$incompat_alleles, 1L, 2L)
              ) + ifelse(has_b38, 0L, 4L)
              ord <- order(q_i, rank_val, dt_ref[["RSID"]][r_i], r_i)
              q_ord <- q_i[ord]
              r_ord <- r_i[ord]
              best <- !duplicated(q_ord)
              idx[q_ord[best]] <- r_ord[best]
            }
          }
        }
      }
    }
  } else {
    dt_ref <- data.table::as.data.table(dbsnp)
  }

  if (repair == "rsid") {
    tbl[[other_pos_col]] <- dt_ref[[other_pos_col]][idx]
    tbl$RSID <- dt_ref[["RSID"]][idx]
  } else {
    tbl$CHR <- dt_ref[["CHR"]][idx]
    tbl$POS_37 <- dt_ref[["POS_37"]][idx]
    tbl$POS_38 <- dt_ref[["POS_38"]][idx]
  }
  tbl$REF_37 <- dt_ref[["REF_37"]][idx]
  tbl$REF_38 <- dt_ref[["REF_38"]][idx]

  no_entry <- is.na(idx) | is.na(tbl$POS_38) | is.na(tbl$REF_38)
  tbl$no_dbsnp_entry <- no_entry

  allele_res <- match_alleles_to_dbsnp(
    ea = tbl$EffectAllele,
    oa = tbl$OtherAllele,
    ref = dt_ref[[ref_col]][idx],
    alt = dt_ref[[alt_col]][idx],
    no_entry = no_entry
  )

  # Flip non-palindromic reverse-strand alleles to forward strand so downstream
  # EAF matching and reference alignment work consistently.
  if (any(allele_res$strand_flipped)) {
    comp <- c(A = "T", T = "A", G = "C", C = "G")
    is_flipped <- allele_res$strand_flipped
    if (!is.character(tbl$EffectAllele) || is.object(tbl$EffectAllele)) {
      tbl$EffectAllele <- as.character(tbl$EffectAllele)
    }
    if (!is.character(tbl$OtherAllele) || is.object(tbl$OtherAllele)) {
      tbl$OtherAllele <- as.character(tbl$OtherAllele)
    }
    tbl$EffectAllele[is_flipped] <- unname(comp[tbl$EffectAllele[is_flipped]])
    tbl$OtherAllele[is_flipped] <- unname(comp[tbl$OtherAllele[is_flipped]])
  }

  tbl$incompat_alleles <- allele_res$incompat_alleles
  tbl
}


check_incompat_alleles <- function(tbl, dbsnp_df, build = c("37", "38")) {
  build <- rlang::arg_match(build)
  req_cols1 <- c("rowid", "EffectAllele", "OtherAllele", "RSID")
  stopifnot("Missing mandatory columns from tbl" = all(req_cols1 %in% colnames(tbl)))
  ref_col <- paste0("REF_", build)
  alt_col <- paste0("ALT_", build)
  req_cols <- c("RSID", ref_col, alt_col)
  stopifnot("Missing mandatory columns from dbsnp_df" = all(req_cols %in% colnames(dbsnp_df)))

  idx <- match(tbl$RSID, dbsnp_df$RSID)
  no_entry <- is.na(tbl$RSID) | is.na(idx)
  allele_res <- match_alleles_to_dbsnp(
    ea = tbl$EffectAllele,
    oa = tbl$OtherAllele,
    ref = dbsnp_df[[ref_col]][idx],
    alt = dbsnp_df[[alt_col]][idx],
    no_entry = no_entry
  )

  dplyr::tibble(
    rowid = tbl$rowid,
    incompat_alleles = allele_res$incompat_alleles,
    strand_flipped = allele_res$strand_flipped
  )
}

update_rsid <- function(tbl, filepath, dbsnp_path, max_hops = 10L) {
  if (nrow(tbl) == 0L) {
    return(tbl)
  }

  orig_rs <- trimws(as.character(tbl$RSID))
  is_rs <- !is.na(orig_rs) & grepl("^rs", orig_rs, ignore.case = TRUE)
  if (any(is_rs)) {
    orig_rs[is_rs] <- tolower(orig_rs[is_rs])
  }
  tbl$RSID <- orig_rs

  curr_rs <- orig_rs
  active <- which(is_rs)
  if (length(active) == 0L) {
    cli::cli_li("Found no RSIDs that has been merged")
    return(tbl)
  }

  dset <- arrow::open_dataset(file.path(dbsnp_path, "refsnp-merged", "part-0.parquet"))
  fetched_keys <- character()
  map_old <- character()
  map_new <- character()
  history <- list()

  for (hop in seq_len(max_hops)) {
    if (length(active) == 0L) {
      break
    }

    active_keys <- unique(curr_rs[active])
    to_fetch <- if (length(fetched_keys) == 0L) {
      active_keys
    } else {
      active_keys[!(active_keys %in% fetched_keys)]
    }

    if (length(to_fetch) > 0L) {
      updates <- dset |>
        dplyr::semi_join(arrow::arrow_table(old_RSID = to_fetch), by = "old_RSID") |>
        dplyr::collect()
      fetched_keys <- c(fetched_keys, to_fetch)

      if (nrow(updates) > 0L) {
        old_k <- as.character(updates$old_RSID)
        new_k <- tolower(trimws(as.character(updates$RSID)))
        valid <- !is.na(old_k) & nzchar(old_k) & !is.na(new_k) & nzchar(new_k) & new_k != old_k
        if (any(valid)) {
          old_k <- old_k[valid]
          new_k <- new_k[valid]
          keep_first <- !duplicated(old_k)
          map_old <- c(map_old, old_k[keep_first])
          map_new <- c(map_new, new_k[keep_first])
        }
      }
    }

    if (length(map_old) == 0L) {
      break
    }

    m <- match(curr_rs[active], map_old)
    matched <- which(!is.na(m))
    if (length(matched) == 0L) {
      break
    }

    active_hit <- active[matched]
    next_rs <- map_new[m[matched]]

    if (hop == 1L) {
      history <- list(orig_rs[active_hit], next_rs)
      curr_rs[active_hit] <- next_rs
      active <- active_hit
    } else {
      history <- lapply(history, `[`, matched)
      seen <- Reduce(`|`, lapply(history, \(prev) next_rs == prev))
      if (any(seen)) {
        returned_orig <- seen & (next_rs == orig_rs[active_hit])
        if (any(returned_orig)) {
          curr_rs[active_hit[returned_orig]] <- orig_rs[active_hit[returned_orig]]
        }
        keep_adv <- !seen
        if (!any(keep_adv)) {
          break
        }
        active_hit <- active_hit[keep_adv]
        next_rs <- next_rs[keep_adv]
        history <- lapply(history, `[`, keep_adv)
      }
      curr_rs[active_hit] <- next_rs
      history[[length(history) + 1L]] <- next_rs
      active <- active_hit
    }
  }

  changed <- which(!is.na(orig_rs) & !is.na(curr_rs) & curr_rs != orig_rs)
  if (length(changed) == 0L) {
    cli::cli_li("Found no RSIDs that has been merged")
    return(tbl)
  }

  tbl$RSID <- curr_rs

  cli::cli_alert_success("{length(changed)} rows with updated RSID")
  cli::cli_li("{.file {filepath}}")
  arrow::write_parquet(
    dplyr::tibble(
      rowid = tbl$rowid[changed],
      RSID = curr_rs[changed],
      old_RSID = orig_rs[changed]
    ),
    filepath
  )

  tbl
}

apply_dbsnp_filter <- function(tbl, filepaths) {
  keep <- !tbl$no_dbsnp_entry & !tbl$incompat_alleles
  if (!all(keep)) {
    removed_no_dbsnp <- tbl[!keep, , drop = FALSE]
    cli::cli_alert_warning(
      "Removed {nrow(removed_no_dbsnp)} rows with no dbSNP entry or with incompat alleles"
    )
    cli::cli_inform("{.file {filepaths$removed_no_dbsnp}}")
    arrow::write_parquet(removed_no_dbsnp, filepaths$removed_no_dbsnp)
    tbl <- tbl[keep, , drop = FALSE]
  }

  dplyr::select(tbl, -dplyr::all_of(c("no_dbsnp_entry", "incompat_alleles")))
}






