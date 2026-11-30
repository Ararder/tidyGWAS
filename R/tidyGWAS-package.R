#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom ldsR celltype_analysis
#' @importFrom ldsR from_tidyGWAS
#' @importFrom ldsR get_annot_names
#' @importFrom ldsR ldsc_h2
#' @importFrom ldsR ldsc_rg
#' @importFrom ldsR munge
#' @importFrom ldsR partition_h2
## usethis namespace: end
NULL

# R.utils is used implicitly by data.table::fread() to read .gz/.bz2 files;
# referencing it here satisfies R CMD check (per R Packages 2e).
ignore_unused_imports <- function() {
  R.utils::isGzipped
}
