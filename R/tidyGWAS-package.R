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

# Required by data.table::cedta() when calling data.table via Imports:: without
# attaching/importing the whole namespace (see data.table "Importing data.table" vignette).
.datatable.aware <- TRUE

# R.utils is used implicitly by data.table::fread() to read .gz/.bz2 files;
# referencing it here satisfies R CMD check (per R Packages 2e).
ignore_unused_imports <- function() {
  R.utils::isGzipped
}
