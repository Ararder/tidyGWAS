# tidyGWAS

## Installation

tidyGWAS is not yet on CRAN. To install, you need to use
`devtools::install_github()` or `remotes::install_github()`

``` r

devtools::install_github("ararder/tidyGWAS")
remotes::install_github("ararder/tidyGWAS")
```

Secondly, you will need to download the reference data. tidyGWAS uses a
slightly edited version of dbSNP v155, that is available
[here](https://zenodo.org/records/16639374).

``` bash
wget https://zenodo.org/records/16639374/files/dbSNP155.tar
tar -xvf dbSNP155.tar
```

### Using an apptainer or docker container instead

You can skip the installation step by using a docker container with
docker or apptainer.

``` bash
# using apptainer
apptainer pull docker://arvhar/tidygwas:latest
apptainer shell ~/tidygwas_latest.sif

# using docker 
docker run arvhar/tidygwas:latest
```

## NEWS

With the release of **tidyGWAS 1.0**, the package now supports automatic
column-name guessing as well as automatic detection of file delimiter,
using
[`data.table::fread()`](https://rdrr.io/pkg/data.table/man/fread.html).
This means that the `delim` argument has been superseded and it’s often
no longer nessecary to pass the names of the input column names with the
`column_names` argument. But remember to double check the logfile that
the column names were parsed correctly.

## Quick start

This is what a typical call to
[`tidyGWAS()`](https://ararder.github.io/tidyGWAS/reference/tidyGWAS.md)
will look like. A detailed explanation of the different arguments
follows.

``` r

# we setup a directory where we will store all summary statistics cleaned by tidyGWAS
gwas_folder <- tempfile()
# provide the filepath to the name of a directory that tidyGWAS will create.
outdir <- paste0(gwas_folder, "gwasName")

cleaned <- tidyGWAS(
  tbl = "/filepath/to/sumstats", 
  dbsnp_path = dsnp_path,
  # Number of samples are missing, so manually impute
  CaseN = 54000,
  ControlN = 73000,
  logfile=TRUE,
  output_dir = outdir
  )
```

## Tutorial

tidyGWAS now supports directly downloading files from GWAS catalog or
providing URLs.

The first argument to tidyGWAS is `tbl`, and should be one off

1.  A [GWAS catalog](https://www.ebi.ac.uk/gwas/) study id. For example,
    “[GCST90101808](https://www.ebi.ac.uk/gwas/studies/GCST90101808)”.
    The full summary statistics needs to be available.
2.  A webpage URL to a downloadable file. For example, the FinnGEN R[12
    depression](https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_F5_DEPRESSIO.gz)
    release
3.  A local filepath. For example “~/summary_stats/raw/trait_x.tsv.gz”
4.  An in-memory data.frame.

``` r

library(tidyGWAS)
# we use the dummy version of dbSNP that comes with the package
dbsnp_path <- system.file("extdata/dbSNP155", package = "tidyGWAS")

# a dummy sumstats with 100 000 rows
gwas <- system.file("extdata/sumstats.tsv.gz", package = "tidyGWAS")
# store the results in a temporary directory
out <- tempfile()

# using a GWAS catalog study ID
tidyGWAS(
  tbl = "GCST90101808",
  dbsnp_path = dbsnp_path,
  output_dir = "finnGEN_MDD_R12"
)

# using a URL
tidyGWAS(
  tbl = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_F5_DEPRESSIO.gz",
  dbsnp_path = dbsnp_path,
  output_dir = "finnGEN_MDD_R12"
)

# using a local flepath
gwas <- system.file("extdata/sumstats.tsv.gz", package = "tidyGWAS")
tidyGWAS(
  tbl = gwas,
  dbsnp_path = dbsnp_path,
  output_dir = "test_sumstat"
)

# or an in-memory data.frame
df = read.table(gwas)
tidyGWAS(
  tbl = df,
  dbsnp_path = dbsnp_path,
  output_dir = "test_sumstat"
)
```

### An example call

Here’s what the output of tidyGWAS looks like, using the test file
provided with tidyGWAS

``` r

library(tidyGWAS)
tidyGWAS(
  tbl = system.file("extdata/sumstats.tsv.gz", package = "tidyGWAS"),
  dbsnp_path = system.file("extdata/dbSNP155", package = "tidyGWAS"),
  output_dir = tempfile()
)
#> Parsing input summary statistics...
#> 
#> 
#> ── Running tidyGWAS 1.0.0 ──────────────────────────────────────────────────────
#> 
#> Starting at 2026-12-03 16:16:49.137643
#> with 100000 rows in input data.frame
#> ℹ Saving output in folder: /tmp/Rtmpc9ZVre/file1e344d4006f
#> 
#> 
#> 
#> ── The detected format is "tidyGWAS" 
#> 
#> Was able to map 12 out of 12 to the "tidyGWAS" format
#> ✔ CHR -> CHR
#> 
#> ✔ POS -> POS
#> 
#> ✔ RSID -> RSID
#> 
#> ✔ EffectAllele -> EffectAllele
#> 
#> ✔ OtherAllele -> OtherAllele
#> 
#> ✔ B -> B
#> 
#> ✔ SE -> SE
#> 
#> ✔ EAF -> EAF
#> 
#> ✔ P -> P
#> 
#> ✔ CaseN -> CaseN
#> 
#> ✔ ControlN -> ControlN
#> 
#> ✔ INFO -> INFO
#> 
#> 
#> 
#> ── Checking that columns follow tidyGWAS format 
#> 
#> ✔ The following columns are used for further steps: CHR, POS, RSID, EffectAllele, OtherAllele, B, SE, EAF, INFO, P, CaseN, ControlN, and rowid
#> 
#> 
#> 
#> ── Checking for columns with all NA 
#> 
#> ✔ Found no columns with all NA
#> 
#> ℹ Found CaseN and ControlN, and no effective N:
#> Calculating EffectiveN by `EffectiveN = 4 / (1 / ControlN + 1 / CaseN)`
#> 
#> ℹ Found CaseN and ControlN, Calculating N by `N = ControlN + CaseN`
#> 
#> 
#> 
#> ── 1) Scanning for rows with NA in critical columns ──
#> 
#> 
#> 
#> ✔ No rows contained missing values in CHR, POS, EffectAllele, and OtherAllele
#> 
#> 
#> 
#> ── 2) Scanning for rows with duplications ──
#> 
#> 
#> 
#> ℹ Looking for duplications with columns: CHR, POS, EffectAllele, and OtherAllele
#> 
#> ✔ Found no duplications
#> 
#> 
#> 
#> ── 3) Scanning for indels ──
#> 
#> 
#> 
#> 1. EffectAllele or OtherAllele, character length > 1: A vs AA
#> 
#> 2. EffectAllele or OtherAllele coded as 'D', 'I', or 'R'
#> 
#> ✔ Detected 0 rows as indels
#> 
#> 
#> 
#> ── 4) Validating columns 
#> 
#> ℹ The median value of B is -0.0012, which seems reasonable
#> 
#> 
#> 
#> ── All rows passed validation 
#> 
#> 
#> 
#> ── 5) Adding RSID based on CHR:POS. Adding dbSNP based QC flags 
#> 
#> ℹ Inferring build by matching 10000 rows to GRCh37 and GRCh38
#> 
#> 87 snps matched GRCh38, 10000 for GRCh37, inferring build to be 37
#> ℹ 0 rows had EffectAllele and OtherAllele not matching dbSNP REF/ALT alleles, but matched after strand-flipping
#> 
#> ! Removed 21 rows with no dbSNP entry or with incompat alleles
#> 
#> /tmp/Rtmpc9ZVre/file1e344d4006f/pipeline_info/removed_nodbsnp.parquet
#> ℹ Looking for duplications with columns: CHR, POS_38, EffectAllele, and OtherAllele
#> 
#> ✔ Found no duplications
#> 
#> 
#> 
#> ── 6) Repairing missings statistics columns if possible ──
#> 
#> 
#> 
#> ℹ Z missing: Calculating Z using the formula:  Z = B / SE
#> 
#> 
#> 
#> ── Finished repair_stats:  
#> 
#> ℹ Added 1 new columns: Z
#> 
#> 
#> 
#> ── Listing final breakdown of removed rows:  
#> 
#> nodbsnp: 21
#> 
#> 
#> 
#> ── Finished tidyGWAS ───────────────────────────────────────────────────────────
#> 
#> ℹ A total of 21 rows were removed
#> 
#> ℹ Total running time: 3.8s
#> 
#> Saving metadata from analysis to /tmp/Rtmpc9ZVre/file1e344d4006f/metadata.yaml
#> # A tibble: 99,979 × 21
#>    CHR      POS_38 POS_37 RSID  EffectAllele OtherAllele        B     SE       P
#>    <chr>     <int>  <int> <chr> <chr>        <chr>          <dbl>  <dbl>   <dbl>
#>  1 6      31852036 3.18e7 rs18… C            G           -0.00570 0.0292 0.844  
#>  2 16     13897481 1.40e7 rs80… T            C           -0.0177  0.0092 0.0532 
#>  3 9      82402015 8.50e7 rs11… A            T           -0.00230 0.0185 0.900  
#>  4 19     15632593 1.57e7 rs48… C            G            0.00240 0.0099 0.807  
#>  5 18      5948314 5.95e6 rs94… T            C            0.00170 0.0092 0.858  
#>  6 13     46650637 4.72e7 rs837 G            A            0.0272  0.0086 0.00159
#>  7 10     23493081 2.38e7 rs79… A            T           -0.0226  0.0091 0.0133 
#>  8 12     13908933 1.41e7 rs99… A            T            0.00780 0.009  0.384  
#>  9 7      57326094 5.74e7 rs48… A            G           -0.00800 0.0097 0.413  
#> 10 2     221921561 2.23e8 rs82… T            G            0.00210 0.012  0.860  
#> # ℹ 99,969 more rows
#> # ℹ 12 more variables: EAF <dbl>, N <int>, CaseN <int>, ControlN <int>,
#> #   EffectiveN <int>, Z <dbl>, INFO <dbl>, indel <lgl>, rowid <int>,
#> #   multi_allelic <lgl>, REF_37 <chr>, REF_38 <chr>
```

### Manually setting column names

tidyGWAS will attempt to guess the column names of the input file.
Always take a look at the logfile if it’s the first time you are using
that particular format. Sometimes the automatic parsing fails, like in
the example below

``` r

testdf <- arrow::read_tsv_arrow(system.file("extdata/sumstats.tsv.gz", package = "tidyGWAS"))

# nonsense names
names(testdf) <- c("CHROM_X", "BP_NEW", "RsID", "A1", "A2", "B","SE", "EAF","INFO", "P", "CaseN", "ControlN", "rowid")

# Wit
tryCatch(
  tidyGWAS(
    tbl = testdf,
    dbsnp_path = system.file("extdata/dbSNP155", package = "tidyGWAS"),
    output_dir = tempfile()
  ),
  error = function(e) {
    message("tidyGWAS failed: ", e$message)
    NULL
  }
)
#> Parsing input summary statistics...
#> 
#> 
#> ── Running tidyGWAS 1.0.0 ──────────────────────────────────────────────────────
#> 
#> Starting at 2026-12-03 16:16:53.260427
#> with 100000 rows in input data.frame
#> ℹ Saving output in folder: /tmp/Rtmpc9ZVre/file1e341de5c116
#> 
#> 
#> 
#> ── The detected format is "tidyGWAS" 
#> 
#> Was able to map 8 out of 12 to the "tidyGWAS" format
#> ✔ RSID -> RsID
#> 
#> ✔ B -> B
#> 
#> ✔ SE -> SE
#> 
#> ✔ EAF -> EAF
#> 
#> ✔ P -> P
#> 
#> ✔ CaseN -> CaseN
#> 
#> ✔ ControlN -> ControlN
#> 
#> ✔ INFO -> INFO
#> 
#> ! Failed to map: "CHROM_X", "BP_NEW", "A1", and "A2"
#> 
#> ℹ Attempting to map: "CHROM_X", "BP_NEW", "A1", and "A2" to a dictionary of column names
#> 
#> ✔ EffectAllele -> A1
#> 
#> ✔ OtherAllele -> A2
#> 
#> ! extra column(s) "CHROM_X" and "BP_NEW" were not mapped to a tidyGWAS column
#> 
#> 
#> 
#> ── Checking that columns follow tidyGWAS format 
#> 
#> ✔ The following columns are used for further steps: RSID, EffectAllele, OtherAllele, B, SE, EAF, INFO, P, CaseN, ControlN, and rowid
#> 
#> ✖ Removed columns:  CHROM_X and BP_NEW
#> 
#> 
#> 
#> ── Checking for columns with all NA 
#> 
#> ✔ Found no columns with all NA
#> 
#> ℹ Found CaseN and ControlN, and no effective N:
#> Calculating EffectiveN by `EffectiveN = 4 / (1 / ControlN + 1 / CaseN)`
#> 
#> ℹ Found CaseN and ControlN, Calculating N by `N = ControlN + CaseN`
#> 
#> 
#> 
#> ── 1) Scanning for rows with NA in critical columns ──
#> 
#> 
#> 
#> ✔ No rows contained missing values in RSID, EffectAllele, and OtherAllele
#> 
#> 
#> 
#> ── 2) Scanning for rows with duplications ──
#> 
#> 
#> 
#> ℹ Looking for duplications with columns: RSID, EffectAllele, and OtherAllele
#> 
#> ✔ Found no duplications
#> 
#> 
#> 
#> ── 3) Scanning for indels ──
#> 
#> 
#> 
#> 1. EffectAllele or OtherAllele, character length > 1: A vs AA
#> 
#> 2. EffectAllele or OtherAllele coded as 'D', 'I', or 'R'
#> 
#> ✔ Detected 0 rows as indels
#> 
#> ✔ 175 rows with updated RSID
#> 
#> • /tmp/Rtmpc9ZVre/file1e341de5c116/pipeline_info/updated_rsid.parquet
#> 
#> ℹ Found 307 rows with invalid RSID format: 
#> 
#> ℹ Attempting to parse format...
#> 
#> ✔ Succeded in parsing 307 out of 307 rows
#> 
#> ℹ Parsed format
#> 
#> 
#> 
#> ── 4a) Validating columns with a valid RSID 
#> 
#> Number of rows with valid RSID: 99693
#> ℹ The median value of B is -0.0012, which seems reasonable
#> 
#> 
#> 
#> ── All rows passed validation 
#> 
#> 
#> 
#> ── 4b) Validating columns with CHR:POS in RSID column 
#> 
#> Number of rows with CHR:POS in RSID column: 307
#> ℹ The median value of B is -0.0022, which seems reasonable
#> 
#> 
#> 
#> ── All rows passed validation 
#> 
#> ℹ Inferring build by matching 10000 rows to GRCh37 and GRCh38
#> 
#> 3 snps matched GRCh38, 305 for GRCh37, inferring build to be 37
#> ℹ 0 rows had EffectAllele and OtherAllele not matching dbSNP REF/ALT alleles, but matched after strand-flipping
#> 
#> ℹ 0 rows had EffectAllele and OtherAllele not matching dbSNP REF/ALT alleles, but matched after strand-flipping
#> 
#> ! Removed 23 rows with no dbSNP entry or with incompat alleles
#> 
#> /tmp/Rtmpc9ZVre/file1e341de5c116/pipeline_info/removed_nodbsnp.parquet
#> 
#> 
#> ── 6) Scanning for rows with duplications 
#> 
#> ℹ Looking for duplications with columns: CHR, POS_38, EffectAllele, and OtherAllele
#> 
#> ✔ Found no duplications
#> 
#> 
#> 
#> ── 6) Repairing missings statistics columns if possible ──
#> 
#> 
#> 
#> ℹ Z missing: Calculating Z using the formula:  Z = B / SE
#> 
#> 
#> 
#> ── Finished repair_stats:  
#> 
#> ℹ Added 1 new columns: Z
#> 
#> 
#> 
#> ── Listing final breakdown of removed rows:  
#> 
#>   nodbsnp: 23
#> 
#> 
#> 
#> ── Finished tidyGWAS ───────────────────────────────────────────────────────────
#> 
#> ℹ A total of 23 rows were removed
#> 
#> ℹ Total running time: 4s
#> 
#> Saving metadata from analysis to /tmp/Rtmpc9ZVre/file1e341de5c116/metadata.yaml
#> # A tibble: 99,977 × 21
#>    CHR      POS_38 POS_37 RSID  EffectAllele OtherAllele        B     SE       P
#>    <chr>     <int>  <int> <chr> <chr>        <chr>          <dbl>  <dbl>   <dbl>
#>  1 6      31852036 3.18e7 rs18… C            G           -0.00570 0.0292 0.844  
#>  2 16     13897481 1.40e7 rs80… T            C           -0.0177  0.0092 0.0532 
#>  3 9      82402015 8.50e7 rs11… A            T           -0.00230 0.0185 0.900  
#>  4 19     15632593 1.57e7 rs48… C            G            0.00240 0.0099 0.807  
#>  5 18      5948314 5.95e6 rs94… T            C            0.00170 0.0092 0.858  
#>  6 13     46650637 4.72e7 rs837 G            A            0.0272  0.0086 0.00159
#>  7 10     23493081 2.38e7 rs79… A            T           -0.0226  0.0091 0.0133 
#>  8 12     13908933 1.41e7 rs99… A            T            0.00780 0.009  0.384  
#>  9 7      57326094 5.74e7 rs48… A            G           -0.00800 0.0097 0.413  
#> 10 2     221921561 2.23e8 rs82… T            G            0.00210 0.012  0.860  
#> # ℹ 99,967 more rows
#> # ℹ 12 more variables: EAF <dbl>, N <int>, CaseN <int>, ControlN <int>,
#> #   EffectiveN <int>, Z <dbl>, INFO <dbl>, indel <lgl>, rowid <int>,
#> #   multi_allelic <lgl>, REF_37 <chr>, REF_38 <chr>
```

If you use column_names, those columns will be renamed, following by an
automatic attempt at parsing the remaining column names.

``` r

testdf <- arrow::read_tsv_arrow(system.file("extdata/sumstats.tsv.gz", package = "tidyGWAS"))

# nonsense names
names(testdf) <- c("CHROM_X", "BP_NEW", "RsID", "A1", "A2", "B","SE", "EAF","INFO", "P", "CaseN", "ControlN", "rowid")
out <- tempfile()
tidyGWAS(
  tbl = testdf,
  dbsnp_path = system.file("extdata/dbSNP155", package = "tidyGWAS"),
  output_dir = out,
  column_names = list(
    CHR = "CHROM_X",
    POS = "BP_NEW",
    RSID = "RsID"
  )
)
#> Parsing input summary statistics...
#> 
#> 
#> ── Running tidyGWAS 1.0.0 ──────────────────────────────────────────────────────
#> 
#> Starting at 2026-12-03 16:16:57.429452
#> with 100000 rows in input data.frame
#> ℹ Saving output in folder: /tmp/Rtmpc9ZVre/file1e34393ad7b1
#> 
#> 
#> 
#> ── The detected format is "tidyGWAS" 
#> 
#> Was able to map 10 out of 12 to the "tidyGWAS" format
#> ✔ CHR -> CHR
#> 
#> ✔ POS -> POS
#> 
#> ✔ RSID -> RSID
#> 
#> ✔ B -> B
#> 
#> ✔ SE -> SE
#> 
#> ✔ EAF -> EAF
#> 
#> ✔ P -> P
#> 
#> ✔ CaseN -> CaseN
#> 
#> ✔ ControlN -> ControlN
#> 
#> ✔ INFO -> INFO
#> 
#> ! Failed to map: "A1" and "A2"
#> 
#> ℹ Attempting to map: "A1" and "A2" to a dictionary of column names
#> 
#> ✔ EffectAllele -> A1
#> 
#> ✔ OtherAllele -> A2
#> 
#> 
#> 
#> ── Checking that columns follow tidyGWAS format 
#> 
#> ✔ The following columns are used for further steps: CHR, POS, RSID, EffectAllele, OtherAllele, B, SE, EAF, INFO, P, CaseN, ControlN, and rowid
#> 
#> 
#> 
#> ── Checking for columns with all NA 
#> 
#> ✔ Found no columns with all NA
#> 
#> ℹ Found CaseN and ControlN, and no effective N:
#> Calculating EffectiveN by `EffectiveN = 4 / (1 / ControlN + 1 / CaseN)`
#> 
#> ℹ Found CaseN and ControlN, Calculating N by `N = ControlN + CaseN`
#> 
#> 
#> 
#> ── 1) Scanning for rows with NA in critical columns ──
#> 
#> 
#> 
#> ✔ No rows contained missing values in CHR, POS, EffectAllele, and OtherAllele
#> 
#> 
#> 
#> ── 2) Scanning for rows with duplications ──
#> 
#> 
#> 
#> ℹ Looking for duplications with columns: CHR, POS, EffectAllele, and OtherAllele
#> 
#> ✔ Found no duplications
#> 
#> 
#> 
#> ── 3) Scanning for indels ──
#> 
#> 
#> 
#>   1. EffectAllele or OtherAllele, character length > 1: A vs AA
#> 
#>   2. EffectAllele or OtherAllele coded as 'D', 'I', or 'R'
#> 
#> ✔ Detected 0 rows as indels
#> 
#> 
#> 
#> ── 4) Validating columns 
#> 
#> ℹ The median value of B is -0.0012, which seems reasonable
#> 
#> 
#> 
#> ── All rows passed validation 
#> 
#> 
#> 
#> ── 5) Adding RSID based on CHR:POS. Adding dbSNP based QC flags 
#> 
#> ℹ Inferring build by matching 10000 rows to GRCh37 and GRCh38
#> 
#> 79 snps matched GRCh38, 9998 for GRCh37, inferring build to be 37
#> ℹ 0 rows had EffectAllele and OtherAllele not matching dbSNP REF/ALT alleles, but matched after strand-flipping
#> 
#> ! Removed 21 rows with no dbSNP entry or with incompat alleles
#> 
#> /tmp/Rtmpc9ZVre/file1e34393ad7b1/pipeline_info/removed_nodbsnp.parquet
#> ℹ Looking for duplications with columns: CHR, POS_38, EffectAllele, and OtherAllele
#> 
#> ✔ Found no duplications
#> 
#> 
#> 
#> ── 6) Repairing missings statistics columns if possible ──
#> 
#> 
#> 
#> ℹ Z missing: Calculating Z using the formula:  Z = B / SE
#> 
#> 
#> 
#> ── Finished repair_stats:  
#> 
#> ℹ Added 1 new columns: Z
#> 
#> 
#> 
#> ── Listing final breakdown of removed rows:  
#> 
#>   nodbsnp: 21
#> 
#> 
#> 
#> ── Finished tidyGWAS ───────────────────────────────────────────────────────────
#> 
#> ℹ A total of 21 rows were removed
#> 
#> ℹ Total running time: 3.2s
#> 
#> Saving metadata from analysis to /tmp/Rtmpc9ZVre/file1e34393ad7b1/metadata.yaml
#> # A tibble: 99,979 × 21
#>    CHR      POS_38 POS_37 RSID  EffectAllele OtherAllele        B     SE       P
#>    <chr>     <int>  <int> <chr> <chr>        <chr>          <dbl>  <dbl>   <dbl>
#>  1 6      31852036 3.18e7 rs18… C            G           -0.00570 0.0292 0.844  
#>  2 16     13897481 1.40e7 rs80… T            C           -0.0177  0.0092 0.0532 
#>  3 9      82402015 8.50e7 rs11… A            T           -0.00230 0.0185 0.900  
#>  4 19     15632593 1.57e7 rs48… C            G            0.00240 0.0099 0.807  
#>  5 18      5948314 5.95e6 rs94… T            C            0.00170 0.0092 0.858  
#>  6 13     46650637 4.72e7 rs837 G            A            0.0272  0.0086 0.00159
#>  7 10     23493081 2.38e7 rs79… A            T           -0.0226  0.0091 0.0133 
#>  8 12     13908933 1.41e7 rs99… A            T            0.00780 0.009  0.384  
#>  9 7      57326094 5.74e7 rs48… A            G           -0.00800 0.0097 0.413  
#> 10 2     221921561 2.23e8 rs82… T            G            0.00210 0.012  0.860  
#> # ℹ 99,969 more rows
#> # ℹ 12 more variables: EAF <dbl>, N <int>, CaseN <int>, ControlN <int>,
#> #   EffectiveN <int>, Z <dbl>, INFO <dbl>, indel <lgl>, rowid <int>,
#> #   multi_allelic <lgl>, REF_37 <chr>, REF_38 <chr>
```

#### Output files

tidyGWAS returns all its output in a directory.

``` r

fs::dir_tree(out)
#> /tmp/Rtmpc9ZVre/file1e34393ad7b1
#> ├── metadata.yaml
#> ├── pipeline_info
#> │   ├── removed_nodbsnp.parquet
#> │   └── removed_validate_chr_pos_path.parquet.parquet
#> ├── raw
#> │   └── raw.parquet
#> └── tidyGWAS_hivestyle
#>     ├── CHR=1
#>     │   └── part-0.parquet
#>     ├── CHR=10
#>     │   └── part-0.parquet
#>     ├── CHR=11
#>     │   └── part-0.parquet
#>     ├── CHR=12
#>     │   └── part-0.parquet
#>     ├── CHR=13
#>     │   └── part-0.parquet
#>     ├── CHR=14
#>     │   └── part-0.parquet
#>     ├── CHR=15
#>     │   └── part-0.parquet
#>     ├── CHR=16
#>     │   └── part-0.parquet
#>     ├── CHR=17
#>     │   └── part-0.parquet
#>     ├── CHR=18
#>     │   └── part-0.parquet
#>     ├── CHR=19
#>     │   └── part-0.parquet
#>     ├── CHR=2
#>     │   └── part-0.parquet
#>     ├── CHR=20
#>     │   └── part-0.parquet
#>     ├── CHR=21
#>     │   └── part-0.parquet
#>     ├── CHR=22
#>     │   └── part-0.parquet
#>     ├── CHR=3
#>     │   └── part-0.parquet
#>     ├── CHR=4
#>     │   └── part-0.parquet
#>     ├── CHR=5
#>     │   └── part-0.parquet
#>     ├── CHR=6
#>     │   └── part-0.parquet
#>     ├── CHR=7
#>     │   └── part-0.parquet
#>     ├── CHR=8
#>     │   └── part-0.parquet
#>     └── CHR=9
#>         └── part-0.parquet
```

That’s a lot of files!

1.  Removed rows are stored in `pipeline/removed_*`

2.  `metadata.yaml` contains metadata about the execution

3.  `raw` contains the summary statistics ***before*** any munging was
    done. Useful to reproduce, or to identify why rows were removed.

4.  `tidyGWAS_hivestyle` contains the cleaned summary statistics, in
    something called a [hivestyle
    partition](https://arrow.apache.org/docs/r/articles/dataset.html),
    by default. The motivation for this is detailed further
    [down](#hivestyle-partitioning) in the vignette. If you just want a
    standard csv file, use `output_format="csv"` or
    `output_format="parquet"`

5.  To read in the cleaned summary statistics:

    `df <- arrow::open_dataset(paste0(out, "/tidyGWAS_hivestyle")) |> dplyr::collect()`

#### The tidyGWAS columns

tidyGWAS uses the following column names:

- CHR

- POS

- RSID

- EffectAllele

- OtherAllele

- EAF

- B

- SE

- P

- CaseN

- ControlN

- N

- EffectiveN

- INFO

- Z

**Note**:

If your RSID column is in the format CHR:BP:A1:A2, you can still pass it
as an RSID column. tidyGWAS automatically detects and splits apart the
values.

#### Inputting sample size columns

Often, the sample size column is missing from the summary statistics,
and you provide it manually. tidyGWAS has three arguments that can be
used to manually set the sample size if it’s missing from the original
file:

- `CaseN`

- `ControlN`

- `N`

``` r


cleaned <- tidyGWAS(
  tbl = sumstats, 
  dbsnp_path = dbsnp_path,
  # CaseN, ControlN and N can all be used to set sample size
  CaseN = 400,
  ControlN = 800,
  N = 1200
  )
```

#### Reading in files

If you pass a filepath to tidyGWAS, it will attempt to read in the file
with
[`data.table::fread()`](https://rdrr.io/pkg/data.table/man/fread.html).
If you need to pass custom arguments to fread to make the parsing
correct, you can the arguments through `...`.

``` r

cleaned <- tidyGWAS(
  tbl = "filepath/to/gwas/ondisk.csv",
  # fread has argument `skip`. Let's pretend i want to skip the first 100 rows
  skip = 100.
  dbsnp_path = dbsnp_path,
)
```

## Hivestyle-partitioning

The default output format is a hivestyle format using .parquet files.
See for example
[here](https://arrow.apache.org/docs/r/articles/dataset.html) for some
motivation for this. In essence, this format will significantly speed up
other downstream applications such as meta-analysis, LD querying and
other analyses.

#### Variant identity

TidyGWAS will add the following columns dealing with variant ID, in
addition to saving and validating all valid columns in the input file.

1.  `CHR` Chromosome. The same across both builds

2.  `POS_38`, `POS_37` genomic position on GRCh38 and GRCh37

3.  `RSID` variant ID from dbSNP

4.  `REF_37`, `REF_38` is the reference genome allele on GRCh38 and
    GRCh37

5.  `multi_allelic` is a TRUE/FALSE column that flag rows that were
    multi-allelic IN the summary statistics NOT whether there are
    multiple alleles in dbSNP. (TRUE corresponds to multi allelic).

6.  `rowid` maps each row back to the inputted summary statistics the
    file in `raw`, so that any row can be mapped back to it’s original
    values.

7.  `indel` TRUE/FALSE whether the variant is of type INsertion/DELetion

8.  All other valid columns in the input summary statistics file

9.  If possible
    [`repair_stats()`](https://ararder.github.io/tidyGWAS/reference/repair_stats.md)
    will add statistics columns such as `B, P, SE, Z`, if they are
    missing and possible to repair.

## Parallel computation

tidyGWAS automatically detects the number of cores. In some cases, for
example when running tidyGWAS in a HPC cluster, you might need to
manually set the number of cores, which can be done using the
`OMP_NUM_THREADS` variable. This should not be a larger number of cores
than what you have requested in your HPC job (in the example below, the
“–cpus-per-task” flag)

``` bash

#SBATCH --mem=60gb
#SBATCH --time=24:0:00
#SBATCH --cpus-per-task 8
export OMP_NUM_THREADS=8

outdir=$(pwd)
gwas=$outdir/my_gwas.tsv.gz
dbsnp_files="dbSNP155"
Rscript -e "tidyGWAS(commandArgs(trailingOnly = TRUE)[1],  dbsnp_path = commandArgs(trailingOnly = TRUE)[2],output_dir = commandArgs(trailingOnly = TRUE)[3], logfile=TRUE)" $gwas $dbsnp_files $outdir
```

## Computational cost and memory usage

Memory use and time scales with the size of the summary statistics. From
running tidyGWAS, here’s an estimation. Especially, if the summary
statistics are missing CHR and POS, tidyGWAS will require additional
memory. 1. 10 million rows ~ 5-15gb 2. 40 million rows 10-40gb 3. 60
million rows 65-85gb
