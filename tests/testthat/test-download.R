# ===================================================================== #
#  Licensed as GPL-v3.0.                                                #
#                                                                       #
#  Developed as part of the AMRverse (https://github.com/AMRverse):     #
#  https://github.com/AMRverse/AMRgen                                   #
#                                                                       #
#  We created this package for both routine data analysis and academic  #
#  research and it was publicly released in the hope that it will be    #
#  useful, but it comes WITHOUT ANY WARRANTY OR LIABILITY.              #
#                                                                       #
#  This R package is free software; you can freely use and distribute   #
#  it for both personal and commercial purposes under the terms of the  #
#  GNU General Public License version 3.0 (GNU GPL-3), as published by  #
#  the Free Software Foundation.                                        #
# ===================================================================== #

# These tests are not run on CRAN, to keep the CRAN check time short.
skip_on_cran()


# These tests depend on external web services (EUCAST, NCBI, EBI, Google
# BigQuery). Input validation is tested offline; actual downloads are skipped
# on CRAN and when offline.

# EUCAST distributions -------------------------------------------------------

test_that("compare_*_with_eucast() require a microorganism", {
  expect_error(compare_mic_with_eucast(c("0.5", "1"), ab = "cipro"), "`mo` must be filled in")
  expect_error(compare_disk_with_eucast(c(20, 25), ab = "cipro"), "`mo` must be filled in")
})

test_that("eucast_supported_ab_distributions() lists antimicrobials", {
  skip_on_cran()
  skip_if_not_installed("rvest")
  skip_if_offline("mic.eucast.org")
  x <- eucast_supported_ab_distributions()
  expect_s3_class(x, "data.frame")
  expect_identical(colnames(x), c("index", "ab_name", "ab_abbrev"))
  expect_gt(nrow(x), 10)
  expect_s3_class(x$ab_abbrev, "ab")
  expect_true("CIP" %in% as.character(x$ab_abbrev))
  # regression test: the second (cached) call used to fail
  expect_identical(eucast_supported_ab_distributions(), x)
})

test_that("get_eucast_mic_distribution() returns a MIC frequency table", {
  skip_on_cran()
  skip_if_not_installed("rvest")
  skip_if_offline("mic.eucast.org")
  x <- get_eucast_mic_distribution("cipro", "K. pneumoniae")
  expect_s3_class(x, "data.frame")
  expect_identical(colnames(x), c("mic", "count"))
  expect_s3_class(x$mic, "mic")
  expect_gt(sum(x$count), 0)

  raw <- get_eucast_mic_distribution("cipro", "K. pneumoniae", as_freq_table = FALSE)
  expect_s3_class(raw, "data.frame")
})

test_that("get_eucast_disk_distribution() returns a disk frequency table", {
  skip_on_cran()
  skip_if_not_installed("rvest")
  skip_if_offline("mic.eucast.org")
  x <- get_eucast_disk_distribution("cipro", "K. pneumoniae")
  expect_s3_class(x, "data.frame")
  expect_identical(colnames(x), c("disk_diffusion", "count"))
  expect_s3_class(x$disk_diffusion, "disk")
})

test_that("compare_mic_with_eucast() compares user MICs with EUCAST", {
  skip_on_cran()
  skip_if_not_installed("rvest")
  skip_if_offline("mic.eucast.org")
  mics <- AMR::as.mic(c("0.015", "0.03", "0.03", "1", "8"))
  x <- suppressMessages(compare_mic_with_eucast(mics, ab = "cipro", mo = "K. pneumoniae"))
  expect_s3_class(x, "compare_eucast")
  expect_identical(colnames(x), c("value", "user", "eucast"))
  expect_identical(sum(x$user, na.rm = TRUE), length(mics))
  expect_s3_class(ggplot2::autoplot(x), "ggplot")
})

# NCBI -----------------------------------------------------------------------

test_that("download_ncbi_pheno() requires a species", {
  skip_if_not_installed("rentrez")
  skip_if_not_installed("XML")
  skip_if_not_installed("purrr")
  expect_error(download_ncbi_pheno(species = NULL), "species")
})

test_that("download_ncbi_pheno() downloads and reformats BioSample antibiograms", {
  skip_on_cran()
  skip_if_not_installed("rentrez")
  skip_if_not_installed("XML")
  skip_if_not_installed("purrr")
  skip_if_offline("eutils.ncbi.nlm.nih.gov")
  raw <- suppressMessages(download_ncbi_pheno(
    "Klebsiella quasipneumoniae",
    pheno_drug = "amikacin", max_records = 50
  ))
  expect_s3_class(raw, "data.frame")
  skip_if(nrow(raw) == 0, "NCBI returned no records")
  expect_true(all(c("id", "Antibiotic", "Resistance phenotype") %in% colnames(raw)))

  x <- suppressWarnings(suppressMessages(import_ncbi_biosample(raw)))
  expect_s3_class(x$drug, "ab")
  expect_true(all(as.character(x$drug) == "AMK"))
})

test_that("query_ncbi_bq_*() require a taxgroup", {
  expect_error(query_ncbi_bq_pheno(), "taxgroup")
  expect_error(query_ncbi_bq_geno(), "taxgroup")
})

# EBI ------------------------------------------------------------------------

test_that("download_ebi() downloads phenotype data", {
  skip_on_cran()
  skip_if_not_installed("arrow")
  skip_if_offline("ftp.ebi.ac.uk")
  skip_if(Sys.getenv("AMRGEN_TEST_EBI") != "true", "Set AMRGEN_TEST_EBI=true to run the (large) EBI download test")
  x <- suppressMessages(download_ebi(species = "Klebsiella quasipneumoniae", reformat = TRUE))
  expect_s3_class(x, "data.frame")
  expect_s3_class(x$drug, "ab")
})
