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


# Processed example data -----------------------------------------------------

test_that("processed phenotype data sets carry AMR classes", {
  for (nm in c("ecoli_pheno", "staph_pheno_ncbi", "staph_pheno_ebi", "pheno_CLI_public")) {
    x <- get(nm)
    expect_s3_class(x, "data.frame")
    expect_identical(colnames(x)[1], "id", info = nm)
    expect_s3_class(x$drug, "ab")
    expect_s3_class(x$mic, "mic")
    expect_s3_class(x$disk, "disk")
    expect_s3_class(x$spp_pheno, "mo")
    expect_false(anyNA(x$id), info = nm)
    for (col in intersect(c("pheno_provided", "pheno_eucast", "pheno_clsi", "ecoff"), colnames(x))) {
      expect_s3_class(x[[col]], "sir")
    }
  }
})

test_that("ecoli_pheno has the documented structure", {
  expect_identical(dim(ecoli_pheno), c(4168L, 11L))
  expect_true(all(ecoli_pheno$drug == "CIP"))
  expect_true(all(as.character(ecoli_pheno$spp_pheno) == "B_ESCHR_COLI"))
})

test_that("processed genotype data sets have the standard columns", {
  expect_true(all(c("id", "marker", "drug", "drug_class") %in% colnames(staph_geno_ebi)))
  expect_s3_class(staph_geno_ebi$drug, "ab")
})

test_that("raw example data sets are present with the expected sizes", {
  expect_identical(dim(ecoli_pheno_raw), c(10L, 21L))
  expect_identical(nrow(ecoli_geno_raw), 45228L)
  expect_true(all(c("Name", "Gene symbol", "Element type", "Class", "Subclass", "Method") %in% colnames(ecoli_geno_raw)))
  expect_true("strain" %in% colnames(kleborate_raw))
  expect_true("strain" %in% colnames(kleborate_raw_v313))
  expect_true(all(c("ORF_ID", "Model_type", "Antibiotic", "Drug Class", "Cut_Off") %in% colnames(rgi_raw)))
  expect_true("BioSample" %in% colnames(staph_pheno_ncbi_cloud_raw))
})

test_that("EUCAST comparison data sets can be plotted", {
  for (nm in c("ecoli_cip_vs_ref", "azm_comparison", "cfm_comparison", "cip_comparison", "cro_comparison")) {
    x <- get(nm)
    expect_s3_class(x, "compare_eucast")
    expect_identical(colnames(x), c("value", "user", "eucast"))
    expect_s3_class(ggplot2::autoplot(x), "ggplot")
  }
  out <- capture_output(msgs <- capture_messages(print(ecoli_cip_vs_ref)))
  expect_true(nzchar(out) || length(msgs) > 0)
})

test_that("ecoli_cip_mic_data is a valid MIC frequency table", {
  expect_s3_class(ecoli_cip_mic_data$mic, "mic")
  expect_true(all(ecoli_cip_mic_data$count >= 0))
})

# Internal reference tables used by the importers ----------------------------

test_that("reference tables have the columns the importers rely on", {
  expect_identical(colnames(amrfp_drugs_table), c("AMRFP_Subclass", "drug_class"))
  expect_false(anyDuplicated(amrfp_drugs_table$AMRFP_Subclass) > 0)

  expect_identical(colnames(kleborate_classes), c("Kleborate_Class", "drug_class"))
  expect_false(anyDuplicated(kleborate_classes$Kleborate_Class) > 0)

  expect_true(all(c("RGI_DrugClassAgent", "drug_class", "drug") %in% colnames(rgi_drugs_table)))
  expect_identical(ncol(rgi_short_name_table), 2L)

  expect_identical(colnames(sirscan_codes), c("sirscan_code", "ab_name"))
  expect_false(anyDuplicated(sirscan_codes$sirscan_code) > 0)
  # every SIRscan antibiotic name must be recognised by the AMR package
  expect_false(anyNA(suppressWarnings(AMR::as.ab(sirscan_codes$ab_name))))
})

# load_example_data() --------------------------------------------------------

test_that("load_example_data() lists the available data sets", {
  available <- load_example_data()
  expect_type(available, "character")
  expect_true(length(available) > 0)
  expect_true("eurogasp_geno_raw" %in% available)
})

test_that("load_example_data() rejects unknown names", {
  expect_error(load_example_data("not_a_data_set"), "should be one of")
})

test_that("load_example_data() downloads a data set", {
  skip_on_cran()
  skip_if_offline("raw.githubusercontent.com")
  x <- load_example_data("DASSIM_geno")
  expect_s3_class(x, "data.frame")
  expect_gt(nrow(x), 0)
})
