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


# Shared fixtures for the test suite. testthat sources helper-*.R files
# before running the tests, so these objects are available in every file.
# They are deliberately small so that the full suite runs quickly, and they
# are created lazily (on first use), so nothing is computed when the tests
# are skipped, such as on CRAN.

# Genotype table derived from the example AMRFinderPlus data
delayedAssign("fx_geno", suppressMessages(import_amrfp(ecoli_geno_raw, "Name")))

# A reproducible subset of 400 isolates with both genotype and ciprofloxacin
# phenotype data, to keep plotting and modelling tests fast
delayedAssign("fx_ids", sort(intersect(
  unique(fx_geno$id),
  unique(ecoli_pheno$id[ecoli_pheno$drug == "CIP"])
))[1:400])
delayedAssign("fx_geno_small", fx_geno[fx_geno$id %in% fx_ids, ])
delayedAssign("fx_pheno_small", ecoli_pheno[ecoli_pheno$id %in% fx_ids, ])

# Binary matrix for ciprofloxacin vs quinolone markers (full data)
delayedAssign("fx_bm", suppressMessages(get_binary_matrix(
  geno_table = fx_geno,
  pheno_table = ecoli_pheno,
  pheno_drug = "Ciprofloxacin",
  geno_class = "Quinolones",
  sir_col = "pheno_clsi",
  keep_assay_values = TRUE,
  keep_assay_values_from = "mic"
)))

# Binary matrix for the small subset
delayedAssign("fx_bm_small", suppressMessages(get_binary_matrix(
  geno_table = fx_geno_small,
  pheno_table = fx_pheno_small,
  pheno_drug = "Ciprofloxacin",
  geno_class = "Quinolones",
  sir_col = "pheno_clsi",
  keep_assay_values = TRUE,
  keep_assay_values_from = "mic"
)))

# Fixed (non-marker) columns of a binary matrix
fx_bm_fixed_cols <- c("id", "pheno", "ecoff", "mic", "disk", "R", "NWT")

# Minimal hand-made tables for exact, verifiable expectations
fx_toy_pheno <- function() {
  dplyr::tibble(
    id = c("s1", "s2", "s3", "s4", "s5"),
    drug = AMR::as.ab(rep("Ciprofloxacin", 5)),
    mic = AMR::as.mic(c("4", "0.25", "8", "0.06", "1")),
    pheno_clsi = AMR::as.sir(c("R", "S", "R", "S", "I")),
    ecoff = AMR::as.sir(c("NWT", "WT", "NWT", "WT", "NWT"))
  )
}

fx_toy_geno <- function() {
  dplyr::tibble(
    id = c("s1", "s1", "s2", "s3", "s5"),
    marker = c("gyrA_S83L", "parC_S80I", "qnrS1", "gyrA_S83L", "qnrS1"),
    drug_class = rep("Quinolones", 5),
    drug = AMR::as.ab(rep(NA_character_, 5))
  )
}
