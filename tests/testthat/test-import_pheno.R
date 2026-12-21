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


# Expected standard columns of AMRgen phenotype tables
pheno_std_cols <- c("id", "drug", "mic", "disk", "guideline", "method", "platform", "pheno_provided", "spp_pheno")

expect_amrgen_pheno_classes <- function(x) {
  expect_s3_class(x, "data.frame")
  expect_true(all(c("id", "drug", "mic", "disk", "spp_pheno") %in% colnames(x)))
  expect_s3_class(x$drug, "ab")
  expect_s3_class(x$mic, "mic")
  expect_s3_class(x$disk, "disk")
  expect_s3_class(x$spp_pheno, "mo")
  if ("pheno_provided" %in% colnames(x)) expect_s3_class(x$pheno_provided, "sir")
}

import_ecoli_raw <- function(...) {
  # ecoli_pheno_raw lacks two optional NCBI columns, which triggers warnings
  suppressWarnings(suppressMessages(import_ncbi_pheno(ecoli_pheno_raw, ...)))
}

# import_ncbi_pheno() --------------------------------------------------------

test_that("import_ncbi_pheno() converts NCBI AST browser data", {
  x <- import_ecoli_raw()
  expect_amrgen_pheno_classes(x)
  expect_true(all(pheno_std_cols %in% colnames(x)))
  expect_identical(nrow(x), nrow(ecoli_pheno_raw))
  expect_identical(x$id, ecoli_pheno_raw$`#BioSample`)
  expect_true(all(x$drug == "CIP"))
  expect_true(all(as.character(x$spp_pheno) == "B_ESCHR_COLI"))
  # measurement sign and value are combined into one MIC
  expect_identical(
    as.character(x$mic),
    as.character(AMR::as.mic(paste0(
      gsub("==", "", ecoli_pheno_raw$`Measurement sign`),
      ecoli_pheno_raw$`MIC (mg/L)`
    )))
  )
  # no re-interpretation was requested
  expect_false(any(c("pheno_eucast", "pheno_clsi", "ecoff") %in% colnames(x)))
})

test_that("import_ncbi_pheno() warns about missing optional columns", {
  w <- character(0)
  withCallingHandlers(
    suppressMessages(import_ncbi_pheno(ecoli_pheno_raw)),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("Laboratory typing method", w)))
  expect_true(any(grepl("BioProject", w)))
})

test_that("import_ncbi_pheno() re-interprets on request", {
  x <- import_ecoli_raw(interpret_eucast = TRUE, interpret_clsi = TRUE, interpret_ecoff = TRUE)
  expect_s3_class(x$pheno_eucast, "sir")
  expect_s3_class(x$pheno_clsi, "sir")
  expect_s3_class(x$ecoff, "sir")
  # MICs of 64 and 256 mg/L ciprofloxacin are resistant under any guideline
  high <- x$mic >= 64
  expect_true(any(high))
  expect_true(all(x$pheno_eucast[high] == "R"))
  expect_true(all(x$pheno_clsi[high] == "R"))
  expect_true(all(x$ecoff[high] == "NWT"))
})

test_that("import_ncbi_pheno() handles NCBI cloud (BigQuery) data", {
  x <- suppressMessages(import_ncbi_pheno(staph_pheno_ncbi_cloud_raw))
  expect_amrgen_pheno_classes(x)
  expect_identical(nrow(x), nrow(staph_pheno_ncbi_cloud_raw))
  expect_setequal(as.character(unique(x$drug)), c("AMK", "DOX"))
  expect_true(all(as.character(x$spp_pheno) == "B_STPHY_AURS"))
})

test_that("import_ncbi_pheno() keeps class 'sir' when intermediate results occur", {
  # regression test: 'intermediate' values used to turn pheno_provided into
  # a plain character vector with the raw NCBI wording
  raw <- staph_pheno_ncbi_cloud_raw
  expect_true("intermediate" %in% raw$`Resistance phenotype`)
  x <- suppressMessages(import_ncbi_pheno(raw))
  expect_s3_class(x$pheno_provided, "sir")
  expect_true(all(as.character(x$pheno_provided) %in% c("S", "I", "R")))
  expect_identical(
    as.character(x$pheno_provided),
    unname(c(susceptible = "S", intermediate = "I", resistant = "R")[raw$`Resistance phenotype`])
  )
})

# import_ncbi_biosample() ----------------------------------------------------

test_that("import_ncbi_biosample() converts NCBI BioSample antibiograms", {
  x <- suppressMessages(import_ncbi_biosample(staph_pheno_ncbi_raw))
  expect_amrgen_pheno_classes(x)
  expect_identical(nrow(x), nrow(staph_pheno_ncbi_raw))
  expect_setequal(unique(x$id), unique(staph_pheno_ncbi_raw$id))
  expect_true(all(as.character(x$spp_pheno) == "B_STPHY_AURS"))
  # each row has an MIC or a disk zone, according to the typing method
  is_disk <- x$method == "disk diffusion"
  expect_true(all(!is.na(x$disk[is_disk])))
  expect_true(all(is.na(x$mic[is_disk])))
  expect_true(all(!is.na(x$mic[!is_disk])))
})

test_that("import_ncbi_biosample() re-interprets on request", {
  x <- suppressWarnings(suppressMessages(import_ncbi_biosample(staph_pheno_ncbi_raw,
    interpret_eucast = TRUE, interpret_ecoff = TRUE
  )))
  expect_s3_class(x$pheno_eucast, "sir")
  expect_s3_class(x$ecoff, "sir")
})

# import_pheno() -------------------------------------------------------------

test_that("import_pheno() dispatches to import_ncbi_pheno()", {
  via_wrapper <- suppressWarnings(suppressMessages(import_pheno(ecoli_pheno_raw, format = "ncbi")))
  direct <- import_ecoli_raw()
  expect_identical(via_wrapper, direct)
})

test_that("import_pheno() passes arguments through", {
  raw <- dplyr::rename(staph_pheno_ncbi_cloud_raw, isolate = BioSample)
  x <- suppressMessages(import_pheno(raw, "ncbi", sample_col = "isolate"))
  expect_amrgen_pheno_classes(x)
  expect_setequal(unique(x$id), unique(raw$isolate))
})

test_that("import_pheno() dispatches to import_ncbi_biosample()", {
  expect_identical(
    suppressMessages(import_pheno(staph_pheno_ncbi_raw, format = "ncbi_biosample")),
    suppressMessages(import_ncbi_biosample(staph_pheno_ncbi_raw))
  )
})

test_that("import_pheno() rejects unknown formats", {
  expect_error(import_pheno(ecoli_pheno_raw, format = "foo"), "Unknown format")
})

# interpret_pheno() ----------------------------------------------------------

test_that("interpret_pheno() adds interpretation columns", {
  x <- suppressWarnings(suppressMessages(interpret_pheno(import_ecoli_raw())))
  for (col in c("pheno_eucast", "pheno_clsi", "ecoff")) {
    expect_true(col %in% colnames(x), info = col)
    expect_s3_class(x[[col]], "sir")
  }
  # ECOFF interpretations only use WT/NWT/NI
  expect_true(all(as.character(x$ecoff) %in% c("WT", "NWT", "NI")))
})

test_that("interpret_pheno() only adds the requested interpretations", {
  x <- suppressWarnings(suppressMessages(interpret_pheno(
    import_ecoli_raw(),
    interpret_ecoff = FALSE, interpret_eucast = TRUE, interpret_clsi = FALSE
  )))
  expect_true("pheno_eucast" %in% colnames(x))
  expect_false(any(c("pheno_clsi", "ecoff") %in% colnames(x)))
})

test_that("interpret_pheno() works on a minimal user-made table", {
  ast <- dplyr::tibble(
    id = c("a", "b"),
    drug = AMR::as.ab(c("Ciprofloxacin", "Ciprofloxacin")),
    mic = AMR::as.mic(c("0.03", "16"))
  )
  x <- suppressWarnings(suppressMessages(interpret_pheno(ast,
    species = "Escherichia coli",
    interpret_ecoff = TRUE, interpret_eucast = TRUE, interpret_clsi = TRUE
  )))
  expect_identical(as.character(x$pheno_eucast), c("S", "R"))
  expect_identical(as.character(x$pheno_clsi), c("S", "R"))
  expect_identical(as.character(x$ecoff), c("WT", "NWT"))
})

# format_pheno() -------------------------------------------------------------

test_that("format_pheno() restores AMR classes after a round trip via file", {
  path <- tempfile(fileext = ".tsv")
  on.exit(unlink(path))
  readr::write_tsv(utils::head(ecoli_pheno, 20), path)
  x <- suppressMessages(format_pheno(path))
  expect_amrgen_pheno_classes(x)
  expect_s3_class(x$ecoff, "sir")
  expect_s3_class(x$pheno_clsi, "sir")
  expect_identical(x$id, utils::head(ecoli_pheno, 20)$id)
  expect_identical(as.character(x$mic), as.character(utils::head(ecoli_pheno, 20)$mic))
})

test_that("format_pheno() renames non-standard columns and interprets", {
  input <- data.frame(
    STRAIN = c("a", "b"),
    Antibiotic = c("cipro", "amoxicillin"),
    MIC = c("0.03", ">=32")
  )
  x <- suppressMessages(format_pheno(input,
    sample_col = "STRAIN", species = "E. coli",
    ab_col = "Antibiotic", mic_col = "MIC",
    interpret_eucast = TRUE
  ))
  expect_identical(x$id, c("a", "b"))
  expect_identical(as.character(x$drug), c("CIP", "AMX"))
  expect_s3_class(x$mic, "mic")
  expect_true(all(as.character(x$spp_pheno) == "B_ESCHR_COLI"))
  expect_identical(as.character(x$pheno_eucast), c("S", "R"))
})

# import_whonet_pheno() ------------------------------------------------------

test_that("import_whonet_pheno() converts WHONET wide data to long format", {
  x <- suppressWarnings(suppressMessages(import_whonet_pheno(AMR::WHONET)))
  expect_amrgen_pheno_classes(x)
  expect_true(all(pheno_std_cols %in% colnames(x)))
  expect_false(anyNA(x$drug))
  expect_false(anyNA(x$id))
  # long format: more rows than isolates
  expect_gt(nrow(x), nrow(AMR::WHONET))
})

# import_amrrules_predictions() ----------------------------------------------

test_that("import_amrrules_predictions() parses AMRrules output", {
  input <- data.frame(
    sample = c("x", "y", "z"),
    organism = rep("s__Escherichia coli", 3),
    drug = c("Ciprofloxacin", "Ampicillin", "Ciprofloxacin"),
    `clinical category` = c("R", NA, "S"),
    phenotype = c("nonwildtype", "wildtype", "wildtype"),
    check.names = FALSE
  )
  x <- suppressMessages(import_amrrules_predictions(input))
  expect_identical(x$id, c("x", "y", "z"))
  expect_s3_class(x$drug, "ab")
  expect_s3_class(x$spp_pheno, "mo")
  expect_true(all(as.character(x$spp_pheno) == "B_ESCHR_COLI"))
  expect_s3_class(x$`clinical category`, "sir")
  # a missing clinical category means no resistance was predicted
  expect_identical(as.character(x$`clinical category`), c("R", "S", "S"))
  expect_identical(as.character(x$phenotype), c("NWT", "WT", "WT"))
  expect_true(all(x$method == "genotyping"))
  expect_true(all(x$platform == "AMRFinderPlus + AMRrules"))
})

test_that("every import_pheno() format maps to an existing importer", {
  registry <- AMRgen:::.pheno_importers
  for (fmt in names(registry)) {
    fun <- registry[[fmt]]
    expect_true(is.function(get0(fun, envir = asNamespace("AMRgen"))), info = fmt)
    if (grepl("_ftp$", fmt)) expect_true(endsWith(fun, "_ftp"), info = fmt)
  }
})
