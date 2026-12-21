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


ncbi_export_cols <- c(
  "sample_name", "antibiotic", "resistance_phenotype", "measurement_sign",
  "measurement", "measurement_units", "laboratory_typing_method",
  "testing_standard", "laboratory_typing_platform", "vendor",
  "laboratory_typing_method_version_or_reagent"
)

ebi_export_cols <- c(
  "biosample_id", "species", "antibiotic_name", "ast_standard",
  "breakpoint_version", "laboratory_typing_method", "measurement",
  "measurement_units", "measurement_sign", "resistance_phenotype", "platform"
)

# export_ncbi_pheno() --------------------------------------------------------

test_that("export_ncbi_pheno() returns the NCBI antibiogram layout", {
  x <- export_ncbi_pheno(ecoli_pheno)
  expect_s3_class(x, "data.frame")
  expect_identical(colnames(x), ncbi_export_cols)
  expect_identical(nrow(x), nrow(ecoli_pheno))
  expect_identical(x$sample_name, ecoli_pheno$id)
  expect_true(all(x$antibiotic == "ciprofloxacin"))
})

test_that("export_ncbi_pheno() translates values to NCBI vocabulary", {
  x <- export_ncbi_pheno(utils::head(ecoli_pheno, 5))
  expect_identical(
    x$resistance_phenotype,
    c("resistant", "resistant", "resistant", "resistant", "susceptible")
  )
  expect_identical(x$measurement_sign, c("=", "=", ">=", ">=", "<="))
  expect_identical(x$measurement, c("256", "64", "4", "4", "0.25"))
  expect_true(all(x$measurement_units == "mg/L"))
  # broth dilution is exported as 'MIC'; Etest is not a permitted value
  expect_identical(x$laboratory_typing_method, c("MIC", "missing", "MIC", "MIC", "MIC"))
  expect_true(all(x$resistance_phenotype %in% c("susceptible", "intermediate", "resistant", "not defined", "nonsusceptible", "susceptible-dose dependent")))
})

test_that("export_ncbi_pheno() exports disk zones in mm", {
  x <- export_ncbi_pheno(staph_pheno_ncbi)
  disk_rows <- !is.na(staph_pheno_ncbi$disk)
  expect_true(any(disk_rows))
  expect_true(all(x$measurement_units[disk_rows] == "mm"))
  expect_true(all(x$laboratory_typing_method[disk_rows] == "disk diffusion"))
  expect_identical(x$measurement[disk_rows], as.character(as.integer(staph_pheno_ncbi$disk[disk_rows])))
})

test_that("export_ncbi_pheno() writes a TSV file", {
  path <- tempfile(fileext = ".tsv")
  on.exit(unlink(path))
  res <- export_ncbi_pheno(utils::head(ecoli_pheno, 10), file = path)
  expect_true(file.exists(path))
  back <- utils::read.delim(path, colClasses = "character", na.strings = "")
  expect_identical(colnames(back), ncbi_export_cols)
  expect_identical(nrow(back), 10L)
  expect_identical(back$sample_name, utils::head(ecoli_pheno, 10)$id)
})

test_that("export_ncbi_pheno() protects existing files", {
  path <- tempfile(fileext = ".tsv")
  on.exit(unlink(path))
  export_ncbi_pheno(utils::head(ecoli_pheno, 2), file = path)
  expect_error(
    export_ncbi_pheno(utils::head(ecoli_pheno, 2), file = path),
    "already exists"
  )
  expect_no_error(export_ncbi_pheno(utils::head(ecoli_pheno, 3), file = path, overwrite = TRUE))
  expect_identical(nrow(utils::read.delim(path)), 3L)
})

test_that("export_ncbi_pheno() validates its input", {
  expect_error(export_ncbi_pheno(ecoli_pheno, file = tempfile(fileext = ".csv")), "file extension")
  expect_error(export_ncbi_pheno(dplyr::select(ecoli_pheno, -id)), "Missing required column")
  expect_warning(
    export_ncbi_pheno(dplyr::select(utils::head(ecoli_pheno, 3), -mic, -disk)),
    "Neither 'mic' nor 'disk'"
  )
})

test_that("export_ncbi_pheno() output can be imported again", {
  exported <- export_ncbi_pheno(staph_pheno_ncbi)
  reimported <- dplyr::tibble(
    id = exported$sample_name,
    Antibiotic = exported$antibiotic,
    `Resistance phenotype` = exported$resistance_phenotype,
    `Measurement sign` = exported$measurement_sign,
    `Measurement` = exported$measurement,
    `Measurement units` = exported$measurement_units,
    `Laboratory typing method` = exported$laboratory_typing_method,
    `Laboratory typing platform` = exported$laboratory_typing_platform,
    Vendor = exported$vendor,
    `Laboratory typing method version or reagent` = exported$laboratory_typing_method_version_or_reagent,
    `Testing standard` = exported$testing_standard,
    organism = "Staphylococcus aureus"
  )
  x <- suppressWarnings(suppressMessages(import_ncbi_biosample(reimported)))
  expect_identical(x$id, staph_pheno_ncbi$id)
  expect_identical(as.character(x$drug), as.character(staph_pheno_ncbi$drug))
  expect_identical(as.character(x$mic), as.character(staph_pheno_ncbi$mic))
  expect_identical(as.character(x$disk), as.character(staph_pheno_ncbi$disk))
  expect_identical(as.character(x$pheno_provided), as.character(staph_pheno_ncbi$pheno_provided))
})

# export_ebi_pheno() ---------------------------------------------------------

test_that("export_ebi_pheno() returns the EBI antibiogram layout", {
  x <- export_ebi_pheno(staph_pheno_ebi)
  expect_s3_class(x, "data.frame")
  expect_identical(colnames(x), ebi_export_cols)
  expect_identical(nrow(x), nrow(staph_pheno_ebi))
  expect_identical(x$biosample_id, staph_pheno_ebi$id)
  expect_true(all(x$species == "Staphylococcus aureus"))
  expect_setequal(unique(x$antibiotic_name), c("Amikacin", "Doxycycline"))
  expect_true(all(x$resistance_phenotype %in% c("susceptible", "intermediate", "resistant", NA)))
})

test_that("export_ebi_pheno() writes one JSON file per BioSample", {
  skip_if_not_installed("jsonlite")
  outdir <- tempfile("ebi_json")
  dir.create(outdir)
  on.exit(unlink(outdir, recursive = TRUE))
  data <- staph_pheno_ebi[staph_pheno_ebi$id %in% unique(staph_pheno_ebi$id)[1:3], ]
  suppressMessages(export_ebi_pheno(data,
    breakpoint_version = "EUCAST 2015",
    submission_account = "Webin-000",
    output_dir = outdir
  ))
  files <- list.files(outdir, pattern = "\\.json$")
  expect_length(files, 3)
  parsed <- jsonlite::fromJSON(file.path(outdir, files[1]), simplifyVector = FALSE)
  expect_type(parsed, "list")
})
