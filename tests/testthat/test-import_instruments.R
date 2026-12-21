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


# Instrument and repository importers, tested with small synthetic exports
# that follow the layouts documented for each function.

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

expect_amrgen_pheno <- function(x, platform = NULL) {
  expect_s3_class(x, "data.frame")
  expect_true(all(c("id", "drug", "mic", "disk", "pheno_provided") %in% colnames(x)))
  expect_s3_class(x$drug, "ab")
  expect_s3_class(x$mic, "mic")
  expect_s3_class(x$disk, "disk")
  expect_s3_class(x$pheno_provided, "sir")
  expect_identical(colnames(x)[1:4], c("id", "drug", "mic", "disk"))
  if (!is.null(platform)) expect_true(all(x$platform == platform))
}

# Vitek ----------------------------------------------------------------------

vitek_export <- function() {
  dplyr::tibble(
    `Lab ID` = c("V1", "V2"),
    `Organism Name` = c("Escherichia coli", "Escherichia coli"),
    `Collection Date` = c("2024-05-01", "2024-05-02"),
    `AM-Ampicillin` = c(">=32", "4"),
    `AM-Other-Instrument` = c("R", "S"),
    `AM-Other-Expertized` = c("R", "I"),
    `CIP-Ciprofloxacin` = c("<=0.25", "TRM"),
    `CIP-Other-Instrument` = c("S", "R"),
    `CIP-Other-Expertized` = c("S", "R"),
    `ESBL-ESBL screen` = c("POS", "NEG"),
    `Family - Beta-lactams` = c("ESBL", "Wild")
  )
}

test_that("import_vitek_pheno() converts a wide Vitek export", {
  x <- quiet(import_vitek_pheno(vitek_export(), instrument_guideline = "EUCAST 2025", source = "test"))
  expect_amrgen_pheno(x, platform = "Vitek")
  expect_identical(nrow(x), 6L)
  expect_false(any(grepl("^Family", colnames(x))))
  expect_true(all(x$guideline == "EUCAST 2025"))
  expect_true(all(x$source == "test"))
  expect_true(all(as.character(x$spp_pheno) == "B_ESCHR_COLI"))
  expect_true("collection_date" %in% colnames(x))

  amp <- x[x$drug == "AMP", ]
  expect_identical(as.character(amp$mic), c(">=32", "4"))
  # expertised interpretations are used by default
  expect_identical(as.character(amp$pheno_provided), c("R", "I"))

  # 'TRM' (terminated: growth in all wells) is resistant without an MIC
  cip2 <- x[x$drug == "CIP" & x$id == "V2", ]
  expect_true(is.na(cip2$mic))
  expect_identical(as.character(cip2$pheno_provided), "R")

  # POS/NEG screening tests become R/S with method 'screening'
  screen <- x[x$method == "screening", ]
  expect_identical(nrow(screen), 2L)
  expect_identical(as.character(screen$pheno_provided), c("R", "S"))
})

test_that("import_vitek_pheno() can use instrument interpretations and drop dates", {
  x <- quiet(import_vitek_pheno(vitek_export(), use_expertized = FALSE, include_dates = FALSE))
  amp <- x[x$drug == "AMP", ]
  expect_identical(as.character(amp$pheno_provided), c("R", "S"))
  expect_false("collection_date" %in% colnames(x))
})

test_that("import_vitek_pheno() reads files and validates input", {
  path <- tempfile(fileext = ".csv")
  on.exit(unlink(path))
  readr::write_csv(vitek_export(), path)
  from_file <- quiet(import_vitek_pheno(path))
  expect_amrgen_pheno(from_file, platform = "Vitek")
  expect_identical(nrow(from_file), 6L)

  expect_error(import_vitek_pheno(vitek_export(), sample_col = "nope"), "Invalid column name")
  expect_error(
    import_vitek_pheno(dplyr::tibble(`Lab ID` = "a", other = 1)),
    "No antibiotic columns"
  )
})

test_that("import_pheno() dispatches to import_vitek_pheno()", {
  expect_identical(
    quiet(import_pheno(vitek_export(), format = "vitek")),
    quiet(import_vitek_pheno(vitek_export()))
  )
})

# MicroScan ------------------------------------------------------------------

test_that("import_microscan_pheno() converts an English MicroScan export", {
  input <- dplyr::tibble(
    Sample = c("M1", "M2"),
    Microorganism = c("Escherichia coli", "Klebsiella pneumoniae"),
    `Ampicillin MIC` = c(">16", "8"),
    `Ampicillin Interpretation` = c("R", "S*"),
    `Ciprofloxacin MIC` = c("<=0.25", "N/R"),
    `Ciprofloxacin Interpretation` = c("S", "")
  )
  x <- quiet(import_microscan_pheno(input))
  expect_amrgen_pheno(x, platform = "MicroScan")
  expect_identical(nrow(x), 4L)
  expect_setequal(as.character(x$drug), c("AMP", "CIP"))
  expect_identical(
    as.character(x$spp_pheno[x$id == "M2"][1]),
    "B_KLBSL_PNMN"
  )
  amp <- x[x$drug == "AMP", ]
  expect_identical(as.character(amp$mic), c(">16", "8"))
  # trailing asterisks (expert-modified results) are removed
  expect_identical(as.character(amp$pheno_provided), c("R", "S"))
  # 'N/R' (not reported) gives a missing MIC
  expect_true(is.na(x$mic[x$id == "M2" & x$drug == "CIP"]))
})

test_that("import_microscan_pheno() translates non-English exports", {
  input <- dplyr::tibble(
    Muestra = "S1",
    Microorganismo = "Escherichia coli",
    `Ampicilina CIM` = ">16",
    sir = "R"
  )
  colnames(input)[4] <- "Ampicilina Interpretaci\u00f3n"
  x <- quiet(import_microscan_pheno(input))
  expect_identical(x$id, "S1")
  expect_identical(as.character(x$drug), "AMP")
  expect_identical(as.character(x$pheno_provided), "R")
})

test_that("import_microscan_pheno() validates input", {
  expect_error(
    import_microscan_pheno(dplyr::tibble(foo = "a", `Ampicillin MIC` = "8")),
    "auto-detect sample column"
  )
  expect_error(
    import_microscan_pheno(dplyr::tibble(Sample = "a", other = "8")),
    "No antibiotic MIC columns"
  )
})

# Sensititre -----------------------------------------------------------------

write_sensititre <- function(sep = "\t") {
  path <- tempfile(fileext = ".txt")
  row <- function(id, org, ...) {
    paste(c("01", "PLATE1", "x", "x", "x", "x", id, "PANEL1", "x", org, "x", "Blood",
      "2024-05-01 10:00:00", ...), collapse = sep)
  }
  writeLines(c(
    row("S1", "eco", "AMP", ">16", "RESIST", "CIP", "<= 0.25", "SUSC"),
    row("S2", "eco", "AMP", "4", "SUSC", "CIP", "0,5", "SUSIE")
  ), path)
  path
}

test_that("import_sensititre_pheno() parses headerless Sensititre exports", {
  path <- write_sensititre()
  on.exit(unlink(path))
  x <- quiet(import_sensititre_pheno(path))
  expect_amrgen_pheno(x, platform = "Sensititre")
  expect_identical(nrow(x), 4L)
  expect_identical(x$id, c("S1", "S1", "S2", "S2"))
  expect_identical(as.character(x$drug), c("AMP", "CIP", "AMP", "CIP"))
  # spaces after the sign and decimal commas are handled
  expect_identical(as.character(x$mic), c(">16", "<=0.25", "4", "0.5"))
  # SUSIE is EUCAST's 'susceptible, increased exposure'
  expect_identical(as.character(x$pheno_provided), c("R", "S", "S", "I"))
  expect_true(all(as.character(x$spp_pheno) == "B_ESCHR_COLI"))
})

test_that("import_sensititre_pheno() handles comma-separated files", {
  path <- write_sensititre(sep = ",")
  on.exit(unlink(path))
  # the decimal comma would split the value; only check the structure
  x <- quiet(import_sensititre_pheno(path))
  expect_true(all(c("S1", "S2") %in% x$id))
})

test_that("import_sensititre_pheno() validates input", {
  expect_error(import_sensititre_pheno(ecoli_pheno_raw), "requires a file path")
  empty <- tempfile(fileext = ".txt")
  on.exit(unlink(empty))
  writeLines(character(0), empty)
  expect_error(quiet(import_sensititre_pheno(empty)), "No data found")
})

# Phoenix --------------------------------------------------------------------

phoenix_long <- function() {
  data.frame(
    Sample = c("P1", "P1", "P2"),
    Organism = "Escherichia coli",
    Antimicrobial = c("Ampicillin", "Ciprofloxacin", "Ampicillin"),
    MIC = c(">16", "\u22640.25", "8"),
    Interp = c("R", "S", "S"),
    `Final (SIR)` = c("R", "S", "I"),
    check.names = FALSE
  )
}

test_that("import_phoenix_pheno() converts a named-header export", {
  x <- quiet(import_phoenix_pheno(phoenix_long(), instrument_guideline = "CLSI 2018"))
  expect_amrgen_pheno(x, platform = "Phoenix")
  expect_identical(x$id, c("P1", "P1", "P2"))
  expect_identical(as.character(x$drug), c("AMP", "CIP", "AMP"))
  # the unicode 'less than or equal to' sign is converted
  expect_identical(as.character(x$mic), c(">16", "<=0.25", "8"))
  # final (expertised) interpretation is preferred by default
  expect_identical(as.character(x$pheno_provided), c("R", "S", "I"))
  expect_true(all(x$guideline == "CLSI 2018"))

  x_inst <- quiet(import_phoenix_pheno(phoenix_long(), use_expertized = FALSE))
  expect_identical(as.character(x_inst$pheno_provided), c("R", "S", "S"))
})

test_that("import_phoenix_pheno() handles wide exports", {
  wide <- data.frame(
    Sample = c("W1", "W2"),
    Organism = "Escherichia coli",
    `AMP (MIC)` = c(">16", "4"),
    `AMP (Interp)` = c("R", "S"),
    `AMP (Expert)` = c("R", ""),
    `CIP (MIC)` = c("0.5", "1"),
    `CIP (Interp)` = c("S", "R"),
    check.names = FALSE
  )
  x <- quiet(import_phoenix_pheno(wide))
  expect_identical(nrow(x), 4L)
  expect_setequal(as.character(x$drug), c("AMP", "CIP"))
  # an empty expert call falls back to the instrument interpretation
  expect_identical(as.character(x$pheno_provided[x$id == "W2" & x$drug == "AMP"]), "S")
})

test_that("import_phoenix_pheno() reads tab-delimited reports with trailing sections", {
  path <- tempfile(fileext = ".txt")
  on.exit(unlink(path))
  writeLines(c(
    "Phoenix report",
    "Sample\tOrganism\tAntimicrobial\tMIC\tInterp",
    "P1\tEscherichia coli\tAmpicillin\t>16\tR",
    "P1\tEscherichia coli\tCiprofloxacin\t0.25\tS",
    "",
    "Resistance Markers",
    "ESBL\tPositive"
  ), path)
  x <- quiet(import_phoenix_pheno(path))
  expect_identical(nrow(x), 2L)
  expect_identical(as.character(x$drug), c("AMP", "CIP"))
})

test_that("import_phoenix_pheno() validates input", {
  expect_error(
    quiet(import_phoenix_pheno(data.frame(Sample = "a", foo = "b"))),
    "drug/antimicrobial column"
  )
  expect_error(
    quiet(import_phoenix_pheno(phoenix_long(), drug_col = "nope")),
    "not found"
  )
  expect_error(
    quiet(import_phoenix_pheno(phoenix_long(), drug_col = 99)),
    "out of range"
  )
})

# SIRscan --------------------------------------------------------------------

write_sirscan <- function(type) {
  path <- tempfile(pattern = type, fileext = ".csv")
  header <- c("Institution;X", "Laboratoire;Y", "Export;2025-01-01", "Periode;2024")
  body <- switch(type,
    INTERPR = c("P1;Escherichia coli;2024-05-01;R;S;S", "P2;Escherichia coli;2024-05-02;S;R;R"),
    CMI = c("P1;Escherichia coli;2024-05-01;>16;0,25;", "P2;Escherichia coli;2024-05-02;4;2;"),
    DIAM = c("P1;Escherichia coli;2024-05-01;;;20", "P2;Escherichia coli;2024-05-02;;;9")
  )
  writeLines(c(header, "Patient;Germe;Date prelevement;AMP;CIP;S", body), path)
  path
}

test_that("import_sirscan_pheno() works with its default code table", {
  # regression test: the default 'sirscan_codes = sirscan_codes' used to fail
  # with a recursive default argument reference
  interpr <- write_sirscan("INTERPR")
  on.exit(unlink(interpr))
  x <- quiet(import_sirscan_pheno(interpr_file = interpr))
  expect_amrgen_pheno(x, platform = "SIRscan")
  # SIRscan code 'S' is streptomycin, not resolved by AMR::as.ab() alone
  expect_setequal(as.character(x$drug), c("AMP", "CIP", "STR1"))
})

test_that("import_sirscan_pheno() combines MIC, disk and interpretation files", {
  files <- c(write_sirscan("INTERPR"), write_sirscan("CMI"), write_sirscan("DIAM"))
  on.exit(unlink(files))
  x <- quiet(import_sirscan_pheno(
    interpr_file = files[1], mic_file = files[2], disk_file = files[3],
    instrument_guideline = "EUCAST 2023"
  ))
  expect_identical(nrow(x), 6L)
  p1 <- x[x$id == "P1", ]
  expect_identical(as.character(p1$mic[p1$drug == "AMP"]), ">16")
  expect_identical(as.character(p1$mic[p1$drug == "CIP"]), "0.25")
  expect_identical(as.integer(p1$disk[p1$drug == "STR1"]), 20L)
  expect_identical(p1$method[p1$drug == "STR1"], "disk diffusion")
  expect_identical(p1$method[p1$drug == "AMP"], "broth dilution")
  expect_identical(as.character(p1$pheno_provided), c("R", "S", "S"))
  expect_true(all(as.character(x$spp_pheno) == "B_ESCHR_COLI"))
  expect_s3_class(x$collection_date, "Date")
  expect_true(all(x$guideline == "EUCAST 2023"))
})

test_that("import_sirscan_pheno() validates input", {
  expect_error(import_sirscan_pheno(), "At least one")
  expect_error(import_sirscan_pheno(mic_file = tempfile()), "File not found")
})

# EBI ------------------------------------------------------------------------

test_that("import_ebi_pheno() converts EBI AMR portal web exports", {
  # regression test: disk zones given as e.g. '12 mm' used to become NA
  input <- dplyr::tibble(
    `phenotype-BioSample_ID` = c("SAMEA1", "SAMEA2"),
    `phenotype-organism` = "Escherichia coli",
    `phenotype-antibiotic_name` = c("ciprofloxacin", "ampicillin"),
    `phenotype-gen_measurement` = c("0.5 mg/L", "12 mm"),
    `phenotype-platform` = "Vitek",
    `phenotype-laboratory_typing_method` = c("MIC", "disk diffusion"),
    `phenotype-ast_standard` = "EUCAST",
    `phenotype-AMR_associated_publications` = "12345",
    `phenotype-resistance_phenotype` = c("resistant", "susceptible")
  )
  x <- quiet(import_ebi_pheno(input))
  expect_amrgen_pheno(x)
  expect_identical(x$id, c("SAMEA1", "SAMEA2"))
  expect_identical(as.character(x$drug), c("CIP", "AMP"))
  expect_identical(as.character(x$mic), c("0.5", NA))
  expect_identical(as.integer(x$disk), c(NA, 12L))
  expect_identical(as.character(x$pheno_provided), c("R", "S"))
  expect_true(all(x$source == "12345"))
  expect_error(import_ebi_pheno(input, sample_col = "nope"), "Invalid column name")
})

test_that("import_ebi_pheno_ftp() converts EBI AMR portal FTP data", {
  input <- dplyr::tibble(
    BioSample_ID = c("SAMEA1", "SAMEA2", "SAMEA3"),
    species = "Escherichia coli",
    antibiotic_name = c("ciprofloxacin", "ampicillin", "gentamicin"),
    measurement = c("0.5", "12", "2"),
    measurement_sign = c("<=", "==", "=="),
    measurement_units = c("mg/L", "mm", "mg/L"),
    laboratory_typing_method = c("broth dilution", "disk diffusion", "broth dilution"),
    platform = NA_character_,
    ast_standard = "CLSI",
    AMR_associated_publications = NA_character_,
    resistance_phenotype = c("susceptible", "resistant", "intermediate")
  )
  x <- quiet(import_ebi_pheno_ftp(input))
  expect_amrgen_pheno(x)
  expect_identical(x$id, input$BioSample_ID)
  expect_identical(as.character(x$drug), c("CIP", "AMP", "GEN"))
  expect_identical(as.character(x$mic), c("<=0.5", NA, "2"))
  expect_identical(as.integer(x$disk), c(NA, 12L, NA))
  expect_identical(as.character(x$pheno_provided), c("S", "R", "I"))
  expect_identical(
    quiet(import_pheno(input, format = "ebi_ftp")),
    x
  )
})
