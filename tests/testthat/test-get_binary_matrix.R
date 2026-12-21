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


# get_binary_matrix() --------------------------------------------------------

test_that("get_binary_matrix() encodes a toy example exactly", {
  bm <- suppressMessages(get_binary_matrix(
    geno_table = fx_toy_geno(),
    pheno_table = fx_toy_pheno(),
    pheno_drug = "Ciprofloxacin",
    geno_class = "Quinolones",
    sir_col = "pheno_clsi"
  ))
  bm <- bm[order(bm$id), ]

  # s4 has no genotype records, so it cannot be included
  expect_identical(bm$id, c("s1", "s2", "s3", "s5"))
  expect_s3_class(bm$pheno, "sir")
  expect_s3_class(bm$ecoff, "sir")

  # R is 1 for R only; NWT taken from the ecoff column
  expect_equal(bm$R, c(1, 0, 1, 0))
  expect_equal(bm$NWT, c(1, 0, 1, 1))

  expect_equal(bm$gyrA_S83L, c(1, 0, 1, 0))
  expect_equal(bm$parC_S80I, c(1, 0, 0, 0))
  expect_equal(bm$qnrS1, c(0, 1, 0, 1))

  # assay values are dropped by default
  expect_false(any(c("mic", "disk") %in% colnames(bm)))
})

test_that("get_binary_matrix() keeps only binary values in marker columns", {
  markers <- setdiff(colnames(fx_bm), fx_bm_fixed_cols)
  expect_gt(length(markers), 0)
  vals <- unique(unlist(lapply(fx_bm[markers], unique)))
  expect_true(all(vals %in% c(0, 1)))
  expect_true(all(fx_bm$R %in% c(0, 1)))
  expect_true(all(fx_bm$NWT %in% c(0, 1, NA)))
})

test_that("get_binary_matrix() returns one row per sample", {
  expect_false(anyDuplicated(fx_bm$id) > 0)
  expect_identical(nrow(fx_bm), length(unique(fx_bm$id)))
})

test_that("get_binary_matrix() R column agrees with the SIR column", {
  expect_equal(fx_bm$R, as.numeric(fx_bm$pheno == "R"))
})

test_that("get_binary_matrix() only includes markers of the requested class", {
  markers <- setdiff(colnames(fx_bm), fx_bm_fixed_cols)
  quinolone_markers <- unique(fx_geno$marker[fx_geno$drug_class == "Quinolones"])
  expect_true(all(markers %in% make.names(quinolone_markers) | markers %in% quinolone_markers))
})

test_that("get_binary_matrix() keeps assay values on request", {
  expect_s3_class(fx_bm$mic, "mic")

  bm_mic_only <- suppressMessages(get_binary_matrix(
    fx_geno_small, fx_pheno_small,
    pheno_drug = "Ciprofloxacin", geno_class = "Quinolones",
    sir_col = "pheno_clsi", keep_assay_values = TRUE,
    keep_assay_values_from = "mic"
  ))
  expect_true("mic" %in% colnames(bm_mic_only))
})

test_that("get_binary_matrix() can drop the SIR column", {
  bm <- suppressMessages(get_binary_matrix(
    fx_toy_geno(), fx_toy_pheno(),
    pheno_drug = "Ciprofloxacin", geno_class = "Quinolones",
    sir_col = "pheno_clsi", keep_SIR = FALSE
  ))
  expect_false("pheno" %in% colnames(bm))
  expect_true(all(c("R", "NWT") %in% colnames(bm)))
})

test_that("get_binary_matrix() accepts different drug name spellings", {
  run <- function(drug) {
    suppressMessages(get_binary_matrix(
      fx_toy_geno(), fx_toy_pheno(),
      pheno_drug = drug, geno_class = "Quinolones", sir_col = "pheno_clsi"
    ))
  }
  ref <- run("Ciprofloxacin")
  expect_identical(run("CIP"), ref)
  expect_identical(run("cipro"), ref)
})

test_that("get_binary_matrix() infers marker classes when geno_class is missing", {
  msgs <- capture_messages(
    bm <- get_binary_matrix(
      fx_toy_geno(), fx_toy_pheno(),
      pheno_drug = "Ciprofloxacin", sir_col = "pheno_clsi"
    )
  )
  expect_true(any(grepl("Quinolones", msgs)))
  expect_true(all(c("gyrA_S83L", "parC_S80I", "qnrS1") %in% colnames(bm)))
})

test_that("get_binary_matrix() honours most_resistant for duplicated results", {
  pheno <- dplyr::bind_rows(
    fx_toy_pheno(),
    dplyr::tibble(
      id = "s1", drug = AMR::as.ab("Ciprofloxacin"),
      mic = AMR::as.mic("0.03"), pheno_clsi = AMR::as.sir("S"),
      ecoff = AMR::as.sir("WT")
    )
  )
  most <- suppressMessages(get_binary_matrix(
    fx_toy_geno(), pheno, pheno_drug = "Ciprofloxacin",
    geno_class = "Quinolones", sir_col = "pheno_clsi", most_resistant = TRUE
  ))
  least <- suppressMessages(get_binary_matrix(
    fx_toy_geno(), pheno, pheno_drug = "Ciprofloxacin",
    geno_class = "Quinolones", sir_col = "pheno_clsi", most_resistant = FALSE
  ))
  expect_identical(sum(most$id == "s1"), 1L)
  expect_identical(sum(least$id == "s1"), 1L)
  expect_equal(most$R[most$id == "s1"], 1)
  expect_equal(least$R[least$id == "s1"], 0)
})

test_that("get_binary_matrix() uses custom sample and marker columns", {
  geno <- dplyr::rename(fx_toy_geno(), sample = id, gene_id = marker)
  pheno <- dplyr::rename(fx_toy_pheno(), isolate = id)
  # put the identifier columns last, so the defaults would pick the wrong one
  geno <- dplyr::relocate(geno, sample, .after = dplyr::last_col())
  pheno <- dplyr::relocate(pheno, isolate, .after = dplyr::last_col())

  bm <- suppressMessages(get_binary_matrix(
    geno, pheno,
    pheno_drug = "Ciprofloxacin", geno_class = "Quinolones",
    sir_col = "pheno_clsi", geno_sample_col = "sample",
    pheno_sample_col = "isolate", marker_col = "gene_id"
  ))
  expect_setequal(bm$id, c("s1", "s2", "s3", "s5"))
  expect_true(all(c("gyrA_S83L", "qnrS1") %in% colnames(bm)))
})

test_that("get_binary_matrix() validates its input", {
  expect_error(
    get_binary_matrix(fx_toy_geno(), fx_toy_pheno(), sir_col = "pheno_clsi"),
    "pheno_drug"
  )
  expect_error(
    suppressMessages(get_binary_matrix(fx_toy_geno(), fx_toy_pheno(),
      pheno_drug = "Ciprofloxacin", sir_col = "nonexistent"
    )),
    "not found in input phenotype data"
  )
  expect_error(
    suppressMessages(get_binary_matrix(fx_toy_geno(),
      dplyr::select(fx_toy_pheno(), -drug),
      pheno_drug = "Ciprofloxacin", sir_col = "pheno_clsi"
    )),
    "drug"
  )
  expect_error(
    suppressMessages(get_binary_matrix(
      dplyr::select(fx_toy_geno(), -drug_class), fx_toy_pheno(),
      pheno_drug = "Ciprofloxacin", sir_col = "pheno_clsi"
    )),
    "drug_class"
  )
  expect_error(
    suppressMessages(get_binary_matrix(fx_toy_geno(), fx_toy_pheno(),
      pheno_drug = "Meropenem", geno_class = "Quinolones",
      sir_col = "pheno_clsi"
    )),
    "not found"
  )
  geno_other <- fx_toy_geno()
  geno_other$id <- paste0("x", seq_len(nrow(geno_other)))
  expect_error(
    suppressMessages(get_binary_matrix(geno_other, fx_toy_pheno(),
      pheno_drug = "Ciprofloxacin", geno_class = "Quinolones",
      sir_col = "pheno_clsi"
    )),
    "No samples"
  )
})

test_that("get_binary_matrix() falls back to a 'pheno*' column with a warning", {
  pheno <- dplyr::rename(fx_toy_pheno(), pheno_x = pheno_clsi)
  expect_warning(
    bm <- suppressMessages(get_binary_matrix(fx_toy_geno(), pheno,
      pheno_drug = "Ciprofloxacin", geno_class = "Quinolones"
    )),
    "pheno_x"
  )
  expect_equal(sum(bm$R), 2)
})

# get_combo_matrix() ---------------------------------------------------------

test_that("get_combo_matrix() adds combination identifiers and counts", {
  cm <- get_combo_matrix(fx_bm_small)
  expect_true(all(c("combination_id", "marker_count") %in% colnames(cm)))
  expect_identical(nrow(cm), nrow(fx_bm_small))

  markers <- setdiff(colnames(fx_bm_small), fx_bm_fixed_cols)
  expect_equal(
    cm$marker_count[order(cm$id)],
    rowSums(as.data.frame(fx_bm_small[order(fx_bm_small$id), markers]))
  )
  # identical marker profiles share one combination_id
  profiles <- do.call(paste, as.data.frame(cm[, markers]))
  expect_identical(
    length(unique(cm$combination_id)),
    length(unique(profiles))
  )
})

test_that("get_combo_matrix() filters on available assay data", {
  bm <- fx_bm_small
  bm$mic[1:10] <- NA
  cm <- get_combo_matrix(bm, assay = "mic")
  expect_identical(nrow(cm), nrow(bm) - 10L)
  expect_error(get_combo_matrix(fx_bm_small, assay = "nonexistent"), "no column")
})
