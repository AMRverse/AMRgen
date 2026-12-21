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


quiet <- function(expr) suppressWarnings(suppressMessages(expr))

fx_upset <- quiet(amr_upset(fx_bm_small, assay = "mic"))
fx_ppv <- quiet(amr_ppv(fx_bm_small))

# amr_upset() ----------------------------------------------------------------

test_that("amr_upset() returns a plot, binary matrix and summary", {
  expect_named(fx_upset, c("plot", "binary_matrix", "summary"))
  expect_s3_class(fx_upset$plot, "patchwork")
  expect_true(all(c("combination_id", "marker_count") %in% colnames(fx_upset$binary_matrix)))
  expect_true(all(c(
    "marker_list", "marker_count", "n", "combination_id",
    "R.n", "R.ppv", "R.ci_lower", "R.ci_upper", "R.denom",
    "NWT.n", "NWT.ppv", "NWT.denom",
    "median_ignoreRanges", "median_excludeRangeValues"
  ) %in% colnames(fx_upset$summary)))
})

test_that("amr_upset() summary agrees with the binary matrix", {
  s <- fx_upset$summary
  bm <- fx_upset$binary_matrix
  expect_identical(sum(s$n), nrow(fx_bm_small))
  expect_true(all(s$R.n <= s$R.denom))
  expect_true(all(s$NWT.n <= s$NWT.denom))
  ok <- s$R.denom > 0
  expect_equal(s$R.ppv[ok], s$R.n[ok] / s$R.denom[ok])

  for (cid in utils::head(as.character(s$combination_id), 10)) {
    rows <- bm[as.character(bm$combination_id) == cid, ]
    srow <- s[as.character(s$combination_id) == cid, ]
    expect_identical(srow$n, nrow(rows), info = cid)
    expect_equal(srow$R.n, sum(rows$R, na.rm = TRUE), info = cid)
    expect_identical(srow$NWT.denom, sum(!is.na(rows$NWT)), info = cid)
  }

  none <- s[s$marker_count == 0, ]
  expect_identical(nrow(none), 1L)
  expect_identical(none$marker_list, "")
})

test_that("amr_upset() builds the binary matrix itself when needed", {
  u <- quiet(amr_upset(
    geno_table = fx_geno_small, pheno_table = fx_pheno_small,
    pheno_drug = "Ciprofloxacin", geno_class = "Quinolones",
    sir_col = "pheno_clsi", assay = "mic"
  ))
  cols <- c("marker_list", "n", "R.n", "NWT.n")
  expect_equal(
    dplyr::arrange(u$summary[, cols], marker_list),
    dplyr::arrange(fx_upset$summary[, cols], marker_list)
  )
})

test_that("amr_upset() validates its input", {
  expect_error(quiet(amr_upset(fx_bm_small, assay = "foo")), "must be 'mic' or 'disk'")
  expect_error(
    quiet(amr_upset(fx_bm_small, assay = "mic", min_set_size = 10000)),
    "minimum frequency"
  )
  bm <- fx_bm_small
  bm$mic <- NULL
  expect_error(quiet(amr_upset(bm, assay = "mic")), "mic")
})

# amr_ppv() ------------------------------------------------------------------

test_that("amr_ppv() returns PPV per marker combination", {
  expect_named(fx_ppv, c("plot", "binary_matrix", "summary"))
  expect_s3_class(fx_ppv$plot, "patchwork")
  # the PPV summary equals the upset summary without the assay statistics
  shared <- intersect(colnames(fx_ppv$summary), colnames(fx_upset$summary))
  expect_true(all(c("n", "R.n", "R.ppv", "NWT.n", "NWT.ppv") %in% shared))
  expect_equal(
    dplyr::arrange(fx_ppv$summary[, c("marker_list", "n", "R.n", "R.ppv")], marker_list),
    dplyr::arrange(fx_upset$summary[, c("marker_list", "n", "R.n", "R.ppv")], marker_list)
  )
})

test_that("amr_ppv() keeps PPV confidence intervals within [0, 1]", {
  s <- fx_ppv$summary[fx_ppv$summary$R.denom > 0, ]
  expect_true(all(s$R.ci_lower >= 0 & s$R.ci_upper <= 1))
  expect_true(all(s$R.ci_lower <= s$R.ppv + 1e-12 & s$R.ppv <= s$R.ci_upper + 1e-12))
})

test_that("amr_ppv() supports ordering and optional panels", {
  p <- quiet(amr_ppv(fx_bm_small, order = "frequency", plot_category = FALSE, print_category_counts = FALSE))
  expect_s3_class(p$plot, "patchwork")
  p2 <- quiet(amr_ppv(fx_bm_small, plot_assay = TRUE, assay = "mic"))
  expect_s3_class(p2$plot, "patchwork")
})

# assay_by_var() -------------------------------------------------------------

test_that("assay_by_var() plots an assay distribution for one drug", {
  p <- assay_by_var(ecoli_pheno, pheno_drug = "Ciprofloxacin", measure = "mic")
  expect_s3_class(p, "ggplot")
  expect_identical(nrow(p$data), sum(ecoli_pheno$drug == "CIP" & !is.na(ecoli_pheno$mic)))
  expect_true("range" %in% colnames(p$data))
})

test_that("assay_by_var() colours, facets and annotates breakpoints", {
  p <- quiet(assay_by_var(ecoli_pheno,
    pheno_drug = "Ciprofloxacin", measure = "mic", colour_by = "pheno_clsi",
    species = "E. coli", guideline = "CLSI 2025", facet_by = "method"
  ))
  expect_s3_class(p, "ggplot")
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomBar" %in% geoms)
  expect_true("GeomVline" %in% geoms)
  expect_s3_class(p$facet, "FacetWrap")

  p_manual <- assay_by_var(ecoli_pheno,
    pheno_drug = "Ciprofloxacin", measure = "mic", colour_by = "pheno_clsi",
    colours = c(S = "skyblue", I = "orange", R = "maroon")
  )
  expect_s3_class(p_manual, "ggplot")
})

test_that("assay_by_var() validates its input", {
  expect_error(assay_by_var(ecoli_pheno, pheno_drug = "Meropenem"), "not found")
  expect_error(
    assay_by_var(dplyr::select(ecoli_pheno, -mic), pheno_drug = "Ciprofloxacin"),
    "No 'mic' column"
  )
  expect_error(
    assay_by_var(ecoli_pheno, pheno_drug = "Ciprofloxacin", facet_by = "nope"),
    "Facet variable"
  )
  expect_warning(
    assay_by_var(ecoli_pheno, pheno_drug = "Ciprofloxacin", colour_by = "nope"),
    "Colour variable"
  )
})
