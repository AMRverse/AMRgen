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
quiet_msg <- function(expr) suppressMessages(expr)

marker_cols <- function(bm) {
  setdiff(colnames(bm), c(fx_bm_fixed_cols, "combination_id", "marker_count"))
}

fx_solo <- quiet(solo_ppv(binary_matrix = fx_bm_small))

# solo_ppv() -----------------------------------------------------------------

test_that("solo_ppv() returns statistics and plots", {
  expect_named(fx_solo, c("solo_stats", "combined_plot", "solo_binary", "solo_binary_norange", "amr_binary", "plot_order"))
  expect_s3_class(fx_solo$combined_plot, "ggplot")
  expect_true(all(c("marker", "category", "x", "n", "ppv", "se", "ci.lower", "ci.upper") %in% colnames(fx_solo$solo_stats)))
  expect_setequal(unique(fx_solo$solo_stats$category), c("R", "NWT"))
})

test_that("solo_ppv() counts only samples carrying a single marker", {
  bm <- fx_bm_small
  markers <- marker_cols(bm)
  n_markers <- rowSums(as.data.frame(bm[, markers]))
  stats_r <- fx_solo$solo_stats[fx_solo$solo_stats$category == "R", ]

  for (m in stats_r$marker) {
    solo_rows <- bm[[m]] == 1 & n_markers == 1
    row <- stats_r[stats_r$marker == m, ]
    expect_identical(row$n, sum(solo_rows), info = m)
    expect_equal(row$x, sum(bm$R[solo_rows]), info = m)
    expect_equal(row$ppv, row$x / row$n, info = m)
  }
})

test_that("solo_ppv() keeps PPV and its CI within [0, 1]", {
  s <- fx_solo$solo_stats[!is.na(fx_solo$solo_stats$ppv), ]
  expect_true(all(s$ppv >= 0 & s$ppv <= 1))
  expect_true(all(s$ci.lower >= 0 & s$ci.upper <= 1))
  expect_true(all(s$ci.lower <= s$ppv + 1e-12 & s$ci.upper >= s$ppv - 1e-12))
})

test_that("solo_ppv() builds the binary matrix itself when needed", {
  s <- quiet(solo_ppv(
    geno_table = fx_geno_small, pheno_table = fx_pheno_small,
    pheno_drug = "Ciprofloxacin", geno_class = "Quinolones",
    sir_col = "pheno_clsi"
  ))
  common <- c("marker", "category", "x", "n", "ppv")
  expect_equal(
    dplyr::arrange(s$solo_stats[, common], category, marker),
    dplyr::arrange(fx_solo$solo_stats[, common], category, marker)
  )
})

test_that("solo_ppv() applies min_count to the plotted markers", {
  s <- quiet(solo_ppv(binary_matrix = fx_bm_small, min_count = 5))
  # statistics are kept for all solo markers, only the plot is filtered
  expect_equal(s$solo_stats, fx_solo$solo_stats)
  frequent <- unique(s$solo_stats$marker[s$solo_stats$n >= 5])
  expect_true(all(names(s$plot_order) %in% frequent))
  expect_lt(length(s$plot_order), length(fx_solo$plot_order))
})

test_that("solo_ppv() validates its input", {
  expect_error(
    quiet(solo_ppv(fx_geno_small, fx_pheno_small,
      pheno_drug = "Ciprofloxacin", sir_col = "nonexistent"
    )),
    "not found"
  )
  bm <- fx_bm_small
  markers <- marker_cols(bm)
  # give every sample at least two markers, so no solo markers remain
  bm[[markers[1]]] <- 1
  bm[[markers[2]]] <- 1
  expect_error(quiet(solo_ppv(binary_matrix = bm)), "No solo markers")
})

# amr_logistic() -------------------------------------------------------------

fx_logreg <- quiet(amr_logistic(binary_matrix = fx_bm_small, maf = 5))

test_that("amr_logistic() returns model summaries for R and NWT", {
  expect_named(fx_logreg, c("binary_matrix", "modelR", "modelNWT", "raw_modelR", "raw_modelNWT", "plot"))
  for (m in list(fx_logreg$modelR, fx_logreg$modelNWT)) {
    expect_s3_class(m, "model_summary")
    expect_true(all(c("marker", "est", "ci.lower", "ci.upper", "pval") %in% colnames(m)))
    expect_identical(m$marker[1], "(Intercept)")
    ok <- !is.na(m$est)
    expect_true(all(m$ci.lower[ok] <= m$est[ok] & m$est[ok] <= m$ci.upper[ok]))
    expect_true(all(m$pval[ok] >= 0 & m$pval[ok] <= 1))
  }
  expect_s3_class(fx_logreg$raw_modelR, "logistf")
  expect_s3_class(fx_logreg$plot, "ggplot")
})

test_that("amr_logistic() only models markers above the frequency threshold", {
  counts <- colSums(as.data.frame(fx_bm_small[, marker_cols(fx_bm_small)]))
  modelled <- setdiff(fx_logreg$modelR$marker, "(Intercept)")
  expect_true(all(counts[modelled] >= 5))
  expect_true(all(names(counts)[counts >= 5] %in% modelled))
})

test_that("amr_logistic() can fit standard glm models", {
  res <- quiet(amr_logistic(binary_matrix = fx_bm_small, maf = 5, fit_glm = TRUE))
  expect_s3_class(res$raw_modelR, "glm")
  expect_s3_class(res$modelR, "model_summary")
  expect_identical(res$modelR$marker, fx_logreg$modelR$marker)
})

test_that("amr_logistic() works directly from genotype and phenotype tables", {
  res <- quiet(amr_logistic(
    geno_table = fx_geno_small, pheno_table = fx_pheno_small,
    pheno_drug = "Ciprofloxacin", geno_class = "Quinolones",
    sir_col = "pheno_clsi", maf = 5
  ))
  expect_equal(res$modelR$est, fx_logreg$modelR$est)
})

# glm_details() and logistf_details() ----------------------------------------

set.seed(1)
toy_dat <- data.frame(
  R = stats::rbinom(100, 1, 0.3),
  geneA = stats::rbinom(100, 1, 0.2),
  geneB = stats::rbinom(100, 1, 0.5)
)

test_that("glm_details() extracts coefficients, p-values and CIs", {
  model <- stats::glm(R ~ ., data = toy_dat, family = stats::binomial(link = "logit"))
  d <- quiet(glm_details(model))
  expect_s3_class(d, "model_summary")
  expect_identical(d$marker, c("(Intercept)", "geneA", "geneB"))
  expect_equal(d$est, unname(stats::coef(model)))
  expect_equal(d$pval, unname(summary(model)$coefficients[, 4]))
  expect_true(all(d$ci.lower < d$est & d$est < d$ci.upper))
  expect_s3_class(ggplot2::autoplot(d), "ggplot")
})

test_that("glm_details() falls back to Wald intervals under separation", {
  # regression test: profile likelihood CIs used to fail with an error
  sep <- data.frame(R = rep(c(0, 1), each = 20), geneA = rep(c(0, 1), each = 20), geneB = rep(0:1, 20))
  model <- suppressWarnings(stats::glm(R ~ ., data = sep, family = stats::binomial()))
  w <- character(0)
  d <- withCallingHandlers(
    quiet_msg(glm_details(model)),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("Wald intervals", w)))
  expect_identical(d$marker, c("(Intercept)", "geneA", "geneB"))
  expect_false(anyNA(d$ci.lower))
})

test_that("logistf_details() extracts coefficients, p-values and CIs", {
  model <- logistf::logistf(R ~ ., data = toy_dat)
  d <- logistf_details(model)
  expect_s3_class(d, "model_summary")
  expect_identical(d$marker, c("(Intercept)", "geneA", "geneB"))
  expect_equal(d$est, unname(model$coefficients))
  expect_equal(d$pval, unname(model$prob))
  expect_equal(d$ci.lower, unname(model$ci.lower))
  expect_equal(d$ci.upper, unname(model$ci.upper))
})

# plot_estimates() and compare_estimates() -----------------------------------

toy_estimates <- dplyr::tibble(
  marker = c("(Intercept)", "var1", "var2", "var3"),
  pval = c(0.1, 0.03, 0.2, 0.04),
  ci.lower = c(-0.2, 0.1, -0.3, 0.2),
  ci.upper = c(0.5, 0.8, 0.4, 1.1),
  est = c(0.2, 0.5, 0.1, 0.7)
)

test_that("plot_estimates() plots all terms except the intercept", {
  p <- plot_estimates(toy_estimates)
  expect_s3_class(p, "ggplot")
  expect_setequal(as.character(p$data$marker), c("var1", "var2", "var3"))
  expect_identical(
    p$data$sig_binary[order(p$data$marker)],
    c(TRUE, FALSE, TRUE)
  )
})

test_that("plot_estimates() honours sig and marker_order", {
  p <- plot_estimates(toy_estimates, sig = 0.035)
  expect_identical(sum(p$data$sig_binary), 1L)
  p2 <- plot_estimates(toy_estimates, marker_order = c("var3", "var1", "var2"))
  expect_identical(p2$scales$get_scales("y")$limits, c("var3", "var1", "var2"))
})

test_that("compare_estimates() combines two models", {
  p <- compare_estimates(fx_logreg$modelR, fx_logreg$modelNWT, title1 = "R", title2 = "NWT")
  expect_s3_class(p, "ggplot")
  p2 <- compare_estimates(fx_logreg$modelR, fx_logreg$modelNWT, single_plot = FALSE)
  expect_true(inherits(p2, "ggplot") || inherits(p2, "patchwork"))
})

# merge_logreg_soloppv() and its plots ---------------------------------------

test_that("merge_logreg_soloppv() joins regression and solo PPV results", {
  solo_r <- fx_solo$solo_stats[fx_solo$solo_stats$category == "R", ]
  m <- quiet(merge_logreg_soloppv(fx_logreg$modelR, solo_r, title = "test"))
  expect_named(m, c("combined", "plot"))
  expect_false("(Intercept)" %in% m$combined$marker)
  expect_true(all(c("est", "pval", "ppv", "n") %in% colnames(m$combined)))
  expect_setequal(
    m$combined$marker,
    union(setdiff(fx_logreg$modelR$marker, "(Intercept)"), solo_r$marker)
  )
  expect_s3_class(m$plot, "ggplot")

  # regression test: plot = FALSE used to fail with "object 'to_plot' not found"
  m_noplot <- quiet(merge_logreg_soloppv(fx_logreg$modelR, solo_r, plot = FALSE))
  expect_equal(m_noplot$combined, m$combined)
  expect_null(m_noplot$plot)

  expect_s3_class(quiet(plot_combined_stats(m$combined)), "ggplot")
  expect_s3_class(quiet(plot_solo_logReg(m$combined)), "ggplot")
})
