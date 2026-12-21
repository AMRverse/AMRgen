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


marker_cols <- function(bm) {
  setdiff(colnames(bm), c(fx_bm_fixed_cols, "combination_id", "marker_count"))
}

# concordance() --------------------------------------------------------------

test_that("concordance() returns an amr_concordance object", {
  co <- concordance(fx_bm_small, N_boot = 10)
  expect_s3_class(co, "amr_concordance")
  expect_named(co, c("conf_mat", "metrics", "data", "markers_used", "truth_col", "n", "prediction_rule"))
  expect_setequal(co$truth_col, c("R", "NWT"))
  expect_identical(co$prediction_rule, "any")
  expect_setequal(unique(co$metrics$outcome), c("R", "NWT"))
  expect_setequal(
    unique(co$metrics$metric),
    c("sens", "spec", "ppv", "npv", "accuracy", "kap", "f_meas", "VME", "ME")
  )
})

test_that("concordance() metrics match a manual calculation", {
  co <- concordance(fx_bm_small, truth = "R", N_boot = 10)
  bm <- fx_bm_small
  pred <- as.integer(rowSums(as.data.frame(bm[, marker_cols(bm)])) > 0)
  truth <- bm$R
  tp <- sum(pred == 1 & truth == 1)
  tn <- sum(pred == 0 & truth == 0)
  fp <- sum(pred == 1 & truth == 0)
  fn <- sum(pred == 0 & truth == 1)

  m <- stats::setNames(co$metrics$estimate, co$metrics$metric)
  expect_equal(unname(m["sens"]), tp / (tp + fn))
  expect_equal(unname(m["spec"]), tn / (tn + fp))
  expect_equal(unname(m["ppv"]), tp / (tp + fp))
  expect_equal(unname(m["npv"]), tn / (tn + fn))
  expect_equal(unname(m["accuracy"]), (tp + tn) / (tp + tn + fp + fn))
  # very major error: resistant isolates predicted susceptible
  expect_equal(unname(m["VME"]), fn / (tp + fn))
  # major error: susceptible isolates predicted resistant
  expect_equal(unname(m["ME"]), fp / (tn + fp))

  expect_identical(unname(co$n["R"]), nrow(bm))
  expect_equal(sum(co$conf_mat$R), nrow(bm))
  expect_equal(co$data$R_pred, pred)
})

test_that("concordance() confidence intervals contain the estimate", {
  co <- concordance(fx_bm_small, N_boot = 50)
  ok <- !is.na(co$metrics$lower_ci) & !is.na(co$metrics$upper_ci)
  expect_true(any(ok))
  expect_true(all(co$metrics$lower_ci[ok] <= co$metrics$estimate[ok] + 1e-12))
  expect_true(all(co$metrics$upper_ci[ok] >= co$metrics$estimate[ok] - 1e-12))
})

test_that("concordance() supports marker selection", {
  co <- concordance(fx_bm_small, markers = c("gyrA_S83L", "qnrS1"), truth = "R", N_boot = 10)
  expect_setequal(co$markers_used$R, c("gyrA_S83L", "qnrS1"))
  expect_equal(
    co$data$R_pred,
    as.integer(fx_bm_small$gyrA_S83L == 1 | fx_bm_small$qnrS1 == 1)
  )

  co_ex <- concordance(fx_bm_small, exclude_markers = "gyrA_S83L", truth = "R", N_boot = 10)
  expect_false("gyrA_S83L" %in% co_ex$markers_used$R)

  expect_warning(
    concordance(fx_bm_small, markers = c("gyrA_S83L", "notamarker"), truth = "R", N_boot = 10),
    "notamarker"
  )
})

test_that("concordance() applies integer and 'all' prediction rules", {
  markers <- c("gyrA_S83L", "parC_S80I", "qnrS1")
  n_present <- rowSums(as.data.frame(fx_bm_small[, markers]))

  co2 <- concordance(fx_bm_small, markers = markers, prediction_rule = 2, truth = "R", N_boot = 10)
  expect_equal(co2$data$R_pred, as.integer(n_present >= 2))

  co_all <- concordance(fx_bm_small, markers = markers, prediction_rule = "all", truth = "R", N_boot = 10)
  expect_equal(co_all$data$R_pred, as.integer(n_present == length(markers)))
})

test_that("concordance() accepts a user-defined prediction column", {
  bm <- fx_bm_small
  bm$my_pred <- as.integer(bm$gyrA_S83L == 1)
  co <- concordance(bm, prediction_col = "my_pred", truth = "R", N_boot = 10)
  expect_equal(co$conf_mat$R[1, 1], sum(bm$my_pred == 1 & bm$R == 1))
})

test_that("concordance() filters markers on solo PPV and minimum count", {
  solo <- suppressWarnings(solo_ppv(binary_matrix = fx_bm_small))
  co <- concordance(fx_bm_small,
    ppv_threshold = 0.5, solo_ppv_results = solo,
    truth = "R", N_boot = 10
  )
  keep <- solo$solo_stats$marker[solo$solo_stats$category == "R" & solo$solo_stats$ppv >= 0.5]
  expect_true(all(co$markers_used$R %in% keep))

  co_min <- concordance(fx_bm_small, min_count = 10, truth = "R", N_boot = 10)
  counts <- colSums(as.data.frame(fx_bm_small[, co_min$markers_used$R]))
  expect_true(all(counts >= 10))
})

test_that("concordance() uses logistic regression and combination PPV", {
  lr <- suppressWarnings(suppressMessages(amr_logistic(binary_matrix = fx_bm_small, maf = 5)))
  co_lr <- concordance(fx_bm_small, prediction_rule = "logistic", logreg_results = lr, truth = "R", N_boot = 10)
  expect_s3_class(co_lr, "amr_concordance")
  expect_true(all(co_lr$data$R_pred %in% c(0, 1)))

  ppv <- suppressWarnings(suppressMessages(amr_ppv(fx_bm_small, plot_category = FALSE)))
  co_ppv <- concordance(fx_bm_small,
    prediction_rule = "combo_ppv", ppv_results = ppv,
    ppv_threshold = 0.5, truth = "R", N_boot = 10
  )
  expect_s3_class(co_ppv, "amr_concordance")
})

test_that("concordance() validates its input", {
  expect_error(concordance(list()), "must be a data frame")
  expect_error(concordance(fx_bm_small, truth = "X"), "should be one of")
  expect_error(concordance(fx_bm_small, prediction_rule = "some"), "should be one of")
  expect_error(concordance(fx_bm_small, prediction_rule = 0), "prediction_rule")
  expect_error(concordance(fx_bm_small, prediction_rule = "logistic"), "logreg_results")
  expect_error(concordance(fx_bm_small, prediction_rule = "combo_ppv"), "ppv_results")
  expect_error(concordance(fx_bm_small, prediction_col = "nope"), "not found")
  expect_error(concordance(fx_bm_small, ppv_threshold = 0.5), "solo_ppv_results")
  expect_error(concordance(fx_bm_small, pval_threshold = 0.05), "logreg_results")
  expect_error(concordance(fx_bm_small, min_count = -1), "min_count")
  expect_error(concordance(fx_bm_small[, intersect(fx_bm_fixed_cols, colnames(fx_bm_small))]), "No marker columns")
  expect_error(
    concordance(fx_bm_small, markers = "gyrA_S83L", exclude_markers = "gyrA_S83L"),
    "No markers remaining"
  )
})

test_that("concordance() prints a readable summary", {
  co <- concordance(fx_bm_small, truth = "R", N_boot = 10)
  msgs <- capture_messages(capture_output(print(co)))
  expect_true(any(grepl("Sensitivity", msgs)))
  expect_true(any(grepl("VME", msgs)))
})

# concordance_from_tables() --------------------------------------------------

obs_table <- function() {
  dplyr::tibble(
    id = c("a", "b", "c", "d", "e"),
    drug = AMR::as.ab("CIP"),
    mic = AMR::as.mic(c(4, 0.01, 8, 0.01, 0.5)),
    pheno_eucast = AMR::as.sir(c("R", "S", "R", "S", "S")),
    ecoff = AMR::as.sir(c("NWT", "WT", "NWT", "WT", "NWT"))
  )
}

amrrules_raw <- function() {
  data.frame(
    sample = c("a", "b", "c", "d"),
    organism = "s__Escherichia coli",
    drug = "Ciprofloxacin",
    `clinical category` = c("R", NA, NA, "R"),
    phenotype = c("nonwildtype", "wildtype", "wildtype", "nonwildtype"),
    check.names = FALSE
  )
}

test_that("concordance_from_tables() compares observed and predicted R", {
  pred <- suppressMessages(import_amrrules_predictions(amrrules_raw()))
  ct <- suppressWarnings(concordance_from_tables(obs_table(), pred))
  expect_named(ct, c(
    "obs_pred", "metrics", "drugs_R", "drugs_NWT",
    "plot_R", "plot_NWT", "plot_R_dist", "plot_NWT_dist"
  ))
  # sample e has no prediction, which counts as S
  expect_equal(ct$obs_pred$predR, c(1, 0, 0, 1, 0))
  expect_equal(ct$obs_pred$R, c(1, 0, 1, 0, 0))
  expect_identical(sum(ct$drugs_R$n), 5L)
  expect_identical(names(ct$plot_R), "CIP")
})

test_that("concordance_from_tables() compares observed and predicted NWT", {
  # regression test: predictions imported with import_amrrules_predictions()
  # are coded NWT/WT, which used to be ignored so no NWT results were produced
  pred <- suppressMessages(import_amrrules_predictions(amrrules_raw()))
  ct <- suppressWarnings(concordance_from_tables(obs_table(), pred))
  expect_equal(ct$obs_pred$predNWT, c(1, 0, 0, 1, 0))
  expect_equal(ct$obs_pred$NWT, c(1, 0, 1, 0, 1))
  expect_identical(sum(ct$drugs_NWT$n), 5L)
  expect_identical(names(ct$plot_NWT), "CIP")
  expect_setequal(unique(ct$metrics$outcome), c("R", "NWT"))

  # raw AMRrules coding (nonwildtype/wildtype) gives the same result
  raw <- amrrules_raw()
  names(raw)[1] <- "id"
  raw$drug <- AMR::as.ab(raw$drug)
  ct_raw <- suppressWarnings(concordance_from_tables(obs_table(), raw))
  expect_equal(ct_raw$obs_pred$predNWT, ct$obs_pred$predNWT)
})

test_that("concordance_from_tables() handles missing prediction columns", {
  pred <- suppressMessages(import_amrrules_predictions(amrrules_raw()))
  msgs <- capture_messages(
    ct <- concordance_from_tables(obs_table(), pred, pred_SIR = "nope", pred_ecoff = "nope")
  )
  expect_true(any(grepl("pred_SIR nope not found", msgs)))
  expect_identical(nrow(ct$metrics), 0L)
})

test_that("concordance_from_tables() requires shared id and drug columns", {
  pred <- suppressMessages(import_amrrules_predictions(amrrules_raw()))
  expect_error(
    concordance_from_tables(obs_table(), dplyr::rename(pred, sample = id)),
    "id must be present"
  )
  expect_error(
    concordance_from_tables(obs_table(), dplyr::rename(pred, ab = drug)),
    "drug must be present"
  )
})
