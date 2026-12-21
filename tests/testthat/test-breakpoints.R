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


# getBreakpoints() -----------------------------------------------------------

test_that("getBreakpoints() returns breakpoints from the AMR package", {
  bp <- getBreakpoints("Escherichia coli", "EUCAST 2024", "Ciprofloxacin")
  expect_s3_class(bp, "data.frame")
  expect_gt(nrow(bp), 0)
  expect_true(all(c("guideline", "method", "site", "mo", "ab", "breakpoint_S", "breakpoint_R") %in% colnames(bp)))
  expect_true(all(bp$guideline == "EUCAST 2024"))
  expect_true(all(as.character(bp$ab) == "CIP"))
  expect_true(all(c("MIC", "DISK") %in% bp$method))
})

test_that("getBreakpoints() falls back to higher taxonomic levels", {
  # no species-specific ciprofloxacin breakpoints exist for E. coli, so the
  # Enterobacterales order level is used
  bp <- getBreakpoints("Escherichia coli", "EUCAST 2024", "Ciprofloxacin")
  expect_true(all(as.character(bp$mo) == "B_[ORD]_ENTRBCTR"))

  bp_unknown <- getBreakpoints("Escherichia unknownus", "EUCAST 2024", "Ciprofloxacin")
  expect_identical(bp_unknown$breakpoint_S, bp$breakpoint_S)
})

test_that("getBreakpoints() returns an empty table when none exist", {
  bp <- getBreakpoints("Escherichia coli", "EUCAST 2024", "Vancomycin")
  expect_s3_class(bp, "data.frame")
  expect_identical(nrow(bp), 0L)
})

test_that("getBreakpoints() respects the guideline", {
  bp <- getBreakpoints("Escherichia coli", "CLSI 2024", "Ciprofloxacin")
  expect_gt(nrow(bp), 0)
  expect_true(all(bp$guideline == "CLSI 2024"))
})

# checkBreakpoints() ---------------------------------------------------------

test_that("checkBreakpoints() selects a single MIC breakpoint pair", {
  bp <- suppressMessages(checkBreakpoints(
    "Escherichia coli", "EUCAST 2024", "Ciprofloxacin", "MIC"
  ))
  expect_named(bp, c("breakpoint_S", "breakpoint_R", "bp_standard"))
  expect_identical(bp$breakpoint_S, 0.25)
  expect_identical(bp$breakpoint_R, 0.5)
  expect_identical(bp$bp_standard, "Non-meningitis")
})

test_that("checkBreakpoints() honours a requested site", {
  bp <- suppressMessages(checkBreakpoints(
    "Escherichia coli", "EUCAST 2024", "Ciprofloxacin", "MIC",
    bp_site = "Meningitis"
  ))
  expect_identical(bp$bp_standard, "Meningitis")
  expect_identical(bp$breakpoint_S, 0.125)
})

test_that("checkBreakpoints() returns disk breakpoints", {
  bp <- suppressMessages(checkBreakpoints(
    "Escherichia coli", "EUCAST 2024", "Ciprofloxacin", "DISK"
  ))
  expect_identical(bp$breakpoint_S, 25)
  expect_identical(bp$breakpoint_R, 22)
})

test_that("checkBreakpoints() reports a clear error without breakpoints", {
  expect_error(
    suppressMessages(checkBreakpoints("Escherichia coli", "EUCAST 2024", "Vancomycin", "MIC")),
    "Could not determine MIC breakpoints"
  )
})
