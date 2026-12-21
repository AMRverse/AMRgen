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


# summarise_geno() -----------------------------------------------------------

test_that("summarise_geno() summarises markers and drugs", {
  s <- summarise_geno(staph_geno_ebi)
  expect_type(s, "list")
  expect_true(all(c("uniques", "drugs", "markers") %in% names(s)))

  ids <- s$uniques$n_unique[s$uniques$column == "id"]
  expect_identical(ids, length(unique(staph_geno_ebi$id)))

  expect_true(all(c("drug", "drug_name", "drug_class", "markers", "samples", "hits") %in% colnames(s$drugs)))
  expect_true(all(s$drugs$samples <= s$drugs$hits))
  expect_true(all(s$drugs$samples <= ids))

  amk <- staph_geno_ebi[!is.na(staph_geno_ebi$drug) & staph_geno_ebi$drug == "AMK", ]
  expect_identical(s$drugs$samples[s$drugs$drug %in% "AMK"], length(unique(amk$id)))
  expect_identical(s$drugs$hits[s$drugs$drug %in% "AMK"], nrow(amk))
})

test_that("summarise_geno() works on imported AMRFinderPlus data", {
  s <- summarise_geno(fx_geno)
  expect_identical(
    s$uniques$n_unique[s$uniques$column == "id"],
    length(unique(fx_geno$id))
  )
  expect_identical(
    s$uniques$n_unique[s$uniques$column == "marker"],
    length(unique(fx_geno$marker))
  )
})

# summarise_pheno() ----------------------------------------------------------

test_that("summarise_pheno() counts assays and phenotypes per drug", {
  s <- summarise_pheno(staph_pheno_ebi, pheno_cols = "pheno_provided")
  expect_type(s, "list")
  expect_true(all(c("uniques", "drugs", "details", "pheno_counts_list") %in% names(s)))
  expect_identical(nrow(s$drugs), 2L)

  counts <- s$pheno_counts_list$pheno_provided
  for (d in c("AMK", "DOX")) {
    sub <- staph_pheno_ebi[staph_pheno_ebi$drug == d, ]
    expect_identical(
      sum(unlist(counts[counts$drug == d, c("S", "I", "R")]), na.rm = TRUE),
      sum(!is.na(sub$pheno_provided)),
      info = d
    )
    expect_identical(
      counts$R[counts$drug == d],
      sum(sub$pheno_provided == "R", na.rm = TRUE),
      info = d
    )
  }
})

test_that("summarise_pheno() detects phenotype columns when none are given", {
  msgs <- capture_messages(s <- summarise_pheno(staph_pheno_ebi))
  expect_true(any(grepl("pheno_cols", msgs)))
  expect_true(all(c("pheno_provided", "ecoff") %in% names(s$pheno_counts_list)))
})

# summarise_geno_pheno() -----------------------------------------------------

test_that("summarise_geno_pheno() reports overlap of geno and pheno data", {
  s <- summarise_geno_pheno(staph_geno_ebi, staph_pheno_ebi, pheno_cols = "pheno_provided")
  expect_type(s, "list")
  expect_true(all(c("overlapping_samples", "drugs_with_pheno", "geno_hits", "geno_markers", "pheno_counts_list") %in% names(s)))
  expect_identical(
    s$overlapping_samples,
    length(intersect(staph_geno_ebi$id, staph_pheno_ebi$id))
  )
  expect_setequal(as.character(s$drugs_with_pheno$drug), c("AMK", "DOX"))
})

test_that("summarise_geno_pheno() requires a drug column in the phenotype table", {
  expect_error(
    summarise_geno_pheno(staph_geno_ebi, dplyr::select(staph_pheno_ebi, -drug),
      pheno_cols = "pheno_provided"
    ),
    "Column drug not found"
  )
})

# compare_geno_pheno_id() ----------------------------------------------------

test_that("compare_geno_pheno_id() partitions identifiers correctly", {
  r <- compare_geno_pheno_id(fx_geno, ecoli_pheno,
    geno_sample_col = "id", pheno_sample_col = "id"
  )
  expect_named(r, c("pheno_unique", "geno_unique", "overlap_ids", "geno_matched", "pheno_matched"))

  g <- unique(fx_geno$id)
  p <- unique(ecoli_pheno$id)
  expect_setequal(r$overlap_ids, intersect(g, p))
  expect_setequal(r$geno_unique, setdiff(g, p))
  expect_setequal(r$pheno_unique, setdiff(p, g))
  expect_length(intersect(r$geno_unique, r$pheno_unique), 0)

  expect_true(all(r$geno_matched$id %in% r$overlap_ids))
  expect_true(all(r$pheno_matched$id %in% r$overlap_ids))
  expect_identical(nrow(r$geno_matched), sum(fx_geno$id %in% r$overlap_ids))
})

test_that("compare_geno_pheno_id() handles custom identifier columns", {
  geno <- dplyr::tibble(sample = c("a", "b", "c"), marker = "x")
  pheno <- dplyr::tibble(isolate = c("b", "c", "d"), drug = "CIP")
  r <- compare_geno_pheno_id(geno, pheno,
    geno_sample_col = "sample", pheno_sample_col = "isolate"
  )
  expect_setequal(r$overlap_ids, c("b", "c"))
  expect_identical(r$geno_unique, "a")
  expect_identical(r$pheno_unique, "d")

  r2 <- compare_geno_pheno_id(geno, pheno,
    geno_sample_col = "sample", pheno_sample_col = "isolate",
    rename_id_cols = TRUE
  )
  expect_true("id" %in% colnames(r2$geno_matched))
  expect_true("id" %in% colnames(r2$pheno_matched))
})

test_that("compare_geno_pheno_id() handles tables without overlap", {
  geno <- dplyr::tibble(id = c("a", "b"), marker = "x")
  pheno <- dplyr::tibble(id = c("c", "d"), drug = "CIP")
  r <- compare_geno_pheno_id(geno, pheno, "id", "id")
  expect_length(r$overlap_ids, 0)
  expect_identical(nrow(r$geno_matched), 0L)
  expect_identical(nrow(r$pheno_matched), 0L)
})
