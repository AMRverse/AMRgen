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


# Expected standard columns of AMRgen genotype tables
geno_std_cols <- c("id", "marker", "drug", "drug_class", "variation type", "marker.label")

write_abricate_file <- function(db = "resfinder") {
  path <- tempfile(fileext = ".tsv")
  lines <- c(
    paste("#FILE", "SEQUENCE", "START", "END", "STRAND", "GENE", "COVERAGE",
      "COVERAGE_MAP", "GAPS", "%COVERAGE", "%IDENTITY", "DATABASE",
      "ACCESSION", "PRODUCT", "RESISTANCE",
      sep = "\t"
    ),
    paste("sample1.fasta", "contig1", "100", "960", "+", "blaTEM-1B", "1-861/861",
      "===============", "0/0", "100.00", "100.00", db, "AY458016",
      "blaTEM-1B", "Ampicillin;Piperacillin",
      sep = "\t"
    ),
    paste("sample2.fasta", "contig7", "500", "1157", "-", "qnrS1", "1-657/657",
      "===============", "0/0", "100.00", "100.00", db, "AB187515",
      "qnrS1", "Ciprofloxacin",
      sep = "\t"
    )
  )
  writeLines(lines, path)
  path
}

# import_amrfp() -------------------------------------------------------------

test_that("import_amrfp() returns the standard genotype table", {
  expect_s3_class(fx_geno, "data.frame")
  expect_true(all(geno_std_cols %in% colnames(fx_geno)))
  expect_identical(colnames(fx_geno)[1], "id")
  expect_s3_class(fx_geno$drug, "ab")
  expect_type(fx_geno$drug_class, "character")
  expect_false(anyNA(fx_geno$drug_class))
})

test_that("import_amrfp() retains every sample of the input", {
  expect_setequal(unique(fx_geno$id), unique(ecoli_geno_raw$Name))
  # Subclasses with several drugs are expanded, so rows may only increase
  expect_gte(nrow(fx_geno), nrow(ecoli_geno_raw))
})

test_that("import_amrfp() parses point mutations into gene and mutation", {
  gyra <- fx_geno[fx_geno$marker == "gyrA_S83L", ]
  expect_gt(nrow(gyra), 0)
  expect_true(all(gyra$gene == "gyrA"))
  expect_true(all(gyra$mutation == "Ser83Leu"))
  expect_true(all(gyra$drug_class == "Quinolones"))

  genes <- fx_geno[fx_geno$`variation type` == "Gene presence detected", ]
  expect_true(all(is.na(genes$mutation)))
})

test_that("import_amrfp() classifies variation types", {
  expect_true(all(fx_geno$`variation type` %in% c(
    "Gene presence detected", "Inactivating mutation detected",
    "Nucleotide variant detected", "Promoter variant detected",
    "Protein variant detected"
  )))
})

test_that("import_amrfp() works on a small subset and with renamed id column", {
  raw <- utils::head(ecoli_geno_raw, 20)
  geno <- suppressMessages(import_amrfp(raw, "Name"))
  expect_setequal(unique(geno$id), unique(raw$Name))

  raw2 <- dplyr::rename(raw, sample = Name)
  geno2 <- suppressMessages(import_amrfp(raw2, "sample"))
  expect_identical(geno2$id, geno$id)
  expect_identical(geno2$marker, geno$marker)
})

test_that("import_amrfp() reads from file as well as from a data frame", {
  raw <- utils::head(ecoli_geno_raw, 20)
  path <- tempfile(fileext = ".tsv")
  on.exit(unlink(path))
  readr::write_tsv(raw, path)
  from_file <- suppressMessages(import_amrfp(path, "Name"))
  from_df <- suppressMessages(import_amrfp(raw, "Name"))
  expect_identical(from_file$id, from_df$id)
  expect_identical(from_file$marker, from_df$marker)
  expect_identical(as.character(from_file$drug), as.character(from_df$drug))
})

test_that("import_amrfp() rejects input without a gene symbol column", {
  raw <- dplyr::select(utils::head(ecoli_geno_raw, 5), -`Gene symbol`)
  expect_error(suppressMessages(import_amrfp(raw, "Name")), "Element symbol")
})

# import_kleborate() ---------------------------------------------------------

test_that("import_kleborate() returns the standard genotype table", {
  k <- suppressMessages(import_kleborate(utils::head(kleborate_raw, 10)))
  expect_s3_class(k, "data.frame")
  expect_true(all(c("id", "marker", "gene", "mutation", "drug_class", "variation type") %in% colnames(k)))
  expect_true(all(k$id %in% utils::head(kleborate_raw, 10)$strain))
  expect_false(anyNA(k$marker))
  expect_true(all(k$`variation type` %in% c(
    "Gene presence detected", "Inactivating mutation detected",
    "Protein variant detected", "Nucleotide variant detected",
    "Promoter variant detected"
  )))
})

test_that("import_kleborate() handles pre-HGVS output (v3.1.3)", {
  k <- suppressMessages(import_kleborate(utils::head(kleborate_raw_v313, 10), hgvs = FALSE))
  expect_s3_class(k, "data.frame")
  expect_gt(nrow(k), 0)
  expect_true(all(k$id %in% utils::head(kleborate_raw_v313, 10)$strain))
})

# import_rgi() ---------------------------------------------------------------

test_that("import_rgi() returns the standard genotype table", {
  r <- suppressMessages(import_rgi(utils::head(rgi_EuSCAPE_raw, 200)))
  expect_s3_class(r, "data.frame")
  expect_true(all(geno_std_cols %in% colnames(r)))
  expect_false(anyNA(r$id))
  # sample identifiers must have the separator and ORF suffix removed
  expect_false(any(grepl(".fasta.txt:", r$id, fixed = TRUE)))
})

test_that("import_rgi() excludes Loose hits by default", {
  strict <- suppressMessages(import_rgi(rgi_raw, sample_id_sep = "_genomic.fna.txt:"))
  all_hits <- suppressMessages(import_rgi(rgi_raw,
    sample_id_sep = "_genomic.fna.txt:",
    exclude_loose = FALSE
  ))
  expect_lt(nrow(strict), nrow(all_hits))
  expect_false("Loose" %in% strict$Cut_Off)
  expect_true("Loose" %in% all_hits$Cut_Off)
})

# import_abricate() ----------------------------------------------------------

test_that("import_abricate() parses resfinder output", {
  path <- write_abricate_file()
  on.exit(unlink(path))
  a <- suppressMessages(import_abricate(path))

  expect_true(all(c("id", "marker", "gene", "drug", "drug_class", "variation type") %in% colnames(a)))
  expect_s3_class(a$drug, "ab")
  # one row per drug: 'Ampicillin;Piperacillin' is split into two rows
  expect_identical(nrow(a), 3L)
  expect_setequal(as.character(a$drug), c("AMP", "PIP", "CIP"))
  expect_true(all(a$`variation type` == "Gene presence detected"))
  expect_identical(unique(a$drug_class[a$marker == "qnrS1"]), "Quinolones")
  expect_identical(unique(a$drug_class[a$marker == "blaTEM-1B"]), "Beta-lactams")
})

test_that("import_abricate() warns when db does not match DATABASE", {
  path <- write_abricate_file(db = "resfinder")
  on.exit(unlink(path))
  expect_warning(suppressMessages(import_abricate(path, db = "card")), "does not match")
})

# import_geno() --------------------------------------------------------------

test_that("import_geno() dispatches to the format-specific importer", {
  raw <- utils::head(ecoli_geno_raw, 10)
  expect_identical(
    suppressMessages(import_geno(raw, format = "amrfp", sample_col = "Name")),
    suppressMessages(import_amrfp(raw, sample_col = "Name"))
  )
  kraw <- utils::head(kleborate_raw, 5)
  expect_identical(
    suppressMessages(import_geno(kraw, format = "kleborate")),
    suppressMessages(import_kleborate(kraw))
  )
})

test_that("import_geno() rejects unknown formats", {
  expect_error(import_geno(ecoli_geno_raw, format = "foo"), "Unknown format")
})

# convert_aa_code() ----------------------------------------------------------

test_that("convert_aa_code() converts single-letter amino acid codes", {
  expect_identical(convert_aa_code("A"), "Ala")
  expect_identical(convert_aa_code(c("M", "A", "G")), c("Met", "Ala", "Gly"))
  expect_identical(convert_aa_code("MAG"), "MetAlaGly")
  expect_true(is.na(convert_aa_code("Z")))
  expect_identical(convert_aa_code(c("M", "Z")), c("Met", NA))
})

# convert_mutation() ---------------------------------------------------------

test_that("convert_mutation() formats protein and nucleotide mutations", {
  expect_identical(
    convert_mutation(
      c("gyrA_S83L", "23S_C2611T", "ampC_C-42T"),
      c("POINTX", "POINTN", "POINTN")
    ),
    c("Ser83Leu", "2611C>T", "-42C>T")
  )
  # without a method, a leading minus indicates a nucleotide change
  expect_identical(
    convert_mutation(c("gyrA_S83L", "ampC_C-42T"), NULL),
    c("Ser83Leu", "-42C>T")
  )
})

# import_amrfp_ebi(), import_amrfp_ebi_ftp(), import_amrfp_ebi_web() ---------

ebi_geno_ftp <- function(n = 300, with_id = TRUE) {
  raw <- utils::head(ecoli_geno_raw, n)
  out <- dplyr::tibble(
    BioSample_ID = raw$Name,
    amr_element_symbol = raw$`Gene symbol`,
    element_type = raw$`Element type`,
    element_subtype = raw$`Element subtype`,
    subclass = raw$Subclass,
    class = raw$Class
  )
  if (with_id) out <- dplyr::bind_cols(id = seq_len(nrow(out)), out)
  out
}

test_that("import_amrfp_ebi_ftp() matches import_amrfp() on the same calls", {
  ebi <- suppressMessages(import_amrfp_ebi_ftp(ebi_geno_ftp()))
  ref <- suppressMessages(import_amrfp(utils::head(ecoli_geno_raw, 300), "Name"))
  expect_identical(ebi$id, ref$id)
  expect_identical(ebi$marker, ref$marker)
  expect_identical(as.character(ebi$drug), as.character(ref$drug))
  expect_identical(ebi$drug_class, ref$drug_class)
  # protein point mutations are parsed identically
  pointx <- which(ref$Method == "POINTX")
  expect_gt(length(pointx), 0)
  expect_identical(ebi$mutation[pointx], ref$mutation[pointx])
  # without a method column, other markers are given mutation "-"
  genes <- which(ref$`variation type` == "Gene presence detected")
  expect_true(all(ebi$mutation[genes] == "-"))
  # the original EBI row identifier is kept, without clashing with 'id'
  expect_true("id2" %in% colnames(ebi))
})

test_that("import_amrfp_ebi_ftp() works without an 'id' column", {
  # regression test: renaming the absent 'id' column used to fail
  with_id <- suppressMessages(import_amrfp_ebi_ftp(ebi_geno_ftp()))
  without_id <- suppressMessages(import_amrfp_ebi_ftp(ebi_geno_ftp(with_id = FALSE)))
  expect_identical(without_id$marker, with_id$marker)
  expect_false("id2" %in% colnames(without_id))
})

test_that("import_amrfp_ebi_web() handles 'genotype-' prefixed columns", {
  web <- ebi_geno_ftp()
  colnames(web) <- paste0("genotype-", colnames(web))
  x <- suppressMessages(import_amrfp_ebi_web(web))
  ftp <- suppressMessages(import_amrfp_ebi_ftp(ebi_geno_ftp()))
  expect_identical(x$id, ftp$id)
  expect_identical(x$marker, ftp$marker)
  expect_identical(x$drug_class, ftp$drug_class)
})

test_that("import_amrfp_ebi() and import_geno() dispatch to the EBI importers", {
  ftp <- ebi_geno_ftp()
  web <- ftp
  colnames(web) <- paste0("genotype-", colnames(web))
  expect_identical(
    suppressMessages(import_amrfp_ebi(ftp)),
    suppressMessages(import_amrfp_ebi_ftp(ftp))
  )
  expect_identical(
    suppressMessages(import_amrfp_ebi(web, web = TRUE)),
    suppressMessages(import_amrfp_ebi_web(web))
  )
  expect_identical(
    suppressMessages(import_geno(ftp, format = "ebi_ftp")),
    suppressMessages(import_amrfp_ebi_ftp(ftp))
  )
  expect_identical(
    suppressMessages(import_geno(web, format = "ebi_web")),
    suppressMessages(import_amrfp_ebi_web(web))
  )
})

test_that("every import_geno() format maps to the matching importer", {
  # regression test: 'ebi_ftp' and 'ebi_web' used to point to each other's importer
  registry <- AMRgen:::.geno_importers
  for (fmt in names(registry)) {
    fun <- registry[[fmt]]
    expect_true(is.function(get0(fun, envir = asNamespace("AMRgen"))), info = fmt)
    if (grepl("_(ftp|web)$", fmt)) {
      expect_true(endsWith(fun, sub("^.*_", "_", fmt)), info = fmt)
    }
  }
})
