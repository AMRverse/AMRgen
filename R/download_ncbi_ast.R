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
#' Download NCBI antimicrobial susceptibility testing (AST) data
#'
#' This function downloads antimicrobial susceptibility phenotype data
#' from the NCBI Pathogen Detection database via the BioSample API. Data are
#' retrieved in batches, parsed from XML, and returned as a tidy tibble with
#' metadata including BioSample ID, Bioproject ID, and organism name.
#'
#' @param species Character. Organism name for the search query
#'   (e.g., `"Salmonella enterica"`). Required.
#' @param pheno_drug Character or vector. Optional drug name/s to filter
#'   the returned data. Strings will be processed using the \pkg{AMR} package
#'   to standardize names before matching, so e.g. `"amikacin"` or `"Amikacin"`
#'   or `"ami"` will be parsed to "amikacin" before matching. This can be turned
#'   off by setting `force_drug_name=TRUE`. Full list of allowed drug
#'   names in NCBI: <https://www.ncbi.nlm.nih.gov/biosample/docs/antibiogram/>.
#' @param max_records Integer. Maximum number of BioSample records to
#'   retrieve. Default is `15000`.
#' @param batch_size Integer. Number of records fetched per API request.
#'   Default is `200` which is recommended by NCBI.
#' @param sleep_time Numeric. Seconds to pause between batch requests to
#'   avoid overloading NCBI servers. Default is `0.34`.
#' @param force_drug_name Logical. If `TRUE`, turns off standardizing the
#'   drug name using the \pkg{AMR} package before filtering, so that
#'   matching is done exactly on the input string/s. Default is `FALSE`.
#' @param reformat Logical. If `TRUE`, reformats the output using
#'   [import_ncbi_biosample()] for compatibility with AMR analysis workflows.
#'   Default is `FALSE`. When set to `TRUE`, the data can also be interpreted
#'   against breakpoints/ECOFF by setting the `interpret_*=TRUE`.
#' @param interpret_eucast Logical. Passed to [import_ncbi_biosample()].
#'   If `TRUE`, interprets MIC values using EUCAST breakpoints. Default is
#'   `FALSE`. Only used if `reformat`=`TRUE`.
#' @param interpret_clsi Logical. Passed to [import_ncbi_biosample()].
#'   If `TRUE`, interprets MIC values using CLSI breakpoints. Default is
#'   `FALSE`. Only used if `reformat`=`TRUE`.
#' @param interpret_ecoff Logical. Passed to [import_ncbi_biosample()].
#'   If `TRUE`, interprets MIC values using ECOFF cutoffs. Default is `FALSE`.
#'   Only used if `reformat`=`TRUE`.
#'
#' @details
#' The function constructs an Entrez query of the form:
#' `"<organism> AND antibiogram[filter]"`. XML records are downloaded
#' in batches, parsed, and combined into a single table. The resulting tibble
#' contains phenotype test results and associated metadata including:
#'
#' - `id`: BioSample identifier
#' - `BioProject`: BioProject accession ID
#' - `organism`: Organism name
#' - `Antibiotic`, `Phenotype`, `Measurement`, `Units`, `Method`, `System`,
#'   `Manufacturer`, `Panel`, `Standard`: phenotype data columns
#'
#' The function can optionally filter by one or more drugs. It can
#' also optionally reformat data for compatibility with AMRgen functions via
#' [import_ncbi_biosample()], and interpret the raw data measures against breakpoints or
#' ECOFF. See [import_ncbi_biosample()] for details of output formats when these options
#' are used.
#'
#' @return
#' A tibble with one row per phenotype measure, with corresponding BioSample metadata.
#'
#' @section NCBI API usage:
#' Users are encouraged to set an NCBI API key via
#' `rentrez::set_entrez_key()` to increase request limits and
#' comply with NCBI usage policies.
#'
#' @examples
#' \dontrun{
#' # Download phenotype data for Klebsiella quasipneumoniae
#' pheno <- download_ncbi_pheno("Klebsiella quasipneumoniae")
#'
#' # Download Klebsiella quasipneumoniae data, filter to amikacin and ampicillin
#' pheno <- download_ncbi_pheno(
#'   "Klebsiella quasipneumoniae",
#'   pheno_drug = c("amikacin", "Amp")
#' )
#'
#' # Download and reformat for AMRgen workflow with EUCAST interpretation
#' pheno <- download_ncbi_pheno(
#'   "Klebsiella quasipneumoniae",
#'   reformat = TRUE,
#'   interpret_eucast = TRUE
#' )
#' }
#'
#' @importFrom rentrez entrez_search entrez_fetch
#' @importFrom tibble as_tibble tibble
#' @importFrom XML xmlToList
#' @importFrom AMR ab_name as.ab
#' @importFrom purrr modify_tree pluck
#' @importFrom dplyr bind_rows select filter mutate
#' @importFrom stringr str_trim
#' @export
download_ncbi_pheno <- function(species,
                                pheno_drug = NULL,
                                max_records = 15000,
                                batch_size = 200,
                                sleep_time = 0.34,
                                force_drug_name = FALSE,
                                reformat = FALSE,
                                interpret_eucast = FALSE,
                                interpret_clsi = FALSE,
                                interpret_ecoff = FALSE) {
  if (is.null(species)) {
    stop("`species` must be provided.")
  }

  # Build query term for entrez
  entrez_term <- paste0(str_trim(tolower(species)), "[orgn] AND antibiogram[filter]")

  # Search for phenotype entries by pathogen
  search <- entrez_search(
    db = "biosample",
    term = entrez_term,
    retmax = max_records
  )

  # list samples by internal id
  ids <- search$ids

  if (length(ids) == 0) {
    warning("No AST records found for: ", species)
    return(tibble())
  }

  message("Identified ", length(ids), "  ", tolower(species), " records from NCBI (https://www.ncbi.nlm.nih.gov/pathogens/ast/)")

  # create empty data structures to store records
  all_ast_data <- NULL

  # iterate though samples and pull records
  for (sample in seq(1, length(ids), by = batch_size)) {
    # account for remainder when batching
    if ((sample - 1 + batch_size > length(ids))) {
      data_xml <- entrez_fetch(
        db = "biosample",
        id = ids[sample:(length(ids))],
        rettype = "xml",
        parsed = TRUE
      )

      message("Downloading and processing records ", sample, " to ", length(ids), "...")
    } else {
      data_xml <- entrez_fetch(
        db = "biosample",
        id = ids[sample:(sample - 1 + batch_size)],
        rettype = "xml",
        parsed = TRUE
      )

      message("Downloading and processing records ", sample, " to ", (sample - 1 + batch_size), "...")
    }

    # Flatten XML
    data_list <- xmlToList(data_xml)

    # extract records
    for (record in 1:length(data_list)) {
      data_names <- as.character(unlist(
        data_list[record]$BioSample$Description$Comment$Table$Header
      ))

      data_entries <- data_list[record]$BioSample$Description$Comment$Table$Body

      # retrieve AST data and reformat
      for (entry in 1:length(data_entries)) {
        temp_entry <- data_list[record]$BioSample$Description$Comment$Table$Body[entry]

        # Preserve null data points by converting to NA (for headers)
        temp_entry <- temp_entry %>%
          modify_tree(
            leaf = \(x) if (is.null(x)) NA else x,
            post = unlist
          ) %>%
          t() %>%
          as.data.frame()

        # add col names here to prevent data mismatches when binding rows
        names(temp_entry) <- c(as.character(data_names))

        # Extract BioProject accession from the record's links
        bioproj <- get_bioproject_accession(data_list[[record]])

        # Extract organism name while accounting for two varied flattened
        # xml node structures
        organism_name <- pluck(data_list[record], "BioSample", "Description", "Organism", "OrganismName", .default = NA)

        if (is.na(organism_name)) {
          organism_name <- pluck(data_list[record], "BioSample", "Description", "Organism", "taxonomy_name", .default = NA)
        }

        # Add accessions and organism cols to AST data
        temp_entry <- temp_entry %>%
          mutate(id = data_list[record]$BioSample$Ids$Id$text) %>%
          mutate(BioProject = bioproj) %>%
          mutate(organism = organism_name)

        # combine records
        all_ast_data <- bind_rows(all_ast_data, temp_entry)
      }
    }

    # pause between record pulls
    Sys.sleep(sleep_time)
    message("Pausing download for ", sleep_time, " seconds to avoid overburdening the NCBI server...")
  }

  # name and rearrange cols
  message("Ordering data...")

  all_ast_data <- all_ast_data %>%
    select(id, BioProject, organism, everything()) %>%
    as_tibble()

  # filter data by drug where specified by user
  if (!is.null(pheno_drug)) {
    if (!force_drug_name) {
      pheno_drug <- na.omit(ab_name(as.ab(pheno_drug), tolower = TRUE))
    }

    message("...Filtering by drug: ", toString(pheno_drug))

    all_ast_data <- all_ast_data %>%
      filter(Antibiotic %in% pheno_drug)
  }

  # reformat as per AMRgen import functions
  if (reformat) {
    message("Reformatting phenotype data for easy use with AMRgen functions")

    all_ast_data <- import_ncbi_biosample(all_ast_data,
      interpret_eucast = interpret_eucast,
      interpret_clsi = interpret_clsi,
      interpret_ecoff = interpret_ecoff
    )
  }

  # return data
  return(all_ast_data)
}

# Get the BioProject accession from a BioSample record flattened with XML::xmlToList().
# A record can hold several <Link> elements (e.g. to a URL or another database), so
# the link targeting "bioproject" is selected explicitly. Returns NA if there is none.
get_bioproject_accession <- function(biosample_record) {
  links <- biosample_record$Links
  if (is.null(links)) {
    return(NA_character_)
  }
  for (link in links) {
    attrs <- if (is.list(link)) link$.attrs else NULL
    if (!is.null(attrs) && identical(unname(attrs["target"]), "bioproject")) {
      label <- unname(attrs["label"])
      if (!is.na(label) && nzchar(label)) {
        return(label)
      }
    }
  }
  NA_character_
}
