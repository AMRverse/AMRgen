#' Load Large Example Datasets
#'
#' Some larger example datasets, used in the real-world example vignettes on the [AMRgen website](https://amrgen.org/articles/), are not included in the installed package to keep its size small. This function downloads one of them from the AMRgen GitHub repository. An internet connection is required.
#' @param name Name of the dataset to load, see *Details*. Leave empty to return the names of all available datasets.
#' @details
#' Available datasets, each documented on its own help page:
#' - [MICROBIGGE_Ecoli_CHLR]
#' - [eurogasp_geno_raw]
#' - [ngono_cro_geno_raw]
#' - [afp_CLI_public]
#' - [ST_data_CLI]
#' - [kp_mero_amrfp]
#' - [DASSIM_geno]
#' @return A data frame. If `name` is empty, a character vector of available dataset names. If the download fails, `NULL` with a warning.
#' @export
#' @examples
#' load_example_data()
#'
#' \donttest{
#' eurogasp_geno_raw <- load_example_data("eurogasp_geno_raw")
#' }
load_example_data <- function(name = NULL) {
  available <- c(
    "MICROBIGGE_Ecoli_CHLR", "eurogasp_geno_raw", "ngono_cro_geno_raw",
    "afp_CLI_public", "ST_data_CLI", "kp_mero_amrfp", "DASSIM_geno"
  )
  if (is.null(name)) {
    return(available)
  }
  name <- match.arg(name, available)
  url <- paste0("https://raw.githubusercontent.com/AMRverse/AMRgen/main/data-raw/", name, ".rds")
  tryCatch(readr::read_rds(url),
    error = function(e) {
      cli::cli_warn(c("Could not download {.val {name}} from {.url {url}}.", "i" = "Check your internet connection.", "x" = conditionMessage(e)))
      NULL
    }
  )
}
