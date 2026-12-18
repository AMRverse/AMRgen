# Load Large Example Datasets

Some larger example datasets, used in the real-world example vignettes
on the [AMRgen website](https://amrgen.org/articles/), are not included
in the installed package to keep its size small. This function downloads
one of them from the AMRgen GitHub repository. An internet connection is
required.

## Usage

``` r
load_example_data(name = NULL)
```

## Arguments

- name:

  Name of the dataset to load, see *Details*. Leave empty to return the
  names of all available datasets.

## Value

A data frame. If `name` is empty, a character vector of available
dataset names. If the download fails, `NULL` with a warning.

## Details

Available datasets, each documented on its own help page:

- [MICROBIGGE_Ecoli_CHLR](https://amrgen.org/reference/MICROBIGGE_Ecoli_CHLR.md)

- [eurogasp_geno_raw](https://amrgen.org/reference/eurogasp_geno_raw.md)

- [ngono_cro_geno_raw](https://amrgen.org/reference/ngono_cro_geno_raw.md)

- [afp_CLI_public](https://amrgen.org/reference/afp_CLI_public.md)

- [ST_data_CLI](https://amrgen.org/reference/ST_data_CLI.md)

- [kp_mero_amrfp](https://amrgen.org/reference/kp_mero_amrfp.md)

- [DASSIM_geno](https://amrgen.org/reference/DASSIM_geno.md)

## Examples

``` r
load_example_data()
#> [1] "MICROBIGGE_Ecoli_CHLR" "eurogasp_geno_raw"     "ngono_cro_geno_raw"   
#> [4] "afp_CLI_public"        "ST_data_CLI"           "kp_mero_amrfp"        
#> [7] "DASSIM_geno"          

# \donttest{
eurogasp_geno_raw <- load_example_data("eurogasp_geno_raw")
# }
```
