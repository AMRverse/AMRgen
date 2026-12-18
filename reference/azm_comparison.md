# N. gonorrhoeae Euro-GASP azithromycin data vs EUCAST reference distribution

Minimum inhibitory concentration (MIC) distributions for azithromycin in
*Neisseria gonorrhoeae* isolates. EUCAST reference distribution
(retrieved March 2026 using
[`compare_mic_with_eucast()`](https://amrgen.org/reference/get_eucast_amr_distribution.md))
compared with data from three European Gonococcal Antimicrobial
Surveillance Programme (Euro-GASP) genomic surveys (2013, 2018, 2020),
see Harris *et al.* (2018)
[doi:10.1016/S1473-3099(18)30225-1](https://doi.org/10.1016/S1473-3099%2818%2930225-1)
, Sánchez-Busó *et al.* (2022)
[doi:10.1016/S2666-5247(22)00044-1](https://doi.org/10.1016/S2666-5247%2822%2900044-1)
, and Golparian *et al.* (2024)
[doi:10.1016/S2666-5247(23)00370-1](https://doi.org/10.1016/S2666-5247%2823%2900370-1)
.

## Usage

``` r
azm_comparison
```

## Format

`azm_comparison` A data frame with 20 rows and 3 columns:

- `value`: MIC value

- `user`: Number of samples with each MIC value, from Euro-GASP data
  (total n=5,055 isolates)

- `eucast`: Number of samples with each MIC value, from EUCAST reference
  data (total n=59,442 isolates)

## Source

https://mic.eucast.org/
