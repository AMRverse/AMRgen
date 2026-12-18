# Example Resistance Gene Identifier (RGI) v6.0.6 Genotype Data

Subset of a raw RGI v6.0.6 results file (run with `--include_loose`) for
5 genomes, one AMR determinant per row. All Perfect and Strict hits are
included; of the Loose hits, only the 10 with the highest identity per
genome and model type are included, to keep the package size small. The
full results file is available in the `data-raw` folder of the AMRgen
GitHub repository. Includes multiple species to cover all four model
types currently detected by RGI (protein homolog model, protein variant
model, protein overexpression model, and rRNA gene variant model)
Includes Perfect, Strict, and Loose hits to test `exclude_loose`
parameter

## Usage

``` r
rgi_raw
```

## Format

`rgi_raw` A data frame with 410 rows and 29 columns:

- `ORF_ID`: Sample identifier

- ...: RGI results columns

## Source

Four colistin-resistant isolates from Bioproject PRJNA966919
<https://www.ncbi.nlm.nih.gov/datasets/genome/?bioproject=PRJNA966919>.

One genome with rRNA gene variant models detected (GCF_000249055.1).
