# Load example RGI results file
rgi_raw <- read_tsv("data-raw/rgi_v606_test.tsv.gz")
# Keep all Perfect and Strict hits, and only the 10 Loose hits with the highest identity per genome and model type, to keep the package size small
rgi_raw <- rgi_raw %>%
  mutate(.row = row_number(), .sample = sub("_genomic\\.fna\\.txt:.*", "", ORF_ID)) %>%
  group_by(.sample, Model_type) %>%
  filter(Cut_Off != "Loose" | rank(-replace(Best_Identities, Cut_Off != "Loose", -Inf), ties.method = "first") <= 10) %>%
  ungroup() %>%
  arrange(.row) %>%
  select(-.row, -.sample)
usethis::use_data(rgi_raw, internal = FALSE, overwrite = TRUE)

# Load file mapping model ID column to CARD short names (https://card.mcmaster.ca/latest/data in aro_index.tsv)
rgi_short_name_table <- read_tsv("data-raw/rgi_modelid_shortname.tsv")
usethis::use_data(rgi_short_name_table, internal = FALSE, overwrite = TRUE)

# Load file mapping mapping CARD drug class / drug agents to standardised drug classes/names.
rgi_drugs_table <- read_tsv("data-raw/rgi_drug_classes_agents.tsv")
usethis::use_data(rgi_drugs_table, internal = FALSE, overwrite = TRUE)

# Load example RGI v6.0.6 results file using EuSCAPE (Klebsiella pneumoniae) data
rgi_EuSCAPE_raw <- read_tsv("data-raw/rgi_v606_EuSCAPE.tsv.gz")
usethis::use_data(rgi_EuSCAPE_raw, internal = FALSE, overwrite = TRUE)
