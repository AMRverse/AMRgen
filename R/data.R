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

#' E. coli NCBI AST Example Data
#'
#' A subset of E. coli phenotype data from the NCBI AST browser.
#' @format A data frame with 10 rows and 21 columns representing unprocessed data from the NCBI AST browser.
#'
#' Columns include:
#' - `#BioSample`: Sample identifier.
#' - `Scientific name`: Species identifier.
#' - `Antibiotic`: Antibiotic name.
#' - `Testing standard`: Interpretation standard (EUCAST or CLSI).
#' - `Measurement sign`: Measurement sign (>, <, =, etc.) relating to MIC measurement.
#' - `MIC (mg/L)`: Minimum inhibitory concentration.
#' - `Disk diffusion (mm)`: Disk diffusion zone.
#' - `Resistance phenotype`: Resistance call (SIR) as submitted.
#' - ...: Additional metadata columns from the NCBI AST export.
#' @source <https://www.ncbi.nlm.nih.gov/pathogens/ast>
"ecoli_pheno_raw"


#' E. coli NCBI AST Example Data, Re-interpreted with AMR Package
#'
#' A subset of E. coli phenotype data from the NCBI AST browser.
#' @format A data frame with 4168 rows and 11 columns representing data from the NCBI AST browser, formatted and re-interpreted using [import_pheno].
#'
#' Columns include:
#' - `id`: Sample identifier, imported from the `#BioSample` column in the raw input.
#' - `drug`: Antibiotic code, interpreted from `Antibiotic` using `as.ab`, used to interpret `ecoff` and `pheno` columns.
#' - `mic`: Minimum inhibitory concentration, formatted using `as.mic`, used to interpret `ecoff` and `pheno` columns.
#' - `disk`: Disk diffusion zone, formatted using `as.disk`, used to interpret `ecoff` and `pheno` columns.
#' - `pheno_clsi`: S/I/R classification according to CLSI, interpreted using `as.sir`.
#' - `ecoff`: WT/NWT classification, interpreted using `as.sir`.
#' - `guideline`: Interpretation guidelines used to interpret `ecoff` and `pheno` columns.
#' - `method`: Test method, one of: `r toString(paste0('"', stats::na.omit(sort(unique(ecoli_pheno$method))), "'"))`.
#' - `pheno_provided`: ??
#' - `spp_pheno`: Species identifier, interpreted from `Scientific name` using `as.mo`, used to interpret `ecoff` and `pheno` columns.
#' @source <https://www.ncbi.nlm.nih.gov/pathogens/ast>
"ecoli_pheno"


#' E. coli Genotype Example Data
#'
#' Genotypes called using AMRFinderPlus (v3.12.8, DB 2024-01-31.1), sourced from the AllTheBacteria project.
#' @format A data frame with 45228 rows and
#' 28 columns representing genotyping results
#' from AMRFinderPlus.
#'
#' Columns include:
#' - `Name`: Sample identifier.
#' - `Gene symbol`: Gene symbol in NCBI RefGene.
#' - `Hierarchy node`: Node in NCBI hierarchy.
#' - `Class`, `Subclass`: Drug class(es) associated with the marker (from NCBI RefGene).
#' - `% Coverage of reference sequence`, `% Identity to reference sequence`, `Accession of closest sequence`: Sequence match information.
#' - ...: Additional metadata columns from the AMRFinderPlus output.
#' @source <https://github.com/ncbi/amr/wiki/Interpreting-results>
"ecoli_geno_raw"


#' E. coli Ciprofloxacin MIC Distribution Example Data
#'
#' Ciprofloxacin MIC distributions for E. coli, calculated from public data
#' and compared with the EUCAST reference distribution.
#'
#' @format An object of class `compare_eucast` with 32 rows and
#' 3 columns. It provides MIC distributions
#' from EUCAST and public AST data extracted from [ecoli_pheno]
#' in the form of counts per value.
#'
#' Columns include:
#' - `value`: MIC value.
#' - `user`: Count of samples with this MIC value, from the example data [ecoli_pheno].
#' - `eucast`: Count of samples with this MIC value, downloaded from EUCAST (Feb 2026).
#' @source <https://mic.eucast.org/>
"ecoli_cip_vs_ref"


#' EUCAST Reference distribution for Ciprofloxacin in E. coli
#'
#' Data frame containing EUCAST reference distribution for ciprofloxacin in E. coli, downloaded using [get_eucast_mic_distribution].
#'
#' @format A data frame with 19 rows and 2 columns. It provides MIC distributions
#' from EUCAST in the form of counts per value.
#'
#' Columns include:
#' - `mic`: MIC value.
#' - `count`: Count of samples with this MIC value, downloaded from EUCAST (Feb 2026).
#' @source <https://mic.eucast.org/>
"ecoli_cip_mic_data"


#' S. aureus Example of Imported NCBI Phenotype Data
#'
#' Phenotypes sourced from NCBI Biosamples using the [download_ncbi_pheno] function and imported to AMRgen phenotype table format.
#' @format `staph_pheno_ncbi` A data frame with 143 rows and 19 columns representing all Staphylococcus aureus phenotyping results for amikacin and doxycycline downloaded from NCBI using [download_ncbi_pheno], imported into AMRgen format using [import_pheno].
#'
#' Columns include:
#' - `id`: Sample identifier.
#' - `drug`: Antibiotic identifier, as class 'ab'.
#' - `mic`: MIC data, as class 'mic'.
#' - `disk`: Disk diffusion zone diameter data, as class 'disk'.
#' - `pheno_provided`, `pheno_eucast`: S/I/R phenotypes as downloaded from NCBI, and as re-interpreted from mic/disk measures against EUCAST 2024 breakpoints.
#' - ...: Additional data columns from NCBI.
#' @source <https://www.ncbi.nlm.nih.gov/pathogens/ast>
"staph_pheno_ncbi"


#' S. aureus Example of Raw Phenotype Data Downloaded from NCBI BioSamples via Entrez API
#'
#' Phenotypes sourced from NCBI Biosamples using the [download_ncbi_pheno] function without reformatting.
#' @format `staph_pheno_ncbi_raw` A data frame with 143 rows and 13 columns representing all Staphylococcus aureus phenotyping results for amikacin and doxycycline.
#'
#' Columns include:
#' - `id`: Sample identifier.
#' - `Antibiotic`: Antibiotic name.
#' - `Resistance phenotype`: S/I/R phenotypes as downloaded from NCBI.
#' - ...: Additional data columns from NCBI.
#' @source <https://www.ncbi.nlm.nih.gov/pathogens/ast>
"staph_pheno_ncbi_raw"


#' S. aureus Example of Raw Phenotype Data Downloaded from NCBI via Google Cloud BigQuery
#'
#' Phenotypes sourced from NCBI via [query_ncbi_bq_pheno] function, without reformatting.
#' @format `staph_pheno_ncbi_cloud_raw` A data frame with 142 rows and 11 columns representing all Staphylococcus aureus phenotyping results for amikacin and doxycycline.
#'
#' Columns include:
#' - `BioSample`: Sample identifier.
#' - `Antibiotic`: Antibiotic name.
#' - `Resistance phenotype`: S/I/R phenotypes as downloaded from NCBI.
#' - ...: Additional data columns from NCBI.
#' @source <https://www.ncbi.nlm.nih.gov/pathogens/ast>
"staph_pheno_ncbi_cloud_raw"


#' S. aureus Example of Raw Genotype Data Downloaded from NCBI via Google Cloud BigQuery
#'
#' AMRFinderPlus genotypes sourced from NCBI via [query_ncbi_bq_pheno] function, without reformatting.
#' @format `staph_geno_ncbi_cloud_raw` A data frame with 4064 rows and 9 columns representing all Staphylococcus aureus genotyping results for markers associated with class aminoglycoside or tetracycline.
#'
#' Columns include:
#' - `biosample_acc`: Sample identifier.
#' - `scientific_name`: Organism name.
#' - `Gene symbol`, `Class`, `Subclass`, `Element type`, `Element subtype`, `Method`, `Hierarchy_node`: Key results fields from AMRFinderPlus.
#' @source <https://www.ncbi.nlm.nih.gov/pathogens/microbigge/>
"staph_geno_ncbi_cloud_raw"


#' S. aureus Example of Imported EBI Phenotype Data
#'
#' Phenotypes sourced from EBI AMR Portal using the [download_ebi] function and imported to AMRgen phenotype table format.
#' @format `staph_pheno_ebi` A data frame with 218 rows and 46 columns representing all Staphylococcus phenotyping results for amikacin and doxycycline downloaded from EBI using [download_ebi], and imported into AMRgen format using [import_pheno].
#'
#' Columns include:
#' - `id`: Sample identifier.
#' - `drug`: Antibiotic identifier, as class 'ab'.
#' - `mic`: MIC data, as class 'mic'.
#' - `disk`: Disk diffusion zone diameter data, as class 'disk'.
#' - `pheno_provided`, `pheno_eucast`, `pheno_clsi`, `ecoff`: S/I/R phenotypes as downloaded from EBI, and as re-interpreted from mic/disk measures against EUCAST 2024 breakpoints.
#' - ...: Additional data columns from EBI.
#' @source <https://www.ebi.ac.uk/amr/>
"staph_pheno_ebi"


#' S. aureus Example of Imported EBI Genotype Data
#'
#' Phenotypes sourced from EBI AMR Portal using the [download_ebi] function and imported to AMRgen phenotype table format.
#' @format `staph_geno_ebi` A data frame with 198344 rows and 34 columns representing all Staphylococcus genotyping results downloaded from EBI using [download_ebi], and imported into AMRgen format using [import_amrfp].
#'
#' Columns include:
#' - `id`: Sample identifier.
#' - `drug`, `drug_class`: Antibiotic agent and class, determined by parsing AMRFinderPlus `subclass` field in the downloaded file.
#' - `gene`, `node`, `marker`: gene symbol, parsed from `amr_element_symbol` field in the downloaded file.
#' - `mutation`: mutation within gene, parsed into HGVS nomenclature format from `amr_element_symbol` field in the downloaded file.
#' - `marker.label`: label for genotype marker, combining `gene` and `mutation` information (deletion variants represented as `"gene:-"`).
#' - ...: Additional data columns from EBI.
#' @source <https://www.ebi.ac.uk/amr/>
"staph_geno_ebi"


#' NCBI Subclass mapping to drug class
#'
#' Mapping of NCBI refgene / AMRFinderPlus Subclass terms that are not present in the AMR package as drug class terms. Used internally when importing AMRFinderPlus results into AMRgen genotype table format.
#' @format `amrfp_drugs_table` A data frame with 21 rows and 2 columns.
#'
#' Columns include:
#' - `AMRFP_Subclass`: NCBI term
#' - `drug_class`: Name of drug class as it should appear in imported genotype table.
"amrfp_drugs_table"


#' SIRscan antibiotic code mapping
#'
#' Reference table mapping Bio-Rad SIRscan antibiotic codes to antibiotic names
#' recognised by [AMR::as.ab()]. Used as the default lookup in
#' [import_sirscan_pheno()] to translate codes that the AMR package does not
#' recognise directly. Users can supply their own table via the `sirscan_codes`
#' argument if their SIRscan configuration uses different code meanings.
#'
#' @format `sirscan_codes` A data frame with 11 rows and 2 columns:
#'
#' Columns include:
#' - `sirscan_code`: The antibiotic code as it appears in SIRscan export files.
#' - `ab_name`: Antibiotic name string passed to [AMR::as.ab()] for translation.
#'
#' @details
#' Confirmed codes (verified from Bio-Rad catalogue or collaborator communication):
#' `CF30` (cephalothin 30 mcg disk), `MA` (cefamandole), `SSS` (sulfonamides),
#' `SXT25` (trimethoprim/sulfamethoxazole 25 mcg disk).
#'
#' Codes mapped by French CASFM/SIRscan convention, not yet confirmed in official
#' Bio-Rad documentation: `S` (streptomycin), `K` (kanamycin),
#' `C` (chloramphenicol), `NALI` (nalidixic acid), `AZ` (azithromycin),
#' `MM` (minocycline), `ERM` (erythromycin).
#'
#' Codes with no confirmed mapping (`CAN`, `ECM`, `ICM`) are absent from this
#' table; they will return `NA` from [AMR::as.ab()] with a warning. Update this
#' table or supply your own once the correct mappings are known.
"sirscan_codes"


#' E. coli AST data from Mills et al 2022
#'
#' Phenotyping data published in Mills et al, Genome Medicine (2022) 14:147, downloaded via EBI AMR portal, and imported to AMRgen phenotype table format. Corresponding genotype data is available in `geno_eco_2075`.
#' @format `pheno_eco_2075` A data frame with 37350 rows and 37 columns representing MIC results for 2075 E. coli isolates tested against 18 drug agents, using BD Phoenix.
#'
#' Columns include:
#' - `id`: Sample identifier (BioSample).
#' - `drug`: Antibiotic identifier, as class 'ab'.
#' - `mic`: MIC data, as class 'mic'.
#' - `pheno_provided`: S/I/R phenotypes as downloaded from EBI.
#' - ...: Additional data columns from EBI.
#' @source <https://www.ebi.ac.uk/amr/>
"pheno_eco_2075"


#' E. coli genotype data from Mills et al 2022
#'
#' Genotyping data for isolates published in Mills et al, Genome Medicine (2022) 14:147, generated using AMRFinderPlus v3.12.8 and downloaded from the [AllTheBacteria](https://github.com/AllTheBacteria/AllTheBacteria/tree/main/reproducibility/All-samples/AMR/AMRFinderPlus) project, and imported to AMRgen genotype table format. Corresponding MIC data is available in `pheno_eco_2075`.
#' @format `geno_eco_2075` A data frame with 56064 rows and 24 columns representing AMRFinderPlus genotyping results for 2075 E. coli isolates.
#'
#' Columns include:
#' - `id`: Sample identifier.
#' - `drug`, `drug_class`: Antibiotic agent and class, determined by parsing AMRFinderPlus `subclass` field in the downloaded file.
#' - `gene`, `node`, `marker`: gene symbol, parsed from `amr_element_symbol` field in the downloaded file.
#' - `mutation`: mutation within gene, parsed into HGVS nomenclature format from `amr_element_symbol` field in the downloaded file.
#' - `marker.label`: label for genotype marker, combining `gene` and `mutation` information (deletion variants represented as `"gene:-"`).
#' - ...: Additional data columns from AMRFinderPlus
#' @source <https://github.com/AllTheBacteria/AllTheBacteria>
"geno_eco_2075"


#' N. gonorrhoeae Euro-GASP Phenotype Data Use Case 1
#'
#' Minimum inhibitory concentration (MIC) data for *Neisseria gonorrhoeae* isolates
#' from three European Gonococcal Antimicrobial Surveillance Programme (Euro-GASP)
#' genomic surveys (2013, 2018, 2020), from
#' Harris *et al.* (2018) \doi{10.1016/S1473-3099(18)30225-1},
#' Sánchez-Busó *et al.* (2022) \doi{10.1016/S2666-5247(22)00044-1}, and
#' Golparian *et al.* (2024) \doi{10.1016/S2666-5247(23)00370-1}.
#'
#' @format `eurogasp_pheno_raw` A data frame with 5,361 rows and 5 columns:
#' - `id`: Sample identifier (ENA run accession).
#' - `Azithromycin`: MIC value in mg/L for azithromycin (numeric; n = 5,055).
#' - `Ciprofloxacin`: MIC value in mg/L for ciprofloxacin (numeric; n = 5,360).
#' - `Cefixime`: MIC value in mg/L for cefixime (character, to preserve inequality prefixes such as `<0.016`).
#' - `Ceftriaxone`: MIC value in mg/L for ceftriaxone (numeric; n = 5,361).
#'
#' @source ENA projects [PRJEB9227](https://www.ebi.ac.uk/ena/browser/view/PRJEB9227),
#' [PRJEB34068](https://www.ebi.ac.uk/ena/browser/view/PRJEB34068),
#' [PRJEB58139](https://www.ebi.ac.uk/ena/browser/view/PRJEB58139).
"eurogasp_pheno_raw"


#' N. gonorrhoeae Euro-GASP Genotype Data Use Case 1
#'
#' Raw concatenated output from AMRFinderPlus v4.0.23 (database 2025-03-25.1) run on
#' *Neisseria gonorrhoeae* genome assemblies from three Euro-GASP genomic surveys
#' (2013, 2018, 2020). Assemblies were generated with SPAdes v3.15.5 and quality-assessed
#' with QUAST v5.1. This object serves as the genotype input for [import_amrfp].
#'
#' @format `eurogasp_geno_raw` A data frame with 54,764 rows and 24 columns:
#' - `Name`: Sample identifier (ENA run accession).
#' - `Protein identifier`: Protein identifier (not used for *N. gonorrhoeae* assemblies; all `NA`).
#' - `Contig id`: Assembly contig identifier.
#' - `Start`, `Stop`: Start and stop positions of the AMR element on the contig.
#' - `Strand`: Strand orientation (`+` or `-`).
#' - `Element symbol`: AMRFinderPlus element symbol (gene name and/or mutation, e.g. `gyrA_S91F`).
#' - `Sequence name`: Full descriptive name of the AMR element.
#' - `Scope`: AMRFinderPlus scope (`core` or `plus`).
#' - `Element type`: Type of AMR element (e.g. `AMR`).
#' - `Element subtype`: Subtype of AMR element (e.g. `POINT`, `AMR`).
#' - `Class`: Antibiotic class (e.g. `QUINOLONE`, `BETA-LACTAM`).
#' - `Subclass`: Antibiotic subclass (e.g. `CEPHALOSPORIN`, `TETRACYCLINE`).
#' - `Method`: Detection method used by AMRFinderPlus (e.g. `POINTX`, `BLASTX`).
#' - `Target length`, `Reference sequence length`, `Alignment length`: Sequence length metrics (bp).
#' - `% Coverage of reference sequence`: Percentage of reference sequence covered by the alignment.
#' - `% Identity to reference sequence`: Percentage identity to the closest reference sequence.
#' - `Accession of closest sequence`: NCBI accession of the closest reference sequence.
#' - `Name of closest sequence`: Name of the closest reference sequence.
#' - `HMM id`, `HMM description`: HMM-based annotation fields (all `NA` for this dataset).
#' - `Hierarchy node`: Gene hierarchy node name, required for [import_amrfp] (enabled by `--print_node` flag).
#'
#' @source ENA projects [PRJEB9227](https://www.ebi.ac.uk/ena/browser/view/PRJEB9227),
#' [PRJEB34068](https://www.ebi.ac.uk/ena/browser/view/PRJEB34068),
#' [PRJEB58139](https://www.ebi.ac.uk/ena/browser/view/PRJEB58139).
#' See also Harris *et al.* (2018) \doi{10.1016/S1473-3099(18)30225-1},
#' Sánchez-Busó *et al.* (2022) \doi{10.1016/S2666-5247(22)00044-1}, and
#' Golparian *et al.* (2024) \doi{10.1016/S2666-5247(23)00370-1}.
#' @section Loading:
#' This dataset is not included in the installed package, to keep its size small. Load it with `eurogasp_geno_raw <- load_example_data("eurogasp_geno_raw")`, which requires an internet connection. See [load_example_data()].
#' @name eurogasp_geno_raw
#' @keywords datasets
NULL


#' N. gonorrhoeae PBP2 Mutations Phenotype Data Use Case 2
#'
#' Ceftriaxone MIC data for *Neisseria gonorrhoeae* isolates from multiple studies
#' enriched for decreased susceptibility and resistance to ceftriaxone, including
#' Euro-GASP 2020, ceftriaxone-resistant isolates from the United Kingdom and England,
#' isolates from Asia, and WHO reference genomes. Used to investigate mosaic PBP2
#' variants and their association with ceftriaxone MICs.
#'
#' @format `ngono_cro_pheno_raw` A data frame with 2,191 rows and 4 columns:
#' - `id`: Sample identifier (ENA run accession).
#' - `Ceftriaxone`: MIC value in mg/L for ceftriaxone (character, to preserve inequality prefixes).
#' - `penA`: *penA* mosaic allele type identifier (e.g. `60.001`, `237.001`).
#' - `study`: Source study identifier (e.g. `fifer2024`).
#'
#' @source ENA projects [PRJEB58139](https://www.ebi.ac.uk/ena/browser/view/PRJEB58139),
#' [PRJEB57389](https://www.ebi.ac.uk/ena/browser/view/PRJEB57389),
#' [PRJEB76977](https://www.ebi.ac.uk/ena/browser/view/PRJEB76977),
#' [PRJEB45627](https://www.ebi.ac.uk/ena/browser/view/PRJEB45627),
#' [PRJNA577446](https://www.ebi.ac.uk/ena/browser/view/PRJNA577446),
#' [PRJNA776899](https://www.ebi.ac.uk/ena/browser/view/PRJNA776899),
#' [PRJNA778600](https://www.ebi.ac.uk/ena/browser/view/PRJNA778600),
#' [PRJNA560592](https://www.ebi.ac.uk/ena/browser/view/PRJNA560592),
#' [PRJNA874857](https://www.ebi.ac.uk/ena/browser/view/PRJNA874857),
#' [PRJNA909328](https://www.ebi.ac.uk/ena/browser/view/PRJNA909328),
#' [PRJNA957547](https://www.ebi.ac.uk/ena/browser/view/PRJNA957547),
#' [PRJNA1161034](https://www.ebi.ac.uk/ena/browser/view/PRJNA1161034),
#' [PRJNA1189294](https://www.ebi.ac.uk/ena/browser/view/PRJNA1189294),
#' [PRJNA1067895](https://www.ebi.ac.uk/ena/browser/view/PRJNA1067895).
#' See also Golparian *et al.* (2024) \doi{10.1016/S2666-5247(23)00370-1},
#' Day *et al.* (2022) \doi{10.2807/1560-7917.ES.2022.27.46.2200803},
#' Fifer *et al.* (2024) \doi{10.1093/jac/dkae369},
#' van der Veen *et al.* (2026) \doi{10.1093/cid/ciaf530},
#' Unemo *et al.* (2024) \doi{10.1093/jac/dkae176}.
"ngono_cro_pheno_raw"

#' N. gonorrhoeae PBP2 Mutations Genotype Data Use Case 2
#'
#' Raw concatenated output from AMRFinderPlus run on *Neisseria gonorrhoeae* genome
#' assemblies from multiple studies enriched for ceftriaxone decreased susceptibility
#' and resistance (total n = 2,101 genomes). This object serves as the genotype input
#' for [import_amrfp] and is used to investigate mosaic PBP2 (*penA*) variants
#' associated with ceftriaxone resistance.
#'
#' @format `ngono_cro_geno_raw` A data frame with 23,885 rows and 24 columns:
#' - `Name`: Sample identifier (ENA run accession).
#' - `Protein id`: Protein identifier (all `NA`).
#' - `Contig id`: Assembly contig identifier.
#' - `Start`, `Stop`: Start and stop positions of the AMR element on the contig.
#' - `Strand`: Strand orientation (`+` or `-`).
#' - `Element symbol`: AMRFinderPlus element symbol (e.g. `pbp2`, `penA_A510V`).
#' - `Element name`: Full descriptive name of the AMR element.
#' - `Scope`: AMRFinderPlus scope (`core` or `plus`).
#' - `Element Type`: Type of AMR element (e.g. `AMR`).
#' - `Subtype`: Subtype of AMR element (e.g. `POINT`, `AMR`).
#' - `Class`: Antibiotic class (e.g. `BETA-LACTAM`).
#' - `Subclass`: Antibiotic subclass (e.g. `CEPHALOSPORIN`).
#' - `Method`: Detection method (e.g. `POINTX`, `BLASTX`).
#' - `Target length`, `Reference sequence length`, `Alignment length`: Sequence length metrics (bp).
#' - `% Coverage of reference`, `% Identity to reference`: Alignment quality metrics.
#' - `Closest reference accession`: NCBI accession of the closest reference sequence.
#' - `Closest reference name`: Name of the closest reference sequence.
#' - `HMM accession`, `HMM description`: HMM-based annotation fields (all `NA`).
#' - `Hierarchy node`: Gene hierarchy node name required for [import_amrfp].
#'
#' @source ENA projects
#' [PRJEB58139](https://www.ebi.ac.uk/ena/browser/view/PRJEB58139),
#' [PRJEB57389](https://www.ebi.ac.uk/ena/browser/view/PRJEB57389),
#' [PRJEB76977](https://www.ebi.ac.uk/ena/browser/view/PRJEB76977),
#' [PRJEB45627](https://www.ebi.ac.uk/ena/browser/view/PRJEB45627),
#' [PRJNA577446](https://www.ebi.ac.uk/ena/browser/view/PRJNA577446),
#' [PRJNA776899](https://www.ebi.ac.uk/ena/browser/view/PRJNA776899),
#' [PRJNA778600](https://www.ebi.ac.uk/ena/browser/view/PRJNA778600),
#' [PRJNA560592](https://www.ebi.ac.uk/ena/browser/view/PRJNA560592),
#' [PRJNA874857](https://www.ebi.ac.uk/ena/browser/view/PRJNA874857),
#' [PRJNA909328](https://www.ebi.ac.uk/ena/browser/view/PRJNA909328),
#' [PRJNA957547](https://www.ebi.ac.uk/ena/browser/view/PRJNA957547),
#' [PRJNA1161034](https://www.ebi.ac.uk/ena/browser/view/PRJNA1161034),
#' [PRJNA1189294](https://www.ebi.ac.uk/ena/browser/view/PRJNA1189294),
#' [PRJNA1067895](https://www.ebi.ac.uk/ena/browser/view/PRJNA1067895).
#' See also Golparian *et al.* (2024) \doi{10.1016/S2666-5247(23)00370-1},
#' Day *et al.* (2022) \doi{10.2807/1560-7917.ES.2022.27.46.2200803},
#' Fifer *et al.* (2024) \doi{10.1093/jac/dkae369},
#' van der Veen *et al.* (2026) \doi{10.1093/cid/ciaf530},
#' Unemo *et al.* (2024) \doi{10.1093/jac/dkae176}.
#' @section Loading:
#' This dataset is not included in the installed package, to keep its size small. Load it with `ngono_cro_geno_raw <- load_example_data("ngono_cro_geno_raw")`, which requires an internet connection. See [load_example_data()].
#' @name ngono_cro_geno_raw
#' @keywords datasets
NULL


#' N. gonorrhoeae Tetracycline Resistance Phenotype Data Use Case 3
#'
#' Tetracycline MIC data for 409 *Neisseria gonorrhoeae* isolates collected in
#' Eastern Spain between 2021 and 2024, used to investigate genetic determinants
#' of tetracycline resistance and implications for doxy-PEP strategies.
#' Described in Sánchez-Serrano *et al.* (2026) <doi:10.1016/j.cmi.2025.12.026>.
#'
#' @format `ngono_tet_pheno_raw` A data frame with 409 rows and 2 columns:
#' - `id`: Sample identifier (ENA run accession).
#' - `Tetracycline`: MIC value in mg/L for tetracycline (numeric).
#'
#' @source ENA project [PRJEB83795](https://www.ebi.ac.uk/ena/browser/view/PRJEB83795).
#' See Sánchez-Serrano *et al.* (2026) \doi{10.1016/j.cmi.2025.12.026}.
"ngono_tet_pheno_raw"


#' N. gonorrhoeae Tetracycline Resistance Genotype Data Use Case 3
#'
#' Raw concatenated output from AMRFinderPlus run on *Neisseria gonorrhoeae* genome
#' assemblies from 409 isolates collected in eastern Spain (2021–2024). This object
#' serves as the genotype input for [import_amrfp] and is used to investigate
#' the genetic basis of tetracycline resistance, including the chromosomal *rpsJ* V57M
#' mutation and the plasmid-borne *tet(M)* gene.
#'
#' @format `ngono_tet_geno_raw` A data frame with 4,428 rows and 24 columns:
#' - `Name`: Sample identifier (ENA run accession).
#' - `Protein id`: Protein identifier (all `NA`).
#' - `Contig id`: Assembly contig identifier.
#' - `Start`, `Stop`: Start and stop positions of the AMR element on the contig.
#' - `Strand`: Strand orientation (`+` or `-`).
#' - `Element symbol`: AMRFinderPlus element symbol (e.g. `rpsJ_V57M`, `tet(M)`).
#' - `Element name`: Full descriptive name of the AMR element.
#' - `Scope`: AMRFinderPlus scope (`core` or `plus`).
#' - `Type`: Type of AMR element (e.g. `AMR`).
#' - `Subtype`: Subtype of AMR element (e.g. `POINT`, `AMR`, `ALLELEX`).
#' - `Class`: Antibiotic class (e.g. `TETRACYCLINE`, `BETA-LACTAM`, `RIFAMYCIN`).
#' - `Subclass`: Antibiotic subclass (e.g. `TETRACYCLINE`, `CEPHALOSPORIN`, `RIFAMPIN`).
#' - `Method`: Detection method (e.g. `POINTX`, `BLASTX`, `ALLELEX`).
#' - `Target length`, `Reference sequence length`, `Alignment length`: Sequence length metrics (bp).
#' - `% Coverage of reference`, `% Identity to reference`: Alignment quality metrics.
#' - `Closest reference accession`: NCBI accession of the closest reference sequence.
#' - `Closest reference name`: Name of the closest reference sequence.
#' - `HMM accession`, `HMM description`: HMM-based annotation fields (all `NA`).
#' - `Hierarchy node`: Gene hierarchy node name required for [import_amrfp].
#'
#' @source ENA BioProject [PRJEB83795](https://www.ebi.ac.uk/ena/browser/view/PRJEB83795).
#' See Sánchez-Serrano *et al.* (2026) \doi{10.1016/j.cmi.2025.12.026}.
"ngono_tet_geno_raw"


#' N. gonorrhoeae Euro-GASP azithromycin data vs EUCAST reference distribution
#'
#' Minimum inhibitory concentration (MIC) distributions for azithromycin in
#' *Neisseria gonorrhoeae* isolates. EUCAST reference distribution (retrieved
#' March 2026 using [compare_mic_with_eucast()]) compared with data from three
#' European Gonococcal Antimicrobial
#' Surveillance Programme (Euro-GASP) genomic surveys (2013, 2018, 2020), see
#' Harris *et al.* (2018) \doi{10.1016/S1473-3099(18)30225-1},
#' Sánchez-Busó *et al.* (2022) \doi{10.1016/S2666-5247(22)00044-1}, and
#' Golparian *et al.* (2024) \doi{10.1016/S2666-5247(23)00370-1}.
#'
#' @format `azm_comparison` A data frame with 20 rows and 3 columns:
#' - `value`: MIC value
#' - `user`: Number of samples with each MIC value, from Euro-GASP data (total n=5,055 isolates)
#' - `eucast`: Number of samples with each MIC value, from EUCAST reference data (total n=59,442 isolates)
#'
#' @source https://mic.eucast.org/
"azm_comparison"

#' N. gonorrhoeae Euro-GASP ciprofloxacin data vs EUCAST reference distribution
#'
#' Minimum inhibitory concentration (MIC) distributions for ciprofloxacin in
#' *Neisseria gonorrhoeae* isolates. EUCAST reference distribution (retrieved
#' March 2026 using [compare_mic_with_eucast()]) compared with data from three
#' European Gonococcal Antimicrobial
#' Surveillance Programme (Euro-GASP) genomic surveys (2013, 2018, 2020), see
#' Harris *et al.* (2018) \doi{10.1016/S1473-3099(18)30225-1},
#' Sánchez-Busó *et al.* (2022) \doi{10.1016/S2666-5247(22)00044-1}, and
#' Golparian *et al.* (2024) \doi{10.1016/S2666-5247(23)00370-1}.
#'
#' @format `cip_comparison` A data frame with 20 rows and 3 columns:
#' - `value`: MIC value
#' - `user`: Number of samples with each MIC value, from Euro-GASP data (total n=5,025 isolates)
#' - `eucast`: Number of samples with each MIC value, from EUCAST reference data (total n=50,243 isolates)
#'
#' @source https://mic.eucast.org/
"cip_comparison"

#' N. gonorrhoeae Euro-GASP ceftriaxone data vs EUCAST reference distribution
#'
#' Minimum inhibitory concentration (MIC) distributions for ceftriaxone in
#' *Neisseria gonorrhoeae* isolates. EUCAST reference distribution (retrieved
#' March 2026 using [compare_mic_with_eucast()]) compared with data from three
#' European Gonococcal Antimicrobial
#' Surveillance Programme (Euro-GASP) genomic surveys (2013, 2018, 2020), see
#' Harris *et al.* (2018) \doi{10.1016/S1473-3099(18)30225-1},
#' Sánchez-Busó *et al.* (2022) \doi{10.1016/S2666-5247(22)00044-1}, and
#' Golparian *et al.* (2024) \doi{10.1016/S2666-5247(23)00370-1}.
#'
#' @format `cro_comparison` A data frame with 14 rows and 3 columns:
#' - `value`: MIC value
#' - `user`: Number of samples with each MIC value, from Euro-GASP data (total n=5,358 isolates)
#' - `eucast`: Number of samples with each MIC value, from EUCAST reference data (total n=47,903 isolates)
#'
#' @source https://mic.eucast.org/
"cro_comparison"

#' N. gonorrhoeae Euro-GASP cefixime data vs EUCAST reference distribution
#'
#' Minimum inhibitory concentration (MIC) distributions for cefixime in
#' *Neisseria gonorrhoeae* isolates. EUCAST reference distribution (retrieved
#' March 2026 using [compare_mic_with_eucast()]) compared with data from three
#' European Gonococcal Antimicrobial
#' Surveillance Programme (Euro-GASP) genomic surveys (2013, 2018, 2020), see
#' Harris *et al.* (2018) \doi{10.1016/S1473-3099(18)30225-1},
#' Sánchez-Busó *et al.* (2022) \doi{10.1016/S2666-5247(22)00044-1}, and
#' Golparian *et al.* (2024) \doi{10.1016/S2666-5247(23)00370-1}.
#'
#' @format `cfm_comparison` A data frame with 15 rows and 3 columns:
#' - `value`: MIC value
#' - `user`: Number of samples with each MIC value, from Euro-GASP data (total n=5,361 isolates)
#' - `eucast`: Number of samples with each MIC value, from EUCAST reference data (total n=35,582 isolates)
#'
#' @source https://mic.eucast.org/
"cfm_comparison"


#' Example Salmonella Genotype-Phenotype Data
#'
#' Raw genotype-phenotype data for *Salmonella enterica* genomes, one row per sample.
#'
#' @format `salm_raw` A data frame with 115 rows and 7 columns:
#' - `Sample`: Sample identifier
#' - `Source`, `Serovar`: Non-AMR related information about each isolate
#' - `CpL_Genotype`: List of genotypic parkers (separated by `;`)
#' - `Ciprofloxacin`, `Levofloxacin`, `Moxifloxacin`: MIC value for each drug
"salm_raw"

#' Example Kleborate Genotype Data from EuSCAPE project
#'
#' Raw Kleborate results file for *Klebsiella pneumoniae* genomes, one row per sample.
#'
#' @format `kleborate_raw` A data frame with 1,490 rows and 122 columns:
#' - `strain`: Sample identifier
#' - ...: Kleborate results columns
#' @source ENA BioProject [PRJEB10018](https://www.ebi.ac.uk/ena/browser/view/PRJEB10018).
#' See David *et al.* (2019) \doi{10.1038/s41564-019-0492-8}.
"kleborate_raw"

#' Example Kleborate v3.1.3 Genotype Data from EuSCAPE project
#'
#' Raw Kleborate v3.1.3 results file for *Klebsiella pneumoniae* genomes, one row per sample.
#'
#' @format `kleborate_raw_v313` A data frame with 1,490 rows and 113 columns:
#' - `strain`: Sample identifier
#' - ...: Kleborate results columns
#' @source ENA BioProject [PRJEB10018](https://www.ebi.ac.uk/ena/browser/view/PRJEB10018).
#' See David *et al.* (2019) \doi{10.1038/s41564-019-0492-8}.
"kleborate_raw_v313"

#' Table mapping Kleborate drug class columns
#'
#' Table mapping Kleborate drug class columns to class names recognised by AMR pkg
#'
#' @format `kleborate_classes` A data frame with 21 rows and 2 columns:
#' - `Kleborate_Class`: Column name in Kleborate output files
#' - `drug_class`: Valid drug class name recognised by AMR pkg
"kleborate_classes"


#' S. aureus Clindamycin Resistance Genotype Data
#'
#' Processed and filtered output from AMRFinderPlus run on *Staphylococcus aureus* genome
#' assemblies from AllTheBacteria. This object
#' was processed by [import_amrfp] and is used to investigate
#' the genetic basis of clindamycin resistance.
#'
#' @format `afp_CLI_public` A data frame with 43,287 rows and 42 columns:
#' - `id`: Sample identifier (ENA run accession).
#' - `Protein id`: Protein identifier (all `NA`).
#' - `Contig id`: Assembly contig identifier.
#' - `Start`, `Stop`: Start and stop positions of the AMR element on the contig.
#' - `Strand`: Strand orientation (`+` or `-`).
#' - `Element symbol`: AMRFinderPlus element symbol (e.g. `rpsJ_V57M`, `tet(M)`).
#' - `Element name`: Full descriptive name of the AMR element.
#' - `Scope`: AMRFinderPlus scope (`core` or `plus`).
#' - `Type`: Type of AMR element (e.g. `AMR`).
#' - `Subtype`: Subtype of AMR element (e.g. `POINT`, `AMR`, `ALLELEX`).
#' - `Class`: Antibiotic class (e.g. `TETRACYCLINE`, `BETA-LACTAM`, `RIFAMYCIN`).
#' - `Subclass`: Antibiotic subclass (e.g. `TETRACYCLINE`, `CEPHALOSPORIN`, `RIFAMPIN`).
#' - `Method`: Detection method (e.g. `POINTX`, `BLASTX`, `ALLELEX`).
#' - `Target length`, `Reference sequence length`, `Alignment length`: Sequence length metrics (bp).
#' - `% Coverage of reference`, `% Identity to reference`: Alignment quality metrics.
#' - `Closest reference accession`: NCBI accession of the closest reference sequence.
#' - `Closest reference name`: Name of the closest reference sequence.
#' - `HMM accession`, `HMM description`: HMM-based annotation fields (all `NA`).
#' - `Hierarchy node`: Gene hierarchy node name required for [import_amrfp].
#' - `variation type`: Type of genetic variation interpreted by [import_amrfp].
#' @source <https://github.com/AllTheBacteria/AllTheBacteria>
#' @section Loading:
#' This dataset is not included in the installed package, to keep its size small. Load it with `afp_CLI_public <- load_example_data("afp_CLI_public")`, which requires an internet connection. See [load_example_data()].
#' @name afp_CLI_public
#' @keywords datasets
NULL


#' Clindamycin MIC data for 5914 *Staphylococcus aureus* isolates
#'
#' Used to investigate genetic determinants of clindamycin resistance.
#' Downloaded from NCBI and EBI.
#'
#' @format `pheno_CLI_public` A data frame with 5914 rows and 34 columns:
#' - `id`: Sample identifier, imported from the `#BioSample` column in the raw input.
#' - `drug`: Antibiotic code, interpreted from `Antibiotic` using `as.ab`, used to interpret `ecoff` and `pheno` columns.
#' - `mic`: Minimum inhibitory concentration, formatted using `as.mic`, used to interpret `ecoff` and `pheno` columns.
#' - `disk`: Disk diffusion zone, formatted using `as.disk`, used to interpret `ecoff` and `pheno` columns.
#' - `pheno_eucast`: S/I/R classification according to EUCAST, interpreted using `as.sir`.
#' - `ecoff`: WT/NWT classification, interpreted using `as.sir`.
#' - `guideline`: Interpretation guidelines used to interpret `ecoff` and `pheno` columns.
#' - `method`: Test method, one of: `r toString(paste0('"', stats::na.omit(sort(unique(pheno_CLI_public$method))), "'"))`.
#' - `platform`: Testing platform, one of `r toString(paste0('"', stats::na.omit(sort(unique(pheno_CLI_public$platform))), "'"))`.
#' - `pheno_provided`: S/I/R interpretation as provided in the raw input.
#' - `spp_pheno`: Species identifier, interpreted from `Scientific name` using `as.mo`, used to interpret `ecoff` and `pheno` columns.
#' @source <https://www.ncbi.nlm.nih.gov/pathogens/ast>
#' @source <https://www.ebi.ac.uk/amr/>
"pheno_CLI_public"


#' ST data for *Staphylococcus aureus* genomes for clindamycin vignette
#'
#' Used to investigate the distribution of
#' clindamycin resistance determinants across lineages. Assemblies were generated by the
#' AllTheBacteria project and STs were determined based one the PubMLST scheme for
#' S. aureus <https://pubmlst.org/bigsdb/page/schemes>, using bactopia run by Robert Petit.
#'
#' @format `ST_data_CLI` A data frame with 37934 rows and 10 columns:
#' - `id`: Sample identifier, imported from the `#BioSample` column in the raw input.
#' - `schema`: Typing scheme used to determine sequence type (ST), in this case `pubmlst_saureus`.
#' - `ST`: Sequence type, determined by PubMLST scheme for S. aureus.
#' - `arc allele`: Allele identifier for the `arc` locus in the PubMLST scheme.
#' - `aroE allele`: Allele identifier for the `aroE` locus in the PubMLST scheme.
#' - `glpF allele`: Allele identifier for the `glpF` locus in the PubMLST scheme.
#' - `gmk allele`: Allele identifier for the `gmk` locus in the PubMLST scheme.
#' - `pta allele`: Allele identifier for the `pta` locus in the PubMLST scheme.
#' - `tpi allele`: Allele identifier for the `tpi` locus in the PubMLST scheme.
#' - `yqiL allele`: Allele identifier for the `yqiL` locus in the PubMLST scheme.
#' @source <https://github.com/AllTheBacteria/AllTheBacteria>
#' @section Loading:
#' This dataset is not included in the installed package, to keep its size small. Load it with `ST_data_CLI <- load_example_data("ST_data_CLI")`, which requires an internet connection. See [load_example_data()].
#' @name ST_data_CLI
#' @keywords datasets
NULL


#' DASSIM phenotype metadata
#'
#' Additional metadata relating to the DASSIM isolates found in Supplementary Data 1 of the following paper:
#' Molecular mechanisms of re-emerging chloramphenicol susceptibility in extended-spectrum beta-lactamase-producing
#' Enterobacterales. Nat Commun 15, 9019 (2024). Fabrice E Graf et al.
#'
#' @format `DASSIM_pheno_raw` A data frame with 840 rows and 15 columns:
#' - `Strain_ID`:  Strain_ID.
#' - `ST`:  Sequence Type.
#' - `Species`:  Species.
#' - `CHL susceptibility`:  susceptibility to chloramphenicol
#' - `CatA1`:  CatA1 presence/absence
#' - `CatA2`:  CatA2 presence/absence
#' - `CatB4`:  CatB4 presence/absence
#' - `CatB3`:  CatB3 presence/absence
#' - `FloR`:  FloR presence/absence
#' - `CmlA1`:  CmlA1 presence/absence
#' - `CmlA5`:  CmlA5 presence/absence
#' - `study`:  study presence/absence
#' - `ENA accession`:  ENA accession.
#' - `lane`:  lane.
#' - `seq`:  seq.
#' @source <https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-024-53391-2/MediaObjects/41467_2024_53391_MOESM4_ESM.xls>
"DASSIM_pheno_raw"


#' blantyreESBL AST data
#'
#' The antimicrobial susceptibility testing (AST) data from the blantyreESBL Github from Dr. Joseph Lewis.
#' Antimicrobial sensitivity testing (AST) was carried out on a subset of isolates using the disc-diffusion method
#' using British Society for Antimicrobial Chemotherapy (BSAC) guidelines (https://bsac.org.uk/).
#' AST was carried out for meropenem, amikacin, chloramphenicol, ciprofloxacin, co-trimoxazole and gentamicin.
#' However this dataset only contains the raw phenotype data (S/R).
#'
#' @format `btESBL_pheno` A data frame with 609 rows and 9 columns:
#' - `...1`:  Row count.
#' - `supplier_name`:  Strain ID.
#' - `organism`:  organism.
#' - `amikacin`:  amikacin antimicrobial susceptibility phenotype (S/R)
#' - `chloramphenicol`:  chloramphenicol antimicrobial susceptibility phenotype (S/R)
#' - `ciprofloxacin`:  ciprofloxacin antimicrobial susceptibility phenotype (S/R)
#' - `cotrimoxazole`:  cotrimoxazole antimicrobial susceptibility phenotype (S/R)
#' - `gentamicin`:  gentamicin antimicrobial susceptibility phenotype (S/R)
#' - `meropenem`:  meropenem antimicrobial susceptibility phenotype (S/R)
#' @source <https://github.com/joelewis101/blantyreESBL>
"btESBL_pheno"


#' DASSIM genotype data (AMRFinderPlus)
#'
#' The DASSIM dataset screened for Antimicrobial resistance genes (ARGs) using AMRFinderPlus v4.0.23
#'
#' @format `DASSIM_geno` A data frame with 12414 rows and 31 columns:
#' - `id`:  Name.
#' - `gene`:  gene.
#' - `mutation`:  mutation.
#' - `node`:  node.
#' - `marker`:  marker.
#' - `marker.label`:  marker.label.
#' - `drug`:  drug.
#' - `drug_class`:  drug_class.
#' - `Protein id`:  Protein id.
#' - `Contig id`:  Contig id.
#' - `Start`:  Start.
#' - `Stop`:  Stop.
#' - `Strand`:  Strand.
#' - `Gene symbol`:  Gene symbol.
#' - `Element name`:  Element name.
#' - `Scope`:  Scope.
#' - `Type`:  Type.
#' - `Subtype`:  Subtype.
#' - `Class`:  Class.
#' - `Subclass`:  Subclass.
#' - `Method`:  Method.
#' - `Target length`:  Target length.
#' - `Reference sequence length`:  Reference sequence length.
#' - `% Coverage of reference`:  % Coverage of reference.
#' - `% Identity to reference`:  % Identity to reference.
#' - `Alignment length`:  Alignment length.
#' - `Closest reference accession`:  Closest reference accession.
#' - `Closest reference name`:  Closest reference name.
#' - `HMM accession`:  HMM accession.
#' - `HMM description`:  HMM description.
#' - `variation type`:  variation type.
#' @source <https://www.ebi.ac.uk/ena/browser/view/PRJEB26677>
#' @source <https://www.ebi.ac.uk/ena/browser/view/PRJEB36486>
#' @section Loading:
#' This dataset is not included in the installed package, to keep its size small. Load it with `DASSIM_geno <- load_example_data("DASSIM_geno")`, which requires an internet connection. See [load_example_data()].
#' @name DASSIM_geno
#' @keywords datasets
NULL


#' NCBI AST for Escherichia coli tested against chloramphenicol
#'
#' NCBI Antibiotic Susceptibility Test (AST) Browser data for Escherichia coli tested against chloramphenicol.
#'
#' @format `NCBI_Ecoli_pheno_chl` A data frame with 6,859 rows and 17 columns:
#' - `id`: Sample identifier, imported from the `BioSample` column in the raw input.
#' - `drug`: Antibiotic code, interpreted from `Antibiotic` using `as.ab`.
#' - `mic`: Minimum inhibitory concentration, formatted using `as.mic`.
#' - `disk`: Disk diffusion zone, formatted using `as.disk`.
#' - `method`, `platform`, `guideline`: Test method and platform and interpretation guideline.
#' - `pheno_provided`: S/I/R interpretation as provided in the raw input.
#' - `spp_pheno`: Species identifier, interpreted from `Scientific name` using `as.mo`, used to interpret `ecoff` and `pheno` columns.
#' - ...: Additional data columns from the NCBI AST Browser
#' @source <https://www.ncbi.nlm.nih.gov/pathogens/ast#chloramphenicol%20AND%20Escherichia>
"NCBI_Ecoli_pheno_chl"


#' MicroBIGG-E for E.coli containing all chloramphenicol resistance genes
#'
#' Data from NCBI Pathogen Detection Microbial Browser for Identification of Genetic and Genomic Elements (MicroBIGG-E),
#' containing all chloramphenicol resistance gene hits in Escherichia coli genomes, imported using [import_amrfp()].
#'
#' @format `MICROBIGGE_Ecoli_CHLR` A data frame with 95,776 rows and 27 columns:
#' - `id`:  BioSample.
#' - `drug`, `drug_class`: Antibiotic agent and class, determined by parsing AMRFinderPlus `subclass` field in the downloaded file.
#' - `gene`, `node`, `marker`: gene identifiers.
#' - `mutation`: mutation within gene, parsed into HGVS nomenclature format from `amr_element_symbol` field in the downloaded file.
#' - `% Coverage of reference`:  % Coverage of reference.
#' - `% Identity to reference`:  % Identity to reference.
#' - ...: Additional data columns from AMRFinderPlus
#' @source <https://www.ncbi.nlm.nih.gov/pathogens/microbigge/#chloramphenicol%20AND%20Escherichia>
#' @section Loading:
#' This dataset is not included in the installed package, to keep its size small. Load it with `MICROBIGGE_Ecoli_CHLR <- load_example_data("MICROBIGGE_Ecoli_CHLR")`, which requires an internet connection. See [load_example_data()].
#' @name MICROBIGGE_Ecoli_CHLR
#' @keywords datasets
NULL

#' Example Resistance Gene Identifier (RGI) v6.0.6 Genotype Data
#'
#' Subset of a raw RGI v6.0.6 results file (run with `--include_loose`) for 5 genomes, one AMR determinant per row.
#' All Perfect and Strict hits are included; of the Loose hits, only the 10 with the highest identity per genome and model type are included, to keep the package size small.
#' The full results file is available in the `data-raw` folder of the AMRgen GitHub repository.
#' Includes multiple species to cover all four model types currently detected by RGI (protein homolog model, protein variant model, protein overexpression model, and rRNA gene variant model)
#' Includes Perfect, Strict, and Loose hits to test `exclude_loose` parameter
#'
#' @format `rgi_raw` A data frame with 410 rows and 29 columns:
#' - `ORF_ID`: Sample identifier
#' - ...: RGI results columns
#' @source Four colistin-resistant isolates from Bioproject PRJNA966919 <https://www.ncbi.nlm.nih.gov/datasets/genome/?bioproject=PRJNA966919>.
#' @source One genome with rRNA gene variant models detected (GCF_000249055.1).
"rgi_raw"

#' Table mapping CARD/RGI drug class and antibiotic columns
#'
#' Table mapping CARD/RGI drug class / antibiotic columns to class / antibiotic names recognised by AMR pkg
#'
#' @format `rgi_drugs_table` A data frame with 3 rows and 70 columns:
#' - `RGI_DrugClassAgent`: RGI/CARD drug class / antibiotic that is not recognized by AMR pkg
#' - `drug_class`: Valid drug class name recognised by AMR pkg
#' - `drug`: Valid antibiotic name recognised by AMR pkg
"rgi_drugs_table"

#' Table mapping CARD/RGI Model ID and CARD Short Name
#'
#' Table mapping all CARD/RGI Model ID and CARD Short Name to convert long names into shortened AMR determinant names
#'
#' @format `rgi_short_name_table` A data frame with 6445 rows and 2 columns:
#' - `Model ID`: RGI/CARD model ID column
#' - `CARD Short Name`: Shortened AMR determinant names
#' @source Two columns extracted from: <https://card.mcmaster.ca/latest/data> in aro_index.tsv
"rgi_short_name_table"


#' Example Resistance Gene Identifier (RGI) v6.0.6 Genotype Data from EuSCAPE project
#'
#' Raw RGI v6.0.6 results file for Klebsiella pneumoniae from EuSCAPE project, one AMR determinant per row.
#' Includes only Perfect and Strict hits
#' Samples IDs that have no AMR markers were added to the `ORF_ID` column with remaining blank rows since RGI will generate blank outputs for these samples
#' Columns `Predicted_DNA`, `Predicted_Protein`, and `CARD_Protein_Sequence` were removed to reduce file size.
#'
#' @format `rgi_EuSCAPE_raw` A data frame with 59,448 rows and 25 columns:
#' - `ORF_ID`: Sample identifier
#' - ...: RGI results columns
#' @source ENA BioProject [PRJEB10018](https://www.ebi.ac.uk/ena/browser/view/PRJEB10018).
#' See David *et al.* (2019) \doi{10.1038/s41564-019-0492-8}.
"rgi_EuSCAPE_raw"


#' Example AMRFinderPlus Genotype Data from EuSCAPE project
#'
#' AMRFinderPlus results file for Klebsiella pneumoniae from EuSCAPE project, one AMR determinant per row, downloaded from the EBI AMR portal using [download_ebi()] and imported using [import_geno()].
#'
#' @format `kp_mero_amrfp` A data frame with 32,385 rows and 34 columns:
#' - `id`:  BioSample.
#' - `drug`, `drug_class`: Antibiotic agent and class, determined by parsing AMRFinderPlus `subclass` field in the downloaded file.
#' - `gene`, `node`, `marker`: gene identifiers.
#' - `mutation`: mutation within gene, parsed into HGVS nomenclature format from `amr_element_symbol` field in the downloaded file.
#' - `% Coverage of reference`:  % Coverage of reference.
#' - `% Identity to reference`:  % Identity to reference.
#' - ...: Additional data columns from AMRFinderPlus
#' @source [EBI AMR Portal](https://www.ebi.ac.uk/amr/).
#' See David *et al.* (2019) \doi{10.1038/s41564-019-0492-8}.
#' @section Loading:
#' This dataset is not included in the installed package, to keep its size small. Load it with `kp_mero_amrfp <- load_example_data("kp_mero_amrfp")`, which requires an internet connection. See [load_example_data()].
#' @name kp_mero_amrfp
#' @keywords datasets
NULL


#' Meropenem Phenotype Data from EuSCAPE project
#'
#' Meropenem phenotype data for Klebsiella pneumoniae from EuSCAPE project, one sample per row, downloaded from the EBI AMR portal using [download_ebi()] and imported using [import_pheno()].
#'
#' @format `kp_mero_euscape` A data frame with 1,490 rows and 43 columns:
#' - `id`: Sample identifier, imported from the `BioSample` column in the raw input.
#' - `drug`: Antibiotic code, interpreted from `Antibiotic` using `as.ab`.
#' - `mic`: Minimum inhibitory concentration, formatted using `as.mic`.
#' - `disk`: Disk diffusion zone, formatted using `as.disk`.
#' - `method`, `platform`, `guideline`: Test method and platform and interpretation guideline.
#' - `pheno_provided`: S/I/R interpretation as provided in the raw input.
#' - `spp_pheno`: Species identifier, interpreted from `Scientific name` using `as.mo`, used to interpret `ecoff` and `pheno` columns.
#' - ...: Additional data columns from EBI AMR Portal
#' @source [EBI AMR Portal](https://www.ebi.ac.uk/amr/).
#' See David *et al.* (2019) \doi{10.1038/s41564-019-0492-8}.
"kp_mero_euscape"
