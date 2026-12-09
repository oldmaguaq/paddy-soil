# paddy-soil

Plotting code and source data for the main figures of

**[Manuscript title]**
[Authors]. [Journal], [Year]. DOI: [manuscript DOI, add after publication]

This repository is archived on Zenodo at https://doi.org/10.5281/zenodo.XXXXXXX.

## Overview

The scripts reproduce the main-text figure panels from processed data tables. Raw metagenomic and metatranscriptomic reads are not included and are available from [repository] under accession [accession number]. Gene and MAG abundances (metagenome, metaG) and expression levels (metatranscriptome, metaT) were calculated as TPM with CoverM and are provided here as summary tables.

## Repository layout

Each figure has its own folder containing one R script, the input tables, and, where needed, a Python helper that prepares an input table for the R script.

```
Fig 1/
  Fig 1.R                          Panels A to D
  A_envs_Eh_SO4.txt                Eh and sulfate over the incubation (mean and error)
  B_peak-area-normalized XES spectra.txt   XES spectra of standards and soil samples
  B_XES_LCF_merged.py              Linear combination fitting of the XES spectra
  C_all_tpm_sum_metaG.txt          Summed TPM of sulfur genes, metagenome
  C_all_tpm_sum_metaT.txt          Summed TPM of sulfur genes, metatranscriptome
  D_transcript_data.txt            Transcript abundance of each sulfur transformation
  D_node.txt                       Node coordinates of the sulfur species network
  D_plot_files.py                  Builds D_edge.txt from D_transcript_data.txt
  D_edge.txt                       Network edges (output of D_plot_files.py)
Fig 2/
  Fig 2.R                          Panels A and B
  A_all_tpm_mean_metaG_MAGs.txt    Mean TPM per class, metagenome
  A_all_tpm_mean_metaT_MAGs.txt    Mean TPM per class, metatranscriptome
  B_gene_folder/                   Per-gene TPM by class, one metaG and one metaT file per gene (25 genes)
  B_prepare_sankey_data.py         Builds B_sankey_input.csv from B_gene_folder/
  B_sankey_input.csv               Sankey input (output of B_prepare_sankey_data.py)
Fig 3/
  Fig 3.R                          Panels A and B
  A_SRB_MAGs_abundance_gtdb_metaG_rmgtdb.txt   MAG abundance, metagenome
  A_SRB_MAGs_abundance_gtdb_metaT_rmgtdb.txt   MAG abundance, metatranscriptome
  B_SRB_type_gene_abundance.txt    Gene abundance by Dsr/Sox configuration
Fig 4/
  Fig. 4.R                         Panel B
  B_GCA_latlon_habitat_raw_sel_reductive_dsr_sox_group.txt   Coordinates and habitat of genomes
```

## Figure panels

| Panel | What it shows | Script |
|-------|---------------|--------|
| Fig. 1A | Redox potential (Eh) and sulfate over time, dashed line at day 40 | `Fig 1/Fig 1.R` |
| Fig. 1B | Peak-area-normalized sulfur XES spectra of standards (ZnS, S, Na2SO3, CuSO4) and samples | `Fig 1/Fig 1.R`, `B_XES_LCF_merged.py` |
| Fig. 1C | Summed metaG and metaT TPM of sulfur-cycling genes over time | `Fig 1/Fig 1.R` |
| Fig. 1D | Network of sulfur species with edge width scaled to transcript abundance | `Fig 1/Fig 1.R`, `D_plot_files.py` |
| Fig. 2A | metaG and metaT TPM of MAGs summed by class over time | `Fig 2/Fig 2.R` |
| Fig. 2B | Sankey diagram of class-level expression of sulfur transformations | `Fig 2/Fig 2.R`, `B_prepare_sankey_data.py` |
| Fig. 3A | metaG and metaT abundance of sulfate-reducing MAGs, shown in abundance bins | `Fig 3/Fig 3.R` |
| Fig. 3B | Gene abundance by Dsr, Dsr+Sox and rDsr+Sox configuration (pie charts) | `Fig 3/Fig 3.R` |
| Fig. 4B | Sampling locations and habitats of genomes with reductive or mixed Dsr and Sox | `Fig 4/Fig. 4.R` |

Panels that are not listed, such as the phylogenetic trees and gene presence/absence heatmaps, were generated with other tools and are not part of this repository. Final figures were assembled in [Adobe Illustrator / Inkscape], so layout, labels and colours in the published figures can differ from the script output.

## Input data

All tables are tab-delimited text. Time points are named `day3`, `day15`, `day30`, `day40`, `day43` and `day70`. Days 3 to 40 are the reduction period and days 43 and 70 the reoxidation period.

| File | Columns and content |
|------|---------------------|
| `A_envs_Eh_SO4.txt` | `Day`, `Envs` (Eh or SO4), `Value`, `Er` (error) |
| `C_all_tpm_sum_metaG/T.txt` | `date`, then one column per gene, values in TPM |
| `D_transcript_data.txt` | `date`, then one column per sulfur transformation, for example `D_SO4→SO3` |
| `D_node.txt` | `name`, `x`, `y` for each sulfur species |
| `A_all_tpm_mean_metaG/T_MAGs.txt` | `date`, then one column per class, values in mean TPM |
| `B_gene_folder/<gene>_metaG/T.txt` | `date`, then one column per class, values in TPM for that gene |
| `A_SRB_MAGs_abundance_gtdb_metaG/T_rmgtdb.txt` | `date`, then one column per MAG (bin) |
| `B_SRB_type_gene_abundance.txt` | `gene`, `genes_num`, `DSR`, `DSR+SOX`, `rDSR+SOX`, `sum`, `date`, `date_num` |
| `B_GCA_latlon_habitat_raw_sel_reductive_dsr_sox_group.txt` | `lat`, `lon`, `group` (habitat) |

## Requirements

R (with the packages `ggplot2`, `dplyr`, `tidyr`, `tidyverse`, `readr`, `stringr`, `patchwork`, `scatterpie` and `maps`) and Python 3 (with `pandas`, `numpy`, `scipy` and `matplotlib`). Versions used: R [version], Python [version]. Package versions are listed in `sessionInfo.txt` and `requirements.txt`.

## Usage

1. Clone the repository.
   ```
   git clone https://github.com/oldmaguaq/paddy-soil.git
   ```
2. Set the R working directory to the folder that contains `Fig 1` to `Fig 4`.
3. Run the Python helpers that prepare intermediate tables.
   ```
   cd "Fig 1" && python D_plot_files.py && cd ..
   cd "Fig 2" && python B_prepare_sankey_data.py && cd ..
   ```
   The XES fitting is run separately.
   ```
   cd "Fig 1"
   python B_XES_LCF_merged.py --input "B_peak-area-normalized XES spectra.txt" --output results.csv
   ```
   Options are described at the top of the script.
4. Run the panel blocks in each `Fig N.R` one at a time. Every block starts with `setwd('./Fig N')`, so each block must be run from the folder that contains the `Fig N` directories. Plots are written as PDF or PNG into the figure folder.

## License

Code is released under the [MIT] License and data under [CC BY 4.0].

## Contact

Lian Wenhui, lianwh5@mail.sysu.edu.cn
