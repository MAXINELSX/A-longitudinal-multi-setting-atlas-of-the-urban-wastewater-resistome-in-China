# A longitudinal multi-setting atlas of the urban wastewater resistome in China

## Overview

The study tracked antibiotic resistance genes (ARGs) in **2,614 wastewater metagenomes** from **130 sites in 12 Chinese cities**. Sampling spanned 14 months, from November 2024 to December 2025, and covered hospitals, communities, wet markets and wastewater treatment plant (WWTP) influent.

This repository accompanies the manuscript. It includes the figures, the R scripts and tables used to redraw them, results from the hospital mixed-effects models, and the Python code for the Tier I analyses. The manuscript and Supplementary Information describe the study design, methods and interpretation.

[Browse figures](#repository-contents) · [Redraw figures](#running-the-analyses) · [View result tables](#public-result-files) · [Check data availability](#data-availability)

## Repository contents

### Analysis and plotting scripts

Select a figure number to open its folder, which contains the plotting data and scripts.

| Figure | Topic | View | R scripts |
| --- | --- | --- | --- |
| [Fig. 1](figure1/) | Sampling design and resistome diversity | [a](figure1/Fig1a_manuscript.png) · [b–c](figure1/Fig1bc.pdf) · [d](figure1/Fig1d_rarefaction_300perm_SD.pdf) · [e](figure1/Fig1e_PCoA.pdf) | [b–c](figure1/plot_Fig1bc.R) · [d](figure1/plot_Fig1d_300perm_SD.R) · [e](figure1/plot_Fig1e.R) |
| [Fig. 2](figure2/) | ARG abundance and prevalence | [a–h](figure2/Fig2a-h.pdf) | [Combined figure](figure2/Plot_Fig2.R) |
| [Fig. 3](figure3/) | Predicted genetic contexts and bacterial hosts | [a–e](figure3/figures/) · [f](figure3/Fig3f_iTOL_manuscript.png) | [a–e](figure3/plot_Fig3a_e.R) |
| [Fig. 4](figure4/) | Genomic comparisons between wastewater and clinical samples | [a–e](figure4/figures/Fig4_abcde.pdf) | [a–e](figure4/plot_Fig4.R) |
| [Fig. 5](figure5/) | Candidate surveillance targets across settings, cities and months | [a–g](figure5/figures/Fig5.pdf) | [a–g](figure5/plot_Fig5.R) |
| [Fig. 6](figure6/) | Associations with medication use and urban characteristics | [a–h](figure6/Figure6_replot.pdf) | [a–h](figure6/plot_Figure6.R) |

| Additional figures | Folders |
| --- | --- |
| Supplementary figures | [S1](figureS1/) · [S2](figureS2/) · [S3](figureS3/) · [S4](figureS4/) · [S5](figureS5/) · [S6](figureS6/) · [S7](figureS7/) · [S8](figureS8/) · [S9](figureS9/) · [S10](figureS10/) · [S11](figureS11/) · [S12](figureS12/) · [S13](figureS13/) · [S14](figureS14/) |
| Extended Data figures | [1](figuree1/) · [2](figuree2/) · [3](figuree3/) · [4](figuree4/) · [5](figuree5/) |

### Public result files

The three Fig. 3 tables in the repository root summarise the underlying observations. The R script reads separate [plotting inputs](figure3/input/).

| Result | File | Contents |
| --- | --- | --- |
| Fig. 3b | [Fig3b.txt](Fig3b.txt) | Pooled fractions by ARG type, predicted genetic compartment and wastewater setting |
| Fig. 3c | [Fig3c.txt](Fig3c.txt) | Sample counts and descriptive statistics for mobile-associated ARG fractions |
| Fig. 3d | [Fig3d_species_burden_summary.tsv](Fig3d_species_burden_summary.tsv) | Mean, median and maximum ARG burden by species and setting |
| Hospital models | [Part 1](Supplementary_Table_ALL_LMM_results_part1of2.xlsx) · [Part 2](Supplementary_Table_ALL_LMM_results_part2of2.xlsx) | Complete hospital linear mixed-effects model results, split across two workbooks |

Read **both workbooks** for the full set of coefficients, confidence intervals, nominal and Benjamini–Hochberg-adjusted *P* values, model status and diagnostic codes. Supplementary Data S7-5 lists the subset of associations shown in Fig. 6g,h.

## Running the analyses

[run_all.R](run_all.R) redraws the main, Extended Data and supplementary figures from the supplied plotting inputs. It runs 34 R scripts in sequence. The Python analyses are separate.

### Software requirements

For the full figure set, install the following packages in R.

```r
install.packages(c(
  "ape", "cowplot", "data.table", "dplyr", "ggplot2", "ggrepel",
  "lme4", "patchwork", "png", "qpdf", "ragg", "readr", "rsvg",
  "scales", "systemfonts"
))
```

Several scripts use Cairo for PDF output. [Supplementary Fig. S11](figureS11/S11_abcde.R) checks for the Arial font.

### Redraw the figures

Keep the repository folders together and run the following command from the repository root. The scripts write to their respective figure folders and **can overwrite existing plots**. R may also create `Rplots.pdf` in the working directory.

```sh
Rscript run_all.R
```

To redraw only Fig. 1b,c, run the individual script from the same directory.

```sh
Rscript figure1/plot_Fig1bc.R
```

The script reads [Fig1bc_minimal.csv](figure1/Fig1bc_minimal.csv) and writes [Fig1bc.pdf](figure1/Fig1bc.pdf). In an interactive R session, `source("figure1/plot_Fig1bc.R")` produces the same panels.

### Other figure workflows

- **Extended Data Fig. 4**. [Plotting script](figuree4/plot.R) and [saved network layouts](figuree4/inputdata.rds) redraw the four networks. The [manuscript image](figuree4/Extended_Data_Fig4_manuscript.png) includes additional layout edits.
- **Extended Data Fig. 5**. The [plotting script](figuree5/plot_abcde.R) uses [city-level counts](figuree5/figure_counts.tsv) for panels a–e. Panel e displays the previously calculated significance letters. The script does not repeat the bootstrap analysis. The [manuscript image](figuree5/Extended_Data_Fig5_manuscript.png) is supplied separately.
- [Fig. 1a](figure1/Fig1a_manuscript.png), [Fig. 3f](figure3/Fig3f_iTOL_manuscript.png) and [Supplementary Fig. S1](figureS1/FigS1_manuscript.png) are supplied as manuscript images. The batch script skips them. The [Fig. 3f iTOL folder](figure3/Fig3f_iTOL/) contains the tree and its annotations.
- **Fig. 2** has a [combined script](figure2/Plot_Fig2.R) and individual panel scripts in subfolders `a` through `h`. The batch script runs both versions.
- **Supplementary Figs. S3 and S10** are regenerated as multi-page PDFs. The PNG previews in [figureS3](figureS3/) and [figureS10](figureS10/) are supplied separately. The [alternative Top 9 version of Fig. S3](options/S3_Top9/) is outside the batch run.

## Reading the figure summaries

The study sample IDs in the plotting inputs use the same pseudonyms (WW0001–WW2614) across figures. City and site codes are retained for grouped analyses. External reference IDs are unchanged.

Both Fig. 3b and Fig. 3c report fractions on a 0–1 scale. Multiply by 100 to express them as percentages. The two panels use different denominators.

- **Fig. 3b** pools classified ARG annotations across all samples. Each annotation counts separately, including annotations on the same contig. `Display_ARG_type` gives the category used in the figure.
- **Fig. 3c** calculates the fraction within each sample. The numerator counts ARG annotations in predicted plasmid or phage contexts. The denominator counts all classified ARG annotations in that sample. The summary includes **2,607 samples** with defined fractions, including values of zero and one. Each sample contributes equally to the `All settings` row.
- **Fig. 3d** uses `site` for the wastewater setting. The fields `mean_burden`, `median_burden` and `max_burden` summarise ARG burden across metagenome-assembled genomes (MAGs) for each species and setting.

## Tier I sensitivity and internal consistency

The Python code accompanies Supplementary Methods S3-5 and S3-6. Supplementary Data S5-1 contains the original priority list. The sensitivity and consistency results appear in S5-2 through S5-6.

| Script | Corresponding material |
| --- | --- |
| [TierI_threshold_sensitivity.py](TierI_threshold_sensitivity.py) | Threshold sensitivity, Supplementary Data S5-2 and S5-3 |
| [TierI_prepare_inputs.py](TierI_prepare_inputs.py) | Input preparation and workbook reconciliation for Supplementary Methods S3-6 |
| [TierI_internal_consistency.py](TierI_internal_consistency.py) | Consistency of the original candidate panel, Supplementary Data S5-4 to S5-6 |
| [TierI_export_tables.py](TierI_export_tables.py) | CSV exports of saved results for Supplementary Data S5-2 to S5-6 |

### Supporting documentation

The Tier I scripts use Python 3.12 and the package versions in [requirements-tieri.txt](requirements-tieri.txt). [TIERI_VERSION.md](TIERI_VERSION.md) describes the code snapshot. The [checksum manifest](TIERI_SHA256SUMS.txt) applies to that snapshot only. The study's predefined set of clinically relevant host species is listed in [who_species.txt](who_species.txt).

## Data availability

The **figure folders** contain plotting tables, layout files and rendered figures. The [public result files](#public-result-files) include the Fig. 3 summaries and hospital model results. These files support figure reproduction. Repeating the full analysis from raw reads requires additional data.

The manuscript’s **Supplementary Data** include de-identified sample metadata, ARG abundance summaries, MAG annotations, wastewater–clinical comparison matrices and statistical results. Supplementary Data S1-3 lists accession numbers, available metadata and publication links for the public metagenomes reused in the study.

The repository excludes raw wastewater sequencing reads, clinical genome resources and detailed site metadata. Some inputs needed to refit the models and repeat the Tier I analyses also require separate access. **Data requests** are subject to the approvals and data-use conditions described in the manuscript’s Data Availability statement. During peer review, editors and reviewers may request access through the editorial office.

## Contact

For scientific questions or data-access requests, contact the corresponding authors at [tangsong@nieh.chinacdc.cn](mailto:tangsong@nieh.chinacdc.cn).

## License

The original source code is available under the [MIT License](LICENSE). Third-party software and datasets retain their respective licences and terms of use.
