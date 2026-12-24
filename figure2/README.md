# Figure 2 | Urban wastewater resistomes, panels a–g

This folder redraws the revised seven-panel plate directly from the ten CSV files in `input/`. The scripts use the packages distributed with R. They do not download data or read a PDF, spreadsheet or pre-rendered panel. Tested with R 4.6.0 on Windows.

## Run

From the directory containing `figure2/`, run one of these commands.

```sh
Rscript --vanilla figure2/Plot_Fig2.R
Rscript --vanilla figure2/Plot_Fig2.R --panels
Rscript --vanilla figure2/Plot_Fig2.R --full-range
Rscript --vanilla figure2/Plot_Fig2.R --png
Rscript --vanilla figure2/Plot_Fig2.R --vertical-f
Rscript --vanilla figure2/d/plot.R
```

The default output is `figure2/Fig2a-g.pdf`. Panel e occupies the upper right, with a four-row ARG class key immediately below. Panel f is horizontal in the lower left. The alternative `--vertical-f` option writes `Fig2a-g_vertical_f.pdf`. Both versions use the same values. The `--panels` option also writes individual PDFs to folders a through g. The `--png` option adds 420-dpi previews. The individual scripts use the same validated input set as the full plate. Keep all folders together. In RStudio, open `Plot_Fig2.R` and choose Source. The plate measures approximately 196 × 195 mm. Its left panels retain their original dimensions. Each time-series plot in g measures about 31.8 × 17.8 mm, with an aspect ratio of 1.79. Minor font and point-position differences from the manually arranged plate are possible.

Panel c retains the manuscript display range of 0–10 copies per cell. Two values are outside the viewing window, 12.2163 in hospital wastewater and 10.8553 in wet-market wastewater. All 2,614 observations enter the means, box plots and densities. Use `--full-range` to show all points in `Fig2a-g_full_range.pdf`.

## Inputs

| Panel | Path relative to input/ | Rows | Content |
|---|---|---:|---|
| a | a/input.csv | 46 | City and setting means by ARG class in copies per cell. Missing combinations have no bars. |
| b | b/input.csv, b/labels.csv | 2,614 + 4 | Per-sample richness and setting summaries |
| c | c/input.csv, c/labels.csv | 2,614 + 4 | Per-sample abundance in copies per cell and setting summaries |
| d | d/Fig2d.csv | 10,584 | Setting, class, subtype, prevalence in percent, mean abundance in copies per cell, label and label order |
| e | e/Fig2e.csv, e/Fig2e_tree.csv | 639 + 92 | Core membership by setting, class order, abundance and tree drawing coordinates |
| f | f/Fig2f.csv | 36 | Detected and total sample counts for nine marker groups across four settings |
| g | g/Fig2g.csv | 504 | Nine subtypes by four settings by 14 calendar months, with sample counts and monthly mean abundance |

Sample counts are 411 for hospitals, 1,349 for WWTPs, 416 for communities and 438 for wet markets. Panel g repeats the same sample base across genes. Each gene accounts for 2,614 samples over all settings and months. Never sum the sample count across the nine genes.

## Plot definitions and checks

- Panels b and c recompute the means, verify sample counts and import the group letters from the original labels files. They do not repeat the hypothesis tests. Each box spans the first to third quartiles with the median marked. Whiskers extend to observed values within 1.5 interquartile ranges. Point offsets are deterministic.
- In d, a subtype is core within a setting if prevalence is at least 70% and mean abundance is at least 10⁻⁵ copies per cell. Zeros are displayed at 1.801 × 10⁻⁹ only for the logarithmic plot. Each setting has eight italic annotations. A blank label leaves the observation in the plot.
- The script cross-checks the subtype and class pairs in d against every membership column in e. The four settings contain 565, 517, 544 and 434 core subtypes in that order, including 397 common to all four. The outer arc height scales with the mean log10 abundance by class. The tree uses the supplied coordinates. OPA denotes other peptide antibiotics. The legend for e lists all 23 classes under the circular plot.
- In f, the bubble radius is a constant plus a multiple of the square root of the observed fraction. Labels show one decimal place. A positive fraction that would round to zero is displayed as <0.1. The colour scale spans zero to one. The marker-group fractions and individual subtype means in g measure different quantities.
- Panel g shows monthly means from November 2024 through December 2025. Its CSV stores copies per cell. The plotted numbers are the original means multiplied by 1,000. One axis unit corresponds to 10⁻³ copies per cell. The three plots in each row share an axis. The shared time labels appear on the bottom row. Shading extends to the baseline. The lines interpolate observed monthly means for display. OXA-48 uses shape-preserving cubic Hermite interpolation. The other eight use FMM cubic splines with negative interpolated portions clipped at zero. The script checks that each line passes through all 14 supplied means. No inferential model is fitted.

## Matching panel f to panel g

Each position in f refers to a marker group. The corresponding position in g shows a representative subtype of that group. Follow f from left to right and g in row order. The f values are fractions of samples with the marker group. The g values are mean abundances of the indicated subtype.

| Row in g | Positions in f | Marker groups in f | Representative subtypes in g | Shared y-axis in 10⁻³ copies per cell |
|---|---|---|---|---|
| 1 | 1–3 | VIM, KPC, NDM | VIM-1, KPC-2, NDM-1 | 0–8 |
| 2 | 4–6 | IMP, OXA-48, mcr | IMP-1, OXA-48, mcr-3.1 | 0–4 |
| 3 | 7–9 | tet(X), van, Linezolid | tet(X3), vanYM, optrA | 0–50 |

Each panel contains 14 monthly values for each of four settings. The input contains 504 rows and 36 complete series. The display order is defined once in `R/common.R`.

## Version and provenance

The original [Figure 2 directory](https://github.com/MAXINELSX/A-longitudinal-multi-setting-atlas-of-the-urban-wastewater-resistome-in-China/tree/0c9a9f8ffb78dbbca60a25d0edaa42c21d8d0d20/figure2) used panels a–h. The MIT license is included. The table shows how the panel letters changed.

| Revised | Original | Changes |
|---|---|---|
| a, b, c | a, b, c | Original CSVs and supplied letter groups |
| d | e | Same numeric data, 32 selected labels and italic type |
| e | f | Same membership and tree tables, reordered setting rows |
| f | g | Same fractions, horizontal display and italic bla subscript labels |
| g | h | Nine subtypes in a 3 × 3 layout, with NDM-1 replacing NDM-10, plus OXA-48 |

The former international comparison is shown in Extended Data Fig. 1a. The revised monthly input comes from the study’s updated aggregate table `Fig2_12_OXA48_monthly.csv`. It has standardised column and setting names. Six of the seven retained subtypes have the same monthly means as the repository within 10⁻¹² copies per cell. For optrA, the updated table has revised counts and means in ten setting-month combinations. The aggregate inputs are sufficient for plotting. Raw sample workbooks are not required or included.
