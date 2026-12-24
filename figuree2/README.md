# Extended Data Fig. 2

Family-level abundance and subtype richness across four wastewater settings.

## Input

Keep `Extended_Fig2_minimal_data.csv` beside the R script. The table contains 13,070 rows covering five families in 2,614 samples. Each row provides the sample identifier, setting, family, log-transformed abundance and subtype richness.

## Reproduce the figure

Use R with Cairo support and the packages `ggplot2` and `patchwork`. Run this command from the repository root.

```sh
Rscript --vanilla figuree2/redraw_Extended_Fig2.R
```

The script writes `Extended_Fig2_reconstructed.pdf` and `Extended_Fig2_reconstructed.png` in this directory. Running the script again replaces both outputs.
