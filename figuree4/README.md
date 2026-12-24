# Extended Data Fig. 4

ARG association networks across four wastewater settings.

## Reproduce the plots

Use R with Cairo support. The script uses the saved plotting data and network layouts in `inputdata.rds`. Keep the file beside `plot.R` and run this command from the repository root.

```sh
Rscript --vanilla figuree4/plot.R
```

## Figure files

- `Extended_Data_Fig4_manuscript.png` is the manuscript artwork with final layout edits.
- `ARG_networks.pdf` is the direct R output. Running the script replaces this PDF and leaves the manuscript PNG unchanged.

The script redraws the four networks from saved coordinates and edges. Network estimation is outside the scope of this plotting script.
