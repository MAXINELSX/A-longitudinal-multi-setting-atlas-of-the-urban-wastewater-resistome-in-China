# Extended Data Fig. 3

Run the complete figure from the repository root with R and the files in this directory. The script reads its inputs relative to its own location. It does not require a separate data download.

## Reproduce the figure

Use an R installation with Cairo support. Install the required packages once in R. The optional package `ragg` was used to render the reference PNG.

```r
install.packages(c("lme4", "scales", "ragg"))
```

From the repository root, run the following command in a terminal.

```sh
Rscript --vanilla figuree3/plot_ED3.R
```

The script writes `ED3_caption_mixed_R2.pdf` and `ED3_caption_mixed_R2.png` in this directory, replacing any existing copies. It uses the standard R PNG device if `ragg` is unavailable. Text rendering may vary with the local fonts and graphics device.

## Inputs

| File | Contents |
| --- | --- |
| `input/sample_abundance.tsv.gz` | 2,614 samples from 130 physical sites in 12 cities. Five metadata columns precede 94 abundance columns. Keep the file compressed. |
| `input/subtypes.tsv` | The family and row order for each of the 94 subtypes. |
| `input/site_order.txt` | The 130 unique site identifiers in the input order used before clustering. |
| `input/family_pseudocount.tsv` | One pseudocount per family for the model response. |

## Checks

The script validates sample, site and subtype counts before fitting the models. The left bars show the change in marginal R² after dropping setting or city from the full model. Negative changes are displayed as zero. The five panels share the same input table.

The reference outputs were reproduced on Windows using R 4.6.0 with lme4 2.0.1, scales 1.4.0 and ragg 1.5.2.
