# Extended Data Fig. 5

Run `Rscript plot_abcd.R` to draw panels a–d with base R. The script writes
`city_figure_abcd.pdf` and `city_figure_abcd.png`. It uses the existing
`figure_counts.tsv` without changing its rows or city codes.

- **a** uses the 32 recorded city pairs. Each numerator is the reported count,
  and the denominator is the sum of the four setting columns. A dash means
  the pair is absent from the table.
- **b** displays 132 counts. The rings use the four setting totals on the
  diagonal of the wastewater matrix in panel c.
- **c, d** use 78 and 66 lower-triangle entries including the diagonals.
  Off-diagonal counts are shared totals. The upper triangle displays
  Jaccard similarity, calculated as the shared count divided by the sum
  of the two city totals minus the shared count.

The comparison that previously occupied panel e is now in main Fig. 4e.
