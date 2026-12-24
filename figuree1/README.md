# Extended Data Fig. 1

From this directory, run the two plotting scripts with R and ggplot2.

~~~sh
Rscript plot_region_ARG.R
Rscript plot_country_ARG_n_ge_10.R
~~~

Panel **a** uses the 5,010 rows of `region_ARG.tsv`. Each row has a group,
a total abundance in copies per cell and a horizontal offset from the original
plot. The offset preserves the original jitter. `region_ARG_labels.tsv` supplies
the group order, sample sizes and published compact letters from the
Benjamini–Hochberg-adjusted Dunn comparisons. The script calculates each mean
from all observations and keeps all values in the density and boxplot summaries.
It writes `region_ARG.pdf` and `region_ARG.png`.

Panel **b** retains the original `country_ARG_n_ge_10.txt` table and country
plot script. The table contains the 58 reference groups with at least ten
samples each and the study cohort. It supplies group sizes, means and SEMs.
The script writes `country_ARG_n_ge_10.pdf` and `country_ARG_n_ge_10.png`.

Optionally run `python assemble_ED1.py` with Python 3 and pypdf 6 to compose
the two vector PDFs into `Extended_Data_Fig1_ab.pdf`. Placement uses the
original plot dimensions. Text metrics may differ slightly across systems.
