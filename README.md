# Canopy diversity and height growth performance in managed forests

R code for:

> de Lame, H.; Dupuis, C.; Favaro, A.; de Haulleville, T.; Plumacker, A.; Pollet, T.; Rousseau, Z.; Vander Linden, A.; Messier, C.; Bastin, J.-F. Canopy Height Time Series Show Opposite Diversity–Growth Associations Between Broadleaves and Conifers in Intensively Managed Forests. *Remote Sensing* (accepted, December 2026).

The script refits the main models of the paper from the public plot-level dataset (59,843 forest plots, Ardenne, Belgium) and writes the corresponding figures and tables.

## How to run

1. Download `DPR_minimal_dataset.csv` (version 2) from Zenodo: https://doi.org/10.5281/zenodo.25151671
2. Place it in the `data/` folder.
3. Open R in this folder and run:

```r
install.packages(c("dplyr", "tidyr", "ggplot2", "patchwork", "scales", "fixest"))
source("diversity_growth_analysis.R")
```

Results are written to `output/`. At the end, the script compares its estimates with the published values.

## What it reproduces

| Result | Output file |
|---|---|
| Table 2, Table S1 (sample) | `table_2.csv`, `table_S1.csv` |
| Table S7 (share-adjusted models) | `table_S7.csv` |
| Figure 3 (region-wide slopes, base and share-adjusted) | `figure_3`, `region_wide_slopes.csv` |
| Figure 4, Figure S1 (growth performance by diversity class) | `figure_4`, `figure_S1`, with class means |
| Figure 6, Figure S2 (water balance quintiles) | `figure_6`, `figure_S2`, with quintile slopes |
| Table S5, in part (joint model, models by conifer species), and piecewise Gini slopes | `additional_models.csv` |

The dataset is rounded, so a few plots change Gini class in Figure 4b; class means differ by less than 0.1 cm/yr from the published figure.

## What it does not reproduce

Figures 1, 2 and 5, Tables S3, S4 and S6, and the other checks of Table S5 rely on data that cannot be shared here (plot locations, canopy height and lidar data, confidential inventory data). The harmonization of the canopy height time series and the reference trajectories are described in de Lame et al. (2026, https://doi.org/10.1016/j.jag.2026.105570), with code at https://github.com/Hdkam/CHM-growth-dynamics.

## Versions

Results of the paper were obtained with R 4.5.3, fixest 0.14.2, dplyr 1.2.0, tidyr 1.3.2, ggplot2 4.0.2, patchwork 1.3.2 and scales 1.4.0. The script was adapted from the analysis scripts with the assistance of Claude (Anthropic).

## Licence

Code: MIT (see `LICENSE`). Dataset: CC BY 4.0. Please cite the article when using either.

Contact: Hugo de Lame, hdelame@student.uliege.be
