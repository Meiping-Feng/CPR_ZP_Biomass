# CPR Zooplankton Biomass Analysis

[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

Code accompanying the manuscript:

> **Feng, M. et al.** *Warming seas drive summer declines in zooplankton biomass across the North Atlantic*
> *(submitted)*

---

## Overview

This repository reproduces all statistical analyses, figures (main text + Supplementary Information), and tables in the manuscript. The pipeline has two stages:

| Stage | Script              | Status                 | Purpose                                                                                               |
|:-----:| ------------------- | ---------------------- | ----------------------------------------------------------------------------------------------------- |
| 1     | `01_preprocess.Rmd` | Reference only         | Convert raw CPR abundance records → analysis-ready monthly polygon biomass means                      |
| 2     | `02_analysis.Rmd`   | **Fully reproducible** | All figures and tables in main text and SI (except Fig. 5, a conceptual schematic prepared outside R) |

> **Reproducibility note.** Stage 1 documents the preprocessing pipeline for transparency and **could be re-executed** after downloading the raw CPR abundance, SST, and carbon-mass conversion factor inputs (see *Data availability*), producing the two processed files required by Stage 2: `base_monthly.csv` and `polygon_centroids_temporal_confidence.csv`. **Stage 2 alone reproduces all manuscript figures (except Fig. 5, a conceptual schematic prepared outside R) and tables in the main text and SI** using these two supplied files: `data/processed/base_monthly.csv` (monthly biomass by polygon) and `data/processed/polygon_centroids_temporal_confidence.csv` (polygon temporal confidence classification).

---

## Repository structure

```
.
├── functions.R                                # all analysis helper functions
├── 01_preprocess.Rmd                          # Stage 1 — reference only
├── 02_analysis.Rmd                            # Stage 2 — runs from processed data
├── data/
│   ├── raw/
│   │   └── CPRStdAreasCrudeRes.{shp,shx,dbf}       # CPR standard-area polygon grid (CRS set in code)
│   └── processed/
│       ├── base_monthly.csv                   # supplied for full Stage-2 reproduction
│       └── polygon_centroids_temporal_confidence.csv
├── LICENSE
└── README.md
```

Figures and tables are written to `output/figures/` and `output/tables/` when Stage 2 is rendered; these directories are created automatically.

---

## Quick start

```r
# 1. Clone the repository and open the project in RStudio
#    (paths are resolved with the `here` package)

# 2. Install required packages (see "Requirements" below)

# 3. Render Stage 2 to reproduce every manuscript figure and table
rmarkdown::render("02_analysis.Rmd")
```

Rendering Stage 2 on a standard laptop takes a few minutes; all outputs appear under `output/figures/` and `output/tables/`.

---

## Requirements

- **R ≥ 4.2**
- **System libraries for `{sf}` and `{terra}`:** GDAL ≥ 3.2, PROJ ≥ 7.2, GEOS ≥ 3.9
  (installation guidance: <https://r-spatial.github.io/sf/#installing>)

### R packages

Install once before first run:

```r
install.packages(c(
  # Core
  "here", "tidyverse", "data.table",
  # Spatial
  "sf", "terra", "maps", "ggspatial", "rnaturalearthdata",
  # Statistics
  "Kendall", "trend", "MASS", "mgcv", "broom",
  # I/O
  "readxl", "writexl", "openxlsx", "readr",
  # Plotting / reporting
  "ggplot2", "patchwork", "cowplot", "gridExtra", "scales",
  "viridis", "RColorBrewer", "kableExtra",
  # Rendering
  "rmarkdown", "knitr"
))
```

`{tidyverse}` covers `dplyr`, `tidyr`, `purrr`, `stringr`, and `ggplot2`; they are listed individually inside the scripts for clarity but only `tidyverse` needs to be installed.

### Session info

The session under which the analyses were last verified is captured by adding the following chunk at the end of `02_analysis.Rmd` (already included):

```r
sessionInfo()
```

A reference `sessionInfo()` output is included at the end of the rendered Stage-2 HTML report.

---

## Data availability

- **CPR zooplankton abundance data**: <https://doi.org/10.17031/67cebeb103d3a>, <https://doi.org/10.17031/6846d74f3808c>, <https://doi.org/10.17031/6853bcb84df2f>.
- **CPR standard area polygon grid** (`CPRStdAreasCrudeRes.*`): included in `data/raw/`. The `.prj` file is not distributed; the CRS is assigned explicitly in code as `EPSG:4326` (WGS84) via `st_crs(data) <- 4326`. A "no .prj file found" warning from `sf::st_read()` is expected and can be safely ignored.
- **Sea surface temperature (SST)**: ORAS5 reanalysis (ECMWF), <https://cds.climate.copernicus.eu/datasets/reanalysis-oras5>.
- **Carbon-mass conversion data**: provided in Supplementary Table S3; primary source dataset at <https://doi.org/10.17031/6733204cc545e.1>.
- **Processed files** (`base_monthly.csv`, `polygon_centroids_temporal_confidence.csv`): supplied with this repository to allow full Stage-2 reproduction without restricted-data access.

---

## Statistical methods (overview)

| Test                                           | Use                                              | Package                       |
| ---------------------------------------------- | ------------------------------------------------ | ----------------------------- |
| Mann–Kendall (with Sen's slope)                | Monotonic trends in annual / monthly time series | `Kendall`, `trend`            |
| Modified Chelton method                        | Autocorrelation-corrected Pearson correlation    | custom (`mod_glover_chelton`) |
| Robust linear regression                       | Decadal slope estimates resistant to outliers    | `MASS::rlm`                   |
| Wilcoxon rank-sum                              | Coldest- vs warmest-decade biomass differences   | base R                        |
| Benjamini–Hochberg FDR                         | Multiple-testing correction across polygons      | `p.adjust`                    |
| Cumulative Percentile of Biomass (CPB25/50/75) | Phenology metrics (timing, duration, COG)        | custom (`calculate_cpb`)      |

Full details in the manuscript Methods section.

---

## Citation

Citation will be updated upon publication. If referencing this repository before publication, please contact the corresponding author.

---

## License

Code is released under [CC BY 4.0](LICENSE).

---

## Contact

Meiping Feng · fmeiping@126.com · Shanghai Ocean University, Shanghai 201306, China
