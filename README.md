# CPR Zooplankton Biomass Analysis

[![License CC BY 40](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

Code accompanying the manuscript:

> **Feng, M. et al.** *Warming seas drive summer declines in zooplankton biomass across the North Atlantic*
> *(submitted)*

---

## Overview

This repository reproduces all statistical analyses, figures (main + supplementary), and tables in the manuscript. The pipeline runs in two stages:

| Stage | Script | Purpose | Inputs | Outputs |
| --- | --- | --- | --- | --- |
| 1   | `scripts/01_preprocess.Rmd` | Convert raw CPR abundance records → analysis-ready monthly polygon means | `data/raw/*` (restricted) | `data/processed/base_monthly.csv`, `data/processed/polygon_centroids_temporal_confidence.csv` |
| 2   | `scripts/02_analysis.Rmd` | Trend tests (MK, RLM), phenology metrics, all manuscript figures | `data/processed/*`, `data/raw/CPRStdAreasCrudeRes.*` | `output/figures/*`, `output/tables/*` |

Stage 1 requires restricted CPR abundance data (see **Data availability** below).  
**Stage 2 alone reproduces every manuscript figure and table** using the supplied `data/processed/base_monthly.csv`.

---

## Repository structure

```
.
├── R/
│   └── functions.R                          # all analysis helper functions
├── scripts/
│   ├── 01_preprocess.Rmd                    # Stage 1 (requires restricted raw data)
│   └── 02_analysis.Rmd                      # Stage 2 (runs from processed data)
├── data/
│   ├── raw/
│   │   └── CPRStdAreasCrudeRes.{shp,shx,dbf,prj}   # CPR standard area polygon grid
│   └── processed/
│       ├── base_monthly.csv                 # supplied for reproduction
│       └── polygon_centroids_temporal_confidence.csv
├── output/
│   ├── figures/                             # generated figures
│   └── tables/                             # generated tables
├── docs/
│   └── renv_instructions.md
├── run_all.R                                # master pipeline driver
├── renv.lock                               # pinned package versions
├── DESCRIPTION                             # R package metadata
├── LICENSE
└── README.md
```

---

## Quick start

```r
# 1. Clone repo and open in RStudio (project root managed via `here`)
# 2. Restore pinned R environment
install.packages("renv")
renv::restore()

# 3. Render Stage 2 to reproduce all figures and tables
rmarkdown::render("scripts/02_analysis.Rmd", output_dir = "docs")

# Stage 1 (optional; requires restricted raw CPR data)
rmarkdown::render("scripts/01_preprocess.Rmd", output_dir = "docs")
```

All figures appear under `output/figures/` and tables under `output/tables/`.

---

## Requirements

- **R ≥ 4.2**
- System libraries for `{sf}`: GDAL ≥ 3.2, PROJ ≥ 7.2, GEOS ≥ 3.9  
  (see <https://r-spatial.github.io/sf/#installing>)
- All R package versions are pinned in `renv.lock`. See [`docs/renv_instructions.md`](docs/renv_instructions.md).

---

## Data availability

- **CPR zooplankton abundance data**: publicly available at <https://doi.org/10.17031/67cebeb103d3a>, <https://doi.org/10.17031/6846d74f3808c>, and <https://doi.org/10.17031/6853bcb84df2f>.
- **CPR standard area polygon grid** (`CPRStdAreasCrudeRes.*`): included in `data/raw/` in this repository.
- **Sea surface temperature (SST)**: ORAS5 reanalysis product (ECMWF), available from <https://cds.climate.copernicus.eu/datasets/reanalysis-oras5>.
- **Carbon mass conversion data**: provided in Supplementary Table S3; primary source dataset available at <https://doi.org/10.17031/6733204cc545e.1>.
- **Processed monthly biomass** (`base_monthly.csv`): supplied with this repository to allow full figure reproduction without restricted data access.

---

## Statistical methods (overview)

| Test | Use | Package |
| --- | --- | --- |
| Mann–Kendall (with Sen's slope) | Monotonic trends in annual / monthly time series | `Kendall`, `trend` |
| Modified Chelton method | Autocorrelation-corrected Pearson correlation | custom (`mod_glover_chelton`) |
| Robust linear regression | Decadal slope estimates resistant to outliers | `MASS::rlm` |
| Wilcoxon rank-sum | Coldest- vs warmest-decade biomass differences | base R |
| Benjamini–Hochberg FDR | Multiple-testing correction across polygons | `p.adjust` |
| Cumulative Percentile of Biomass (CPB25/50/75) | Phenology metrics (timing, duration, COG) | custom (`calculate_cpb`) |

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
