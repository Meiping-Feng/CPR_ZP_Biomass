# CPR Zooplankton Biomass Analysis

Code accompanying the manuscript:

> **Feng, M. et al.** *Warming seas drive summer declines in zooplankton biomass across the North Atlantic*
> *Submitted.*

---

## Overview

This repository reproduces all statistical analyses, figures (main + supplementary)
and tables in the manuscript. The pipeline runs in two stages:

| Stage | Script | Purpose | Inputs | Outputs |
|------|--------|---------|--------|---------|
| 1 | `scripts/01_preprocess.Rmd` | Convert raw CPR abundance records → analysis-ready monthly polygon means | `data/raw/*` (restricted) | `data/processed/base_monthly.csv`, `data/processed/polygon_centroids_temporal_confidence.csv` |
| 2 | `scripts/02_analysis.Rmd` | Trend tests (MK, RLM), phenology metrics, all manuscript figures | `data/processed/*`, `data/raw/CPRStdAreasCrudeRes.*` | `output/figures/*`, `output/tables/*` |

Stage 1 requires restricted CPR data (see `data/raw/DATA_AVAILABILITY.md`).
**Stage 2 alone reproduces every manuscript figure and table** using the
supplied `data/processed/base_monthly.csv`.

---

## Repository structure

```
.
├── R/
│   └── functions.R              # all analysis helper functions
├── scripts/
│   ├── 01_preprocess.Rmd        # Stage 1 (needs restricted raw data)
│   └── 02_analysis.Rmd          # Stage 2 (runs from processed data alone)
├── data/
│   ├── raw/                     # restricted CPR + public shapefile
│   │   ├── DATA_AVAILABILITY.md
│   │   └── CPRStdAreasCrudeRes.{shp,shx,dbf,prj}   # public polygon grid
│   └── processed/
│       ├── base_monthly.csv     # supplied for reproduction
│       └── polygon_centroids_temporal_confidence.csv
├── output/
│   ├── figures/                 # generated PDF/PNG figures
│   └── tables/                  # generated CSV tables
├── docs/
│   └── renv_instructions.md
├── run_all.R                    # master pipeline driver
├── renv.lock                    # pinned package versions
├── DESCRIPTION                  # R package metadata
├── CITATION.cff
├── LICENSE
└── README.md
```

---

## Quick start (reproduce figures only)

```r
# 1. Clone repo and open the project in RStudio (uses the project root via `here`)
# 2. Restore the pinned R environment
install.packages("renv")
renv::restore()

# 3. Run the pipeline (Stage 1 auto-skipped if raw data absent)
source("run_all.R")
```

All figures appear under `output/figures/` and tables under `output/tables/`.

### Run stages individually

```r
# Stage 2 only (most users)
rmarkdown::render("scripts/02_analysis.Rmd", output_dir = "docs")

# Stage 1 only (requires restricted raw data)
rmarkdown::render("scripts/01_preprocess.Rmd", output_dir = "docs")
```

---

## Requirements

- **R ≥ 4.2**
- System libraries for `{sf}` / `{terra}`: GDAL ≥ 3.2, PROJ ≥ 7.2, GEOS ≥ 3.9
  (see <https://r-spatial.github.io/sf/#installing>)
- All R package versions are pinned in `renv.lock`. See
  [`docs/renv_instructions.md`](docs/renv_instructions.md).

---

## Data availability

CPR zooplankton abundance data and spatial polygon shapefiles: publicly available under the following DOIs: https://doi.org/10.17031/67cebeb103d3a, https://doi.org/10.17031/6846d74f3808c, and https://doi.org/10.17031/6853bcb84df2f.
Sea surface temperature (SST): obtained from the Ocean ReAnalysis System 5 (ORAS5, ECMWF), available from https://cds.climate.copernicus.eu/datasets/reanalysis-oras5.
Carbon mass conversion data: provided in Supplementary Table S3; primary source dataset available at https://doi.org/10.17031/6733204cc545e.1.
Processed monthly biomass (base_monthly.csv): supplied with this repository to allow full figure reproduction.

---

## Statistical methods (overview)

| Test | Use | Package |
|------|-----|---------|
| Mann–Kendall (with Sen's slope) | Monotonic trends in annual / monthly time series | `Kendall`, `trend` |
| Modified Chelton method | Autocorrelation-corrected Pearson correlation | custom (`mod_glover_chelton`) |
| Robust linear regression | Decadal slope estimates resistant to outliers | `MASS::rlm` |
| Wilcoxon rank-sum | Coldest- vs warmest-decade biomass differences | base R |
| Benjamini–Hochberg FDR | Multiple-testing correction across polygons | `p.adjust` |
| Cumulative Percentile of Biomass (CPB25/50/75) | Phenology metrics (timing, duration, COG) | custom (`calculate_cpb`) |

Full details in the manuscript Methods section.

---

## Citation

If you use this code, please cite the manuscript (citation will be updated upon publication):

```
Feng, M., et al. (in review). Warming seas drive summer declines in zooplankton biomass across the North Atlantic.
```

A machine-readable citation is provided in [`CITATION.cff`](CITATION.cff).

---

## License

Code is released under [CC BY 4.0](LICENSE). The CPR data are governed by
separate terms; see `data/raw/DATA_AVAILABILITY.md`.

---

## Contact

Meiping Feng · fmeiping@126.com · Shanghai Ocean University, Shanghai 201306, China
