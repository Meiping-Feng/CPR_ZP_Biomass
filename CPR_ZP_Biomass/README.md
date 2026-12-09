# CPR Zooplankton Biomass Analysis

[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

Code accompanying the manuscript:

> **Feng, M. et al.** *Warming seas drive declines in zooplankton biomass across the North Atlantic during the productive season*
> *(submitted)*

---

## Overview

The core of the analysis is `data/processed/base_monthly.csv` (monthly biomass and SST per CPR polygon) and the scripts that use it:

| Step | Script | Needs | Produces |
|:----:| ------ | ----- | -------- |
| 1 | `01_preprocess.Rmd` | raw CPR abundance, SST and carbon-mass inputs in `data/raw/` (for reference; see below) | `data/processed/base_monthly.csv`, `data/processed/polygon_confidence.csv`, `data/processed/sample_biomass_all.rds` (not distributed) |
| 2 | `02_analysis.Rmd` | `base_monthly.csv`, `polygon_confidence.csv` | Figs 1–5 and Supplementary Figs S1–S6; Mann-Kendall polygon counts (printed) |
| 3 | `03_si_tables.R` | as step 2, and `mld_oras5_polygon_year_month.csv` | Supplementary Tables S2, S3, S4 and Data S1 (`output/tables/TableS*_SI_formatted.csv`, `DataS1_Polygon_Timing.csv`, `DataS1_SST_WarmPeriod.csv`) |
| 4 | `04_figS7_stratification.R` | as step 3, and `mld_climatology_polygon_month.csv` | Supplementary Fig. S7 (ORAS5 MLD; de Boyer Montégut as a check, numbers printed) |
| 5 | `05_figS8_ospar_trends.R` | the sample-level table of step 1 (for reference; see below) | Supplementary Fig. S8 |

Shared constants and functions are in `functions.R`. Fig. 6 is a conceptual schematic prepared outside R. Supplementary Table S1 (carbon mass per taxon) is a spreadsheet and is not produced by code.

All files needed by steps 2–4 are supplied in `data/processed/`, so these steps reproduce all figures except Fig. S8 and all code-based Supplementary tables without the raw data. Steps 1 and 5 need the raw CPR inputs and the SST extracted at the CPR sample positions (not distributed) and are given for reference. The mixed layer depth (MLD) files were prepared in the same way as SST: ORAS5 monthly MLD at the position of each CPR sample, averaged per polygon, year and month (`mld_oras5_polygon_year_month.csv`; all years, so that Fig. S7 uses the whole record), and the de Boyer Montégut (2023) climatology at the same samples, averaged per polygon and month (`mld_climatology_polygon_month.csv`).

> **Polygon sets.** High-confidence (hc) polygons (OSPAR (2023) overall confidence, the mean of temporal and spatial confidence, ≥ 0.5) are used for the yearly basin series (Table S3; Fig. 4a–d), the pooled yearly means of Table S2 (original scale) and Fig. S8. Decadal-comparison polygons (`is_decadal_comp`), the hc polygons with at least three analysed years in both the baseline (1958–1970) and the warmest decade (2001–2010), are used for the seasonal curves and the polygon-level comparisons (Fig. 4e–h, Fig. 5, Supplementary Figs S3–S6). Basin-scale values and polygon-level comparisons use the anomaly method: each polygon is compared with its own monthly climatology, biomass is averaged within polygons on the log10(x + 1) scale (geometric means; SST on the original scale), and the basin values combine the polygons with the mean; the seasonal timing (CPB) is computed from the polygon seasonal curves on the original scale. The seasonal timing of SST is the warm period, the part of the year with SST above the polygon's baseline (1958–1970) annual mean. Mann-Kendall tests use the hc polygons with at least eight analysed years. The productive season is May–September.

> **Terms.** Abbreviations in the code and the corresponding wording in the manuscript:
>
> | Code | Manuscript |
> | ---- | ---------- |
> | `hc`, `hc_polygons`, column `is_high_conf` | high-confidence polygons (overall confidence, OC ≥ 0.5) |
> | `dc`, `dc_polygons`, column `is_decadal_comp` | decadal-comparison polygons |
> | `OC`, `OSPAR_Overall_Confidence`; `OSPAR_Temporal_Confidence`, `Spatial_Confidence` | overall confidence; its temporal and spatial components (OSPAR, 2023) |
> | `productive`, `rest` | productive season (May–September), rest of the year (October–April) |
> | `baseline`, `warmest`, `recent` | 1958–1970, 2001–2010, 2011–2021 |
> | `Crustaceans`, `Others` | dominant crustaceans (copepods and euphausiids), remaining taxa |
> | CPB25, CPB50, CPB75 | cumulative percentiles of biomass (seasonal timing); `duration` = peak duration, CPB75 − CPB25 |

> **Fig. S8.** The seasonal Mann-Kendall maps of Fig. 3 are repeated with monthly values prepared following OSPAR (2023), Bedford et al. (2020) and Holland et al. (2023): sample biomass as log10(x + half the smallest non-zero value of the polygon and group); months without samples filled by inverse distance weighting of the samples of the same month (0.5° grid within the polygon, radius 250 nautical miles, power 2, at least five samples); years with at least eight months retained; gaps of up to three months filled linearly.

---

## Repository structure

```
.
├── functions.R                     # shared constants and functions
├── 01_preprocess.Rmd               # step 1, needs the raw inputs in data/raw/ (reference)
├── 02_analysis.Rmd                 # step 2, runs from data/processed/
├── 03_si_tables.R                  # step 3, runs from data/processed/
├── 04_figS7_stratification.R       # step 4, runs from data/processed/
├── 05_figS8_ospar_trends.R         # step 5, needs the sample table of step 1 (reference)
├── data/
│   ├── raw/
│   │   └── CPRStdAreasCrudeRes.{shp,shx,dbf}   # CPR standard-area polygons (CRS set in code)
│   └── processed/
│       ├── base_monthly.csv                     # monthly biomass and SST, hc polygons
│       ├── polygon_confidence.csv               # temporal, spatial and overall confidence; hc and dc flags
│       ├── mld_oras5_polygon_year_month.csv     # ORAS5 MLD, polygon x year x month
│       ├── mld_climatology_polygon_month.csv    # de Boyer Montégut MLD, polygon x month
│       └── sample_biomass_all.rds               # biomass of every sample, written by step 1 (not distributed)
├── LICENSE
└── README.md
```

Figures and tables are written to `output/figures/` and `output/tables/` (created automatically). Figure files are named by figure number (`Fig<number>_<description>`, `FigS<number>_<description>`). The figure captions printed by `02_analysis.Rmd` are working drafts; the captions of the manuscript prevail.

---

## Quick start

```r
# Open repo.Rproj (paths are resolved with the `here` package), install the packages below, then:
knitr::knit("02_analysis.Rmd", output = "docs/02_analysis.md")   # or rmarkdown::render("02_analysis.Rmd") with pandoc
```

```sh
Rscript 03_si_tables.R
Rscript 04_figS7_stratification.R
Rscript 05_figS8_ospar_trends.R   # after step 1 (raw inputs)
```

On a standard laptop, step 2 takes about 2 min and steps 3 and 4 a few seconds each. With the raw inputs, step 1 takes about 2 min and step 5 about 3 min.

---

## Requirements

- **R ≥ 4.2** (last run with R 4.4.3)
- **System libraries for `{sf}`:** GDAL, PROJ, GEOS (<https://r-spatial.github.io/sf/#installing>)

### R packages

```r
install.packages(c(
  "here", "tidyverse", "sf", "maps", "Kendall",   # all steps
  "patchwork", "cowplot", "scales", "ragg", "knitr",
  "data.table", "readxl"                          # step 1 (raw inputs)
))
```

### Session info

Last run with R 4.4.3 (Windows 11 x64): here 1.0.2, tidyverse 2.0.0 (dplyr 1.1.4, tidyr 1.3.1, ggplot2 4.0.3), sf 1.1-0, Kendall 2.2.2, patchwork 1.3.2, cowplot 1.2.0, maps 3.4.3, ragg 1.3.3, knitr 1.51. The complete `sessionInfo()` is printed by the last chunk of `02_analysis.Rmd`.

---

## Data availability

- **CPR zooplankton abundance data**: <https://doi.org/10.17031/67cebeb103d3a>, <https://doi.org/10.17031/6846d74f3808c>, <https://doi.org/10.17031/6853bcb84df2f>.
- **CPR standard area polygon grid** (`CPRStdAreasCrudeRes.*`): included in `data/raw/`. The `.prj` file is not distributed; the CRS is assigned in code as `EPSG:4326` (WGS84). A "no .prj file found" warning from `sf::st_read()` is expected.
- **Sea surface temperature (SST) and mixed layer depth (MLD)**: ORAS5 reanalysis (ECMWF; Copernicus Climate Change Service, <https://doi.org/10.24381/cds.67e8eeb7>), variables "Sea surface temperature" and "Mixed layer depth 0.03".
- **MLD climatology**: de Boyer Montégut (2023), <https://doi.org/10.17882/91774> (`mld_dr003_ref10m_v2023.nc`).
- **Carbon-mass conversion data**: Supplementary Table S1; primary source dataset at <https://doi.org/10.17031/6733204cc545e.1>.
- **Processed files** in `data/processed/`: polygon-level means supplied so that steps 2–4 can be reproduced without the raw data. SST and MLD extracted at the individual CPR sample positions and the sample-level biomass table (`sample_biomass_all.rds`) are not distributed.

---

## Statistical methods (overview)

| Test | Use | Package |
| ---- | --- | ------- |
| Mann–Kendall (Z-score, Bedford et al. 2020) | Monotonic trends of monthly, seasonal and annual log10(x + 1) biomass and SST per polygon (at least eight analysed years); Benjamini–Hochberg FDR across polygons | `Kendall`, `p.adjust` |
| Anomaly method (ICES WGZE; O'Brien et al. 2013) | Basin-scale series (mean across polygons) and polygon-level period changes relative to each polygon's monthly climatology; log10(x + 1) within polygons (geometric means), SST on the original scale; seasonal timing (CPB) from original-scale polygon curves | custom (`functions.R`, `03_si_tables.R`) |
| Pearson correlation, modified Chelton method | Correlation of yearly (season) means with SST and MLD, corrected for autocorrelation | custom (`modified_chelton`) |
| Wilcoxon rank-sum | Baseline (1958–1970) vs warmest decade (2001–2010) and vs 2011–2021, yearly basin anomalies | base R |
| Wilcoxon signed-rank | Polygon-level changes; paired MLD contrast between seasons | base R |
| Inverse distance weighting | Months without samples in the processing for Fig. S8 | custom (`05_figS8_ospar_trends.R`) |
| Cumulative Percentile of Biomass (CPB25/50/75) | Seasonal timing, duration and amplitude | custom (`calculate_cpb`) |
| Warm period (Burrows et al. 2011) | Seasonal timing of SST: start, midpoint, end and length of the period above the baseline annual mean | custom (`calculate_warm_period`) |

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
