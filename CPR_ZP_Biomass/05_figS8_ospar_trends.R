# =============================================================================
# 05_figS8_ospar_trends.R
# Fig. S8: the seasonal Mann-Kendall maps of Fig. 3 with monthly values prepared
# following OSPAR (2023), Bedford et al. (2020) and Holland et al. (2023), for the
# high-confidence (hc) polygons (OSPAR overall confidence >= 0.5, from
# 01_preprocess.Rmd).
#
# Steps
#   1. Sample biomass x -> log10(x + c), c = half of the smallest non-zero sample value
#      of the polygon and taxonomic group; monthly mean per polygon.
#   2. Months without samples in a polygon: inverse distance weighting of the log values
#      of all samples of the same year and month (inside and outside the polygons) to a
#      0.5 degree grid within the polygon (radius 250 nautical miles, power 2, at least
#      5 samples per grid point, no upper limit); mean of the grid points with a value.
#   3. Years with at least 8 months with a value (sampled or interpolated) are retained.
#   4. Gaps of up to 3 months are filled by linear interpolation, also across the turn
#      of the year between retained years.
#   5. Seasonal value = mean of the monthly values of May-September or October-April;
#      Mann-Kendall test per polygon with at least MK_MIN_YEARS (8) years, as for Fig. 3.
#
# Needs the sample-level table written by 01_preprocess.Rmd (raw inputs; not distributed).
# Run from the repo root after 01:  Rscript 05_figS8_ospar_trends.R
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(maps)        # world map for ggplot2::map_data()
  library(patchwork)
  library(Kendall)
  library(here)
})
source(here("functions.R"))

dir.create(here("output", "figures"), recursive = TRUE, showWarnings = FALSE)

YEARS           <- 1958:2021
GRID_STEP       <- 0.5           # degrees
IDW_RADIUS_KM   <- 250 * 1.852   # 250 nautical miles
IDW_POWER       <- 2
IDW_MIN_SAMPLES <- 5
MIN_MONTHS      <- 8             # months with a value for a year to be retained
MAX_GAP         <- 3             # months
GROUPS          <- c("Total", "Crustaceans", "Others")

# ---- Data ------------------------------------------------------------------
sample_file <- here("data", "processed", "sample_biomass_all.rds")
if (!file.exists(sample_file)) {
  stop("data/processed/sample_biomass_all.rds not found: run 01_preprocess.Rmd with the raw data first")
}
samples <- readRDS(sample_file)

polygon_confidence <- read.csv(here("data", "processed", "polygon_confidence.csv"))
hc_polygons <- sort(polygon_confidence$Name[polygon_confidence$is_high_conf])
polygons <- read_cpr_polygons() %>% filter(Name %in% hc_polygons)
stopifnot(nrow(polygons) == length(hc_polygons))

# ---- (1) Monthly means of the log values -----------------------------------
polygon_samples <- samples %>% filter(Name %in% hc_polygons)

# Added constant of each polygon and group (columns c_Total, c_Crustaceans, c_Others)
offsets <- polygon_samples %>%
  pivot_longer(all_of(GROUPS), names_to = "Group", values_to = "x") %>%
  group_by(Name, Group) %>%
  summarise(c = min(x[x > 0]) / 2, .groups = "drop") %>%
  pivot_wider(names_from = Group, values_from = c, names_prefix = "c_")

observed <- polygon_samples %>%
  left_join(offsets, by = "Name") %>%
  group_by(Name, Year, Month) %>%
  summarise(Total       = mean(log10(Total + c_Total)),
            Crustaceans = mean(log10(Crustaceans + c_Crustaceans)),
            Others      = mean(log10(Others + c_Others)),
            .groups = "drop")

# ---- (2) Months without samples: inverse distance weighting ----------------
# Grid points inside each polygon (a point on the surface if no grid point falls inside)
grid_points <- bind_rows(lapply(seq_len(nrow(polygons)), function(i) {
  b <- st_bbox(polygons[i, ])
  g <- expand_grid(
    lon = seq(floor(b[["xmin"]] / GRID_STEP) * GRID_STEP + GRID_STEP / 2, b[["xmax"]], GRID_STEP),
    lat = seq(floor(b[["ymin"]] / GRID_STEP) * GRID_STEP + GRID_STEP / 2, b[["ymax"]], GRID_STEP))
  points <- st_as_sf(g, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
  inside <- lengths(suppressMessages(st_intersects(points, polygons[i, ]))) > 0
  g <- g[inside, ]
  if (!nrow(g)) {
    q <- st_coordinates(suppressWarnings(st_point_on_surface(polygons[i, ])))
    g <- tibble(lon = q[1], lat = q[2])
  }
  g %>% mutate(Name = polygons$Name[i])
}))

great_circle_km <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}

all_months <- expand_grid(Name = hc_polygons, Year = YEARS, Month = 1:12)
unsampled <- all_months %>% anti_join(observed, by = c("Name", "Year", "Month"))
months_to_interpolate <- unsampled %>% distinct(Year, Month)

interpolated <- bind_rows(lapply(seq_len(nrow(months_to_interpolate)), function(k) {
  year <- months_to_interpolate$Year[k]
  month <- months_to_interpolate$Month[k]
  s <- samples %>% filter(Year == year, Month == month)
  if (nrow(s) < IDW_MIN_SAMPLES) return(NULL)
  g <- grid_points %>% filter(Name %in% unsampled$Name[unsampled$Year == year & unsampled$Month == month])
  # distances (grid point x sample) and weights
  D <- matrix(sapply(seq_len(nrow(s)), function(j) great_circle_km(g$lat, g$lon, s$Latitude[j], s$Longitude[j])),
              nrow = nrow(g))
  W <- ifelse(D <= IDW_RADIUS_KM, 1 / pmax(D, 1)^IDW_POWER, 0)
  enough <- rowSums(D <= IDW_RADIUS_KM) >= IDW_MIN_SAMPLES
  if (!any(enough)) return(NULL)
  for (v in GROUPS) {   # log values with the constant of the target polygon
    offset <- offsets[[paste0("c_", v)]][match(g$Name, offsets$Name)]
    L <- log10(outer(rep(1, nrow(g)), s[[v]]) + offset)
    g[[v]] <- rowSums(W * L) / rowSums(W)
  }
  g[enough, ] %>%
    group_by(Name) %>%
    summarise(across(all_of(GROUPS), mean), .groups = "drop") %>%
    mutate(Year = year, Month = month)
}))

# ---- (3, 4) Retained years and gap filling ---------------------------------
monthly <- bind_rows(observed %>% mutate(source = "sampled"),
                     interpolated %>% mutate(source = "interpolated"))
retained_years <- monthly %>% count(Name, Year) %>% filter(n >= MIN_MONTHS)

monthly_table <- all_months %>%
  semi_join(retained_years, by = c("Name", "Year")) %>%
  left_join(monthly, by = c("Name", "Year", "Month")) %>%
  arrange(Name, Year, Month)
monthly_filled <- monthly_table
for (v in GROUPS) monthly_filled[[v]] <- gap_fill_n(monthly_table, v, MAX_GAP)
monthly_filled <- monthly_filled %>%
  mutate(source = case_when(!is.na(source) ~ source, !is.na(Total) ~ "gap filled", TRUE ~ "missing"))

cat("Months of the retained polygon-years (%):\n")
print(round(100 * prop.table(table(monthly_filled$source)), 1))

# ---- (5) Seasonal Mann-Kendall tests ---------------------------------------
seasonal <- monthly_filled %>%
  filter(!is.na(Total)) %>%
  mutate(Season = ifelse(Month %in% PRODUCTIVE_MONTHS, "productive", "rest")) %>%
  group_by(Name, Year, Season) %>%
  summarise(Log_Total       = mean(Total),
            Log_Crustaceans = mean(Crustaceans),
            Log_Others      = mean(Others),
            .groups = "drop")

# FDR family = polygons per panel
mk <- lapply(setNames(GROUPS, GROUPS), function(g) {
  bind_rows(calculate_seasonal_mk_z(seasonal, paste0("Log_", g), "productive"),
            calculate_seasonal_mk_z(seasonal, paste0("Log_", g), "rest"))
})
counts <- bind_rows(lapply(GROUPS, function(g) {
  bind_rows(mk_counts(filter(mk[[g]], Season == "productive"), g, "Productive season (May-Sep)"),
            mk_counts(filter(mk[[g]], Season == "rest"),       g, "Rest of the year (Oct-Apr)"))
}))
cat("\nPolygons by trend direction and significance:\n")
print(counts, row.names = FALSE)

# ---- Figure ----------------------------------------------------------------
figS8 <- suppressMessages(suppressWarnings(
  seasonal_mk_maps(mk$Total, mk$Crustaceans, mk$Others,
                   polygons %>% st_transform(polar_crs), polar_world_map())))
ggsave(here("output", "figures", "FigS8_OSPAR_MK_Seasonal_Z_Maps.png"), figS8,
       width = 18, height = 9.6, units = "cm", device = ragg::agg_png, dpi = 300, bg = "white")

cat("\nOutput: output/figures/FigS8_OSPAR_MK_Seasonal_Z_Maps.png\n")
