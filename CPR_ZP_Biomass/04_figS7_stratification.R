# =============================================================================
# 04_figS7_stratification.R
# Fig. S7: May-September has a shallower mixed layer than October-April.
#
# MLD is ORAS5 (polygon x year x month means, data/processed/mld_oras5_polygon_year_month.csv,
# the MLD used in Tables S2 and S3), averaged over 1958-2021 per polygon and month.
# The observation-based de Boyer Montegut (2023) climatology
# (data/processed/mld_climatology_polygon_month.csv) is used as a check (same seasonal
# contrast and spatial ranking; numbers only). Total biomass is the monthly total of base_monthly.csv.
#   (a) basin seasonal cycle across hc polygons: MLD (median, IQR; reversed
#       axis) and total biomass (median, dashed; right axis)
#   (b) per-polygon contrast: mean MLD May-Sep vs Oct-Apr
#
# Run from the repo root: Rscript 04_figS7_stratification.R
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(here)
})
source(here("functions.R"))

month_lab   <- c("Jan", "Mar", "May", "Jul", "Sep", "Nov")

# ---- Inputs ----------------------------------------------------------------
polygon_conf   <- read.csv(here("data", "processed", "polygon_confidence.csv"))
hc_polygons <- polygon_conf$Name[polygon_conf$is_high_conf]

# ORAS5 polygon x month climatology (mean over years of the monthly means)
mld_pm <- read.csv(here("data", "processed", "mld_oras5_polygon_year_month.csv")) %>%
  filter(Name %in% hc_polygons, !is.na(MLD_mean)) %>%
  group_by(Name, Month) %>%
  summarise(MLD = mean(MLD_mean), .groups = "drop")
stopifnot(n_distinct(mld_pm$Name) == length(hc_polygons))

# de Boyer Montegut climatology (07), for the check only
dbm_pm <- read.csv(here("data", "processed", "mld_climatology_polygon_month.csv")) %>%
  filter(Aggregation == "CPR samples (main)", Name %in% hc_polygons)
stopifnot(n_distinct(dbm_pm$Name) == length(hc_polygons))

# Polygon x month biomass climatology (mean over years of the monthly means)
bio_pm <- read.csv(here("data", "processed", "base_monthly.csv")) %>%
  filter(Name %in% hc_polygons, !is.na(Monthly_Mean_Total_Biomass_Filled)) %>%
  group_by(Name, Month) %>%
  summarise(Biomass = mean(Monthly_Mean_Total_Biomass_Filled), .groups = "drop")

# ---- Numbers -----------------------------------------------------------------
basin_stat <- function(d, v) d %>% group_by(Month) %>%
  summarise(med = median(.data[[v]]), q25 = quantile(.data[[v]], 0.25),
            q75 = quantile(.data[[v]], 0.75), .groups = "drop")
mld_basin <- basin_stat(mld_pm, "MLD")
bio_basin <- basin_stat(bio_pm, "Biomass")

season_tab <- function(d) d %>%
  group_by(Name) %>%
  summarise(MLD_productive = mean(MLD[Month %in% PRODUCTIVE_MONTHS]),
            MLD_rest = mean(MLD[Month %in% REST_MONTHS]), .groups = "drop") %>%
  mutate(shallower_in_productive = MLD_productive < MLD_rest, ratio = MLD_rest / MLD_productive)
poly_tab <- season_tab(mld_pm)
dbm_tab  <- season_tab(dbm_pm)
cmp <- inner_join(poly_tab, dbm_tab, by = "Name", suffix = c("", "_dbm"))
rho_productive <- cor(cmp$MLD_productive, cmp$MLD_productive_dbm, method = "spearman")
rho_rest       <- cor(cmp$MLD_rest, cmp$MLD_rest_dbm, method = "spearman")

bio_share <- bio_pm %>%
  group_by(Name) %>% filter(n_distinct(Month) == 12) %>%
  summarise(share_productive = sum(Biomass[Month %in% PRODUCTIVE_MONTHS]) / sum(Biomass), .groups = "drop")
bio_basin_share <- sum(bio_basin$med[bio_basin$Month %in% PRODUCTIVE_MONTHS]) / sum(bio_basin$med)

wt <- wilcox.test(poly_tab$MLD_rest, poly_tab$MLD_productive, paired = TRUE)
numbers <- tibble(
  item = c("n_polygons", "n_productive_shallower", "MLD_productive_median_m", "MLD_productive_IQR_lo", "MLD_productive_IQR_hi",
           "MLD_rest_median_m", "MLD_rest_IQR_lo", "MLD_rest_IQR_hi", "MLD_ratio_median", "MLD_ratio_min",
           "wilcoxon_V", "wilcoxon_p",
           "biomass_share_productive_basin_median_curve", "biomass_share_productive_polygon_median",
           "biomass_share_productive_polygon_min", "biomass_share_productive_polygon_max",
           "n_polygons_biomass_12_months",
           "biomass_peak_month_basin", "MLD_min_month_basin", "MLD_max_month_basin",
           "deBoyer_n_productive_shallower", "deBoyer_MLD_productive_median_m", "deBoyer_MLD_rest_median_m",
           "spearman_ORAS5_vs_deBoyer_productive", "spearman_ORAS5_vs_deBoyer_rest"),
  value = c(nrow(poly_tab), sum(poly_tab$shallower_in_productive),
            median(poly_tab$MLD_productive), quantile(poly_tab$MLD_productive, c(0.25, 0.75)),
            median(poly_tab$MLD_rest), quantile(poly_tab$MLD_rest, c(0.25, 0.75)),
            median(poly_tab$ratio), min(poly_tab$ratio),
            unname(wt$statistic), wt$p.value,
            bio_basin_share, median(bio_share$share_productive),
            min(bio_share$share_productive), max(bio_share$share_productive),
            nrow(bio_share),
            bio_basin$Month[which.max(bio_basin$med)],
            mld_basin$Month[which.min(mld_basin$med)], mld_basin$Month[which.max(mld_basin$med)],
            sum(dbm_tab$shallower_in_productive), median(dbm_tab$MLD_productive), median(dbm_tab$MLD_rest),
            rho_productive, rho_rest))
print(as.data.frame(numbers), digits = 4)

# ---- Figure ------------------------------------------------------------------
LINE_AXIS <- 0.5; LINE_REF <- 0.3
shade_productive_color <- "#A5D6A7"
col_mld <- "#1F5A8C"; col_bio <- "#2E7D32"
theme_si <- theme_minimal(base_size = 8) +
  theme(text = element_text(color = "black"),
        axis.title = element_text(size = 8, face = "bold"),
        axis.text = element_text(size = 7),
        axis.line = element_line(linewidth = LINE_AXIS, color = "black"),
        axis.ticks = element_line(linewidth = LINE_AXIS, color = "black"),
        axis.ticks.length = unit(0.1, "cm"),
        panel.grid.major = element_line(linewidth = LINE_REF, color = "grey90"),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = LINE_AXIS),
        legend.position = "none",
        plot.margin = margin(2, 4, 2, 2))
x_scale <- scale_x_continuous(breaks = c(1, 3, 5, 7, 9, 11), labels = month_lab, expand = c(0.02, 0))
productive_rect <- annotate("rect", xmin = min(PRODUCTIVE_MONTHS) - 0.5, xmax = max(PRODUCTIVE_MONTHS) + 0.5, ymin = 1, ymax = 1e5,
                      fill = shade_productive_color, alpha = 0.45)
mld_breaks <- c(10, 20, 50, 100, 200)

# Biomass on the right axis: log10 biomass mapped linearly onto log10 MLD so that
# 230 and 7000 µg C m-3 sit at 600 m and 8 m (high biomass at the top)
bio_lim <- log10(c(230, 7000)); mld_lim <- log10(c(600, 8))
k <- diff(mld_lim) / diff(bio_lim)
bio_to_mld <- function(b) 10^(mld_lim[1] + k * (log10(b) - bio_lim[1]))
mld_to_bio <- function(m) 10^(bio_lim[1] + (log10(m) - mld_lim[1]) / k)

# (a) MLD (reversed log axis) with total biomass dashed (right axis)
p_a <- ggplot() + productive_rect +
  geom_line(data = mld_pm, aes(Month, MLD, group = Name), color = "grey70", linewidth = 0.25, alpha = 0.7) +
  geom_ribbon(data = mld_basin, aes(Month, ymin = q25, ymax = q75), fill = col_mld, alpha = 0.25) +
  geom_line(data = mld_basin, aes(Month, med), color = col_mld, linewidth = 0.7) +
  geom_point(data = mld_basin, aes(Month, med), color = col_mld, size = 1.4) +
  geom_line(data = bio_basin, aes(Month, bio_to_mld(med)), color = col_bio, linewidth = 0.7, linetype = "22") +
  geom_point(data = bio_basin, aes(Month, bio_to_mld(med)), color = col_bio, size = 1.2, shape = 1, stroke = 0.6) +
  x_scale +
  scale_y_continuous(trans = scales::compose_trans("log10", "reverse"), breaks = mld_breaks,
                     sec.axis = sec_axis(~ mld_to_bio(.), breaks = c(300, 1000, 3000),
                                         name = expression(bold("Total biomass (µg C m"^"-3"*")")))) +
  coord_cartesian(ylim = c(600, 8)) +
  labs(x = "Month", y = "Mixed layer depth (m)") +
  theme_si + theme(axis.title.y.left = element_text(color = col_mld), axis.title.y.right = element_text(color = col_bio))

# (b) dumbbell per polygon, ordered by polygon name (A at top)
ord <- sort(poly_tab$Name)
db <- poly_tab %>% mutate(Name = factor(Name, levels = rev(ord)))
db_long <- db %>% pivot_longer(c(MLD_productive, MLD_rest), names_to = "Season", values_to = "MLD") %>%
  mutate(Season = factor(Season, c("MLD_productive", "MLD_rest"), c("May–Sep", "Oct–Apr")))
p_b <- ggplot() +
  geom_segment(data = db, aes(x = MLD_productive, xend = MLD_rest, y = Name, yend = Name),
               color = "grey50", linewidth = 0.35) +
  geom_point(data = db_long, aes(MLD, Name, fill = Season), shape = 21, size = 1.8,
             color = "black", stroke = 0.2) +
  scale_fill_manual(values = c("May–Sep" = "#66BB6A", "Oct–Apr" = "#1F5A8C")) +
  scale_x_log10(breaks = c(10, 20, 50, 100, 200)) +
  labs(x = "Mixed layer depth (m)", y = NULL) +
  theme_si + theme(legend.position = "top", legend.title = element_blank(),
                   legend.text = element_text(size = 7), legend.key.size = unit(0.3, "cm"),
                   legend.margin = margin(0, 0, 0, 0), axis.text.y = element_text(size = 6))

fig <- (p_a | p_b) + plot_layout(widths = c(1.35, 1)) +
  plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 10, face = "bold"))
out <- here("output", "figures")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(out, "FigS7_Stratification.png"), fig, width = 18, height = 10.8, units = "cm", dpi = 300)
ggsave(file.path(out, "FigS7_Stratification.pdf"), fig, width = 18, height = 10.8, units = "cm", device = cairo_pdf)
caption <- sprintf(paste(
  "Supplementary Fig. S7 | Seasonal mixed layer depth (MLD) and total zooplankton biomass across the %d CPR polygons.",
  "(a) Monthly climatology of MLD (reversed log axis, left; grey lines, individual polygons; lines and points show the median",
  "across polygons and shading the interquartile range) and median total biomass (dashed; log axis, right).",
  "MLD is from ORAS5 (Zuo et al., 2019).",
  "(b) Mean MLD in May–September (green) and October–April (blue) in each polygon.",
  "Green shading: productive season (May–September). MLD was shallower in May–September in %d of %d polygons",
  "(median %.1f m vs %.1f m; Wilcoxon signed-rank test, p %s).",
  "A comparison with the de Boyer Montégut climatology is given in the Supplementary Methods."),
  nrow(poly_tab), sum(poly_tab$shallower_in_productive), nrow(poly_tab),
  median(poly_tab$MLD_productive), median(poly_tab$MLD_rest), ifelse(wt$p.value < 0.001, "< 0.001", sprintf("= %.3f", wt$p.value)))
cat("\n", caption, "\n\n")
cat(sprintf("Check with de Boyer Montegut (2023): shallower in %d of %d polygons (median %.1f m vs %.1f m); Spearman rho ORAS5 vs de Boyer %.2f (May-Sep), %.2f (Oct-Apr)\n",
            sum(dbm_tab$shallower_in_productive), nrow(dbm_tab), median(dbm_tab$MLD_productive), median(dbm_tab$MLD_rest),
            rho_productive, rho_rest))
cat("Outputs: output/figures/FigS7_Stratification.png and .pdf\n")
