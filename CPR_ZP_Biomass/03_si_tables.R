# =============================================================================
# 03_si_tables.R
# Supplementary Tables S2, S3 and S4 and Data S1, formatted directly from the
# processed data, so that no value is retyped by hand.
#
# The set of polygons sampled differs between years (e.g. 13-16 polygons a year
# in the 1980s, western polygons largely missing), so a mean of the polygons
# sampled in a year mixes "where was sampled" with "what changed". Each polygon
# is therefore compared with its own monthly climatology (O'Brien et al. 2013,
# ICES CRR 318, section 2.1) before values are combined across polygons, and
# polygons are combined with the mean. Within polygons biomass is averaged on
# the log scale (geometric means; Bedford et al. 2020). Same functions and values
# as Figs 4 and 5 in 02_analysis.Rmd.
#
# Method
#   l = log10(x + 1) for biomass, log10(x) for MLD (ORAS5), x for SST.
#   anomaly(p, y, m) = l(p, y, m) - C(p, m), C(p, m) = mean of l over all years 1958-2021 with
#   data for that polygon and month.
#   Basin series (hc): mean of the monthly anomalies within polygon x year (season), then the
#   mean across the polygons sampled that year. Values in the original units: back-transform
#   of C_s + anomaly, C_s = mean across polygons of the polygon season climatology (mean over
#   the season's months of C(p, m)). Period value = back-transform of C_s + mean over the years of
#   the period; range = back-transform of C_s + mean +/- SD of the yearly anomalies (as Fig. 4a-d).
#   Change = 100 * (10^(d) - 1) %, d = difference of the period means on the log scale (ratio of
#   geometric means); SST: value2 - value1 (degC).
#   Polygon level (dc): polygon seasonal curves = mean of each month over the analysed years of
#   the period on the original scale (arithmetic mean; functions.R); phenology from calculate_cpb(),
#   for SST the warm period above the polygon's baseline annual mean SST (polygon_warm_period()).
# Polygon sets: all hc for the yearly series (Tables S3, S4) and the pooled rows of Table S2
#   (original scale); decadal-comparison polygons (dc: hc with >= PERIOD_MIN_YEARS analysed
#   years in both comparison periods) for Data S1.
# Periods: baseline 1958-1970 (start of the record) vs warmest decade 2001-2010, and first vs
#   last decade (2011-2021).
#
# Output: output/tables/TableS2_SI_formatted.csv          correlations with SST and MLD (yearly means of pooled rows, original scale)
#         output/tables/TableS3_SI_formatted.csv          period comparisons (mean anomaly series; biomass, SST, MLD)
#         output/tables/TableS4_Sensitivity_SI_formatted.csv  baseline vs warmest with log10(x + 1) and WGZE zero handling
#         output/tables/DataS1_Polygon_Timing.csv        seasonal timing of biomass per decadal-comparison polygon
#         output/tables/DataS1_SST_WarmPeriod.csv        SST warm period per decadal-comparison polygon
#
# Run from the repo root:  Rscript 03_si_tables.R  (~20 s)
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(here)
})
source(here("functions.R"))
dir.create(here("output", "tables"), recursive = TRUE, showWarnings = FALSE)

comparisons <- list(
  "Baseline (1958-1970) vs warmest (2001-2010)" = c("1958-1970", "2001-2010"),
  "First (1958-1970) vs last (2011-2021)"       = c("1958-1970", "2011-2021"))

# ---- Inputs ----------------------------------------------------------------
polygon_conf <- read.csv(here("data", "processed", "polygon_confidence.csv"))
hc_polygons <- polygon_conf$Name[polygon_conf$is_high_conf]
dc_polygons <- polygon_conf$Name[polygon_conf$is_decadal_comp]
mld  <- read.csv(here("data", "processed", "mld_oras5_polygon_year_month.csv"))
vars <- c(Total = "Monthly_Mean_Total_Biomass_Filled", Crustaceans = "Monthly_Mean_Copepods_Euphausiids_Biomass_Filled",
          Others = "Monthly_Mean_Others_Biomass_Filled", SST = "SST_mean", MLD = "MLD_mean")
biomass_vars <- c("Total", "Crustaceans", "Others")
var_scale <- function(var) case_when(var %in% biomass_vars ~ "log1p", var == "MLD" ~ "log", TRUE ~ "none")

base <- read.csv(here("data", "processed", "base_monthly.csv")) %>%
  left_join(mld %>% select(Name, Year, Month, MLD_mean), by = c("Name", "Year", "Month"))
# Polygon x month anomalies of all variables (monthly_anomalies() in functions.R)
long <- bind_rows(monthly_anomalies(base, vars[biomass_vars]),
                  monthly_anomalies(base, vars["MLD"], scale = "log"),
                  monthly_anomalies(base, vars["SST"], scale = "none")) %>%
  mutate(Season = ifelse(Month %in% PRODUCTIVE_MONTHS, "productive", "rest"), l = to_scale(value, scale))
cat(sprintf("Polygons: hc %d, dc %d | rows with values: %d\n", length(hc_polygons), length(dc_polygons), nrow(long)))

# Zero handling for Table S4: log10(x) with zeros replaced by half the lowest non-zero value of each group
# (ICES WGZE; O'Brien et al. 2013, section 2.1.2) in place of log10(x + 1); anomalies as for the main analysis
half_min <- long %>% filter(Variable %in% biomass_vars, value > 0) %>%
  group_by(Variable) %>% summarise(zr = min(value) / 2, .groups = "drop")

long <- long %>%
  left_join(half_min, by = "Variable") %>%
  mutate(l_wgze = ifelse(Variable %in% biomass_vars, log10(ifelse(value == 0, zr, value)), NA_real_)) %>%
  group_by(Variable, Name, Month) %>%
  mutate(clim_wgze = mean(l_wgze), a_wgze = l_wgze - clim_wgze) %>%
  ungroup() %>% select(-zr)

seasons <- c(annual = "Annual mean", productive = "Productive season (May-Sep)", rest = "Rest of the year (Oct-Apr)")
season_months <- list(annual = 1:12, productive = PRODUCTIVE_MONTHS, rest = REST_MONTHS)
# Basin yearly anomaly series (mean across polygons) and C, the season level (basin_anomaly_series() in functions.R)
basin_series <- function(polys, season = c("annual", "productive", "rest")) {
  season <- match.arg(season)
  long %>% filter(Name %in% polys) %>% select(Variable, scale, Name, Year, Month, clim, a) %>%
    basin_anomaly_series(season_months[[season]])
}
basin_hc <- setNames(lapply(names(seasons), function(s) basin_series(hc_polygons, s)), names(seasons))
# change between two values on the anomaly scale (z = C + a); scale_change() in functions.R
as_change <- function(var, z1, z2) scale_change(z1, z2, var_scale(var))

# ---- Period comparisons (Table S3), hc ---------------------------------------
compare_periods <- function() {
  bind_rows(lapply(names(seasons), function(s) {
    ser <- basin_hc[[s]]
    bind_rows(lapply(names(comparisons), function(cn) {
      p <- comparisons[[cn]]
      ser %>% group_by(Variable) %>%
        summarise(x1 = list(a[Decade == p[1]]), x2 = list(a[Decade == p[2]]), C = first(C), scale = first(scale), .groups = "drop") %>%
        rowwise() %>%
        mutate(Comparison = cn, Season = seasons[[s]],
               Mean1 = mean(x1), SD1 = sd(x1), Mean2 = mean(x2), SD2 = sd(x2), n1 = length(x1), n2 = length(x2),
               Change = as_change(Variable, C + Mean1, C + Mean2),
               p_Wilcoxon = suppressWarnings(wilcox.test(x1, x2, exact = FALSE)$p.value)) %>%
        ungroup() %>% select(-x1, -x2)
    }))
  }))
}
tableS3_anom <- compare_periods() %>%
  mutate(Level1 = from_scale(C + Mean1, scale), Level1_low = from_scale(C + Mean1 - SD1, scale),
         Level1_high = from_scale(C + Mean1 + SD1, scale),
         Level2 = from_scale(C + Mean2, scale), Level2_low = from_scale(C + Mean2 - SD2, scale),
         Level2_high = from_scale(C + Mean2 + SD2, scale)) %>%
  mutate(Variable = factor(Variable, levels = names(vars)), Comparison = factor(Comparison, levels = names(comparisons)),
         Season = factor(Season, levels = seasons)) %>%
  arrange(Comparison, Variable, Season) %>% mutate(across(c(Variable, Comparison, Season), as.character))

# ---- Sensitivity to zero handling (Table S4), hc -----------------------------
# Baseline vs warmest as in Table S3, with the WGZE zero handling
tableS4 <- bind_rows(lapply(names(seasons), function(s) {
  long %>% filter(Name %in% hc_polygons, Variable %in% biomass_vars) %>%
    transmute(Variable, scale = "log", Name, Year, Month, clim = clim_wgze, a = a_wgze) %>%
    basin_anomaly_series(season_months[[s]]) %>%
    group_by(Variable) %>%
    summarise(x1 = list(a[Decade == BASELINE_PERIOD]), x2 = list(a[Decade == WARMEST_PERIOD]), .groups = "drop") %>%
    rowwise() %>%
    mutate(Season = seasons[[s]], Change_WGZE = scale_change(mean(x1), mean(x2), "log"),
           p_WGZE = suppressWarnings(wilcox.test(x1, x2, exact = FALSE)$p.value)) %>%
    ungroup() %>% select(-x1, -x2)
})) %>%
  inner_join(tableS3_anom %>% filter(grepl("^Baseline", Comparison)) %>% select(Variable, Season, Change, p_Wilcoxon),
             by = c("Variable", "Season"))

# ---- Correlations with SST and MLD (Table S2), hc ------------------------------
# Yearly (season) means of all hc polygon x month rows pooled, original scale (no anomalies;
# polygons sampled differ between years), modified Chelton correction. MLD (ORAS5) is treated as SST.
cor_rows <- list()
for (s in names(seasons)) {
  ser <- long %>% filter(Name %in% hc_polygons, s == "annual" | Season == s) %>%
    group_by(Variable, Year) %>% summarise(v = mean(value), .groups = "drop") %>%
    pivot_wider(names_from = Variable, values_from = v) %>% arrange(Year)
  for (env in c("SST", "MLD")) for (g in c(biomass_vars, if (env == "MLD") "SST")) {
    r <- modified_chelton(ser[[env]], ser[[g]])
    cor_rows[[length(cor_rows) + 1]] <- data.frame(Driver = env, Variable = g, Season = seasons[[s]], N = r$N,
      Pearson_r = r$rho, Ne = r$Ne, p_corrected = r$p_corrected)
  }
}
tableS2_anom <- bind_rows(cor_rows)

# ---- Polygon seasonal timing, baseline vs warmest (Data S1), dc ---------------
anom_p   <- long %>% filter(Name %in% dc_polygons, Variable %in% biomass_vars)
anom_sst <- long %>% filter(Name %in% dc_polygons, Variable == "SST")
two_periods <- c(baseline = BASELINE_PERIOD, warmest = WARMEST_PERIOD)

pheno_metrics <- c("amplitude", "CPB25", "CPB50", "CPB75", "duration", "peak_month")
# Phenology on the original scale (polygon curves = arithmetic monthly means; CPB accumulates biomass)
poly_pheno <- bind_rows(polygon_curve_phenology(polygon_period_curves(anom_p, original = TRUE)),
                        polygon_curve_phenology(polygon_period_curves(anom_sst))) %>%
  select(Variable, Name, Decade, n_months, all_of(pheno_metrics))
pheno <- poly_pheno %>%
  filter(Decade %in% two_periods) %>%
  mutate(Period = names(two_periods)[match(Decade, two_periods)]) %>%
  pivot_wider(id_cols = c(Variable, Name), names_from = Period, values_from = c(n_months, all_of(pheno_metrics))) %>%
  mutate(amplitude_change = amplitude_warmest - amplitude_baseline,
         amplitude_change_pct = 100 * (amplitude_warmest / amplitude_baseline - 1)) %>%
  arrange(factor(Variable, levels = c(biomass_vars, "SST")), Name)

# SST warm period (polygon_warm_period() in functions.R): days above the polygon's baseline annual mean
# SST, in the baseline and the warmest decade
sst_warm <- polygon_warm_period(polygon_period_curves(anom_sst)) %>%
  filter(Decade %in% two_periods) %>%
  mutate(Period = names(two_periods)[match(Decade, two_periods)]) %>%
  pivot_wider(id_cols = c(Variable, Name), names_from = Period,
              values_from = c(warm_start, warm_mid, warm_end, warm_length))
pheno <- pheno %>% left_join(sst_warm, by = c("Variable", "Name"))

# ---- Formatting -----------------------------------------------------------------
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
fmt_sig <- function(p) case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "")
fmt_change <- function(var, x) ifelse(var == "SST", sprintf("%+.1f °C", x), sprintf("%+.0f%%", x))
var_labels <- c(Total = "Total biomass", Crustaceans = "Dominant crustaceans", Others = "Remaining taxa", SST = "SST",
                MLD = "MLD")
out <- function(x, f) write.csv(x, here("output", "tables", f), row.names = FALSE)

# Table S2: correlations of the yearly (season) means (hc, pooled rows, modified Chelton)
s2 <- tableS2_anom %>%
  transmute(Driver = var_labels[Driver], Variable = var_labels[Variable], Season, N,
            Pearson_r   = sprintf("%.3f", Pearson_r),
            Ne          = sprintf("%.1f", Ne),
            p_corrected = fmt_p(p_corrected),
            Sig         = fmt_sig(p_corrected))
stopifnot(!anyNA(s2))
out(s2, "TableS2_SI_formatted.csv")

# Table S3: period comparisons, mean anomaly series (hc). Levels are the yearly anomaly series of all
# hc polygons (as Fig. 4a-d); the seasonal curves of Fig. 4e-g are of the dc polygons with data in both
# periods, a different calculation, so absolute values are not directly comparable.
# Biomass and MLD: value (range: back-transform of mean +/- SD); SST: value +/- SD, change in degC with
# the relative change in brackets
period_value <- function(var, v, lo, hi) ifelse(var == "SST", sprintf("%.1f±%.1f", v, hi - v),
                                                sprintf("%.0f (%.0f–%.0f)", v, lo, hi))
s3 <- tableS3_anom %>%
  transmute(Comparison, Variable = var_labels[Variable], Season,
            Period1 = period_value(Variable, Level1, Level1_low, Level1_high),
            Period2 = period_value(Variable, Level2, Level2_low, Level2_high),
            n1, n2,
            Change = ifelse(Variable == "SST", sprintf("%+.1f °C (%+.1f%%)", Change, 100 * (Level2 - Level1) / Level1),
                            fmt_change(Variable, Change)),
            p   = fmt_p(p_Wilcoxon),
            Sig = fmt_sig(p_Wilcoxon))
out(s3, "TableS3_SI_formatted.csv")

# Table S4 (sensitivity): baseline vs warmest, log10(x + 1) and WGZE zero handling (hc)
with_sig <- function(var, x, p) paste0(fmt_change(var, x), fmt_sig(p))
sens <- tableS4 %>%
  arrange(factor(Variable, levels = names(var_labels)), factor(Season, levels = seasons)) %>%
  transmute(Variable = var_labels[Variable], Season,
            `log10(x + 1)`       = with_sig(Variable, Change, p_Wilcoxon),
            `WGZE zero handling` = with_sig(Variable, Change_WGZE, p_WGZE))
stopifnot(!anyNA(sens), nrow(sens) == 9)
out(sens, "TableS4_Sensitivity_SI_formatted.csv")

# Data S1: seasonal timing per decadal-comparison polygon, baseline -> warmest. Days of the year on the
# interpolated daily scale (mid-month placement, calculate_cpb()). Two blocks: biomass (CPB25, CPB50,
# CPB75, duration; amplitude change in %) and SST (warm period above the polygon's baseline annual mean
# SST: start, midpoint, end, length; amplitude change in degC)
arrow <- function(a, b) { a <- round(a); b <- round(b); ifelse(is.na(a) | is.na(b), "", sprintf("%.0f→%.0f (%+.0f)", a, b, b - a)) }
d1 <- pheno %>% filter(Variable != "SST") %>%
  transmute(Variable = var_labels[Variable], Polygon = Name,
            CPB25 = arrow(CPB25_baseline, CPB25_warmest),
            CPB50 = arrow(CPB50_baseline, CPB50_warmest),
            CPB75 = arrow(CPB75_baseline, CPB75_warmest),
            Duration = arrow(duration_baseline, duration_warmest),
            Amplitude_change = sprintf("%+.0f%%", amplitude_change_pct),
            Months_baseline = n_months_baseline, Months_warmest = n_months_warmest)
d1_sst <- pheno %>% filter(Variable == "SST") %>%
  transmute(Polygon = Name,
            Warm_period_start = arrow(warm_start_baseline, warm_start_warmest),
            Warm_period_midpoint = arrow(warm_mid_baseline, warm_mid_warmest),
            Warm_period_end = arrow(warm_end_baseline, warm_end_warmest),
            Warm_period_length = arrow(warm_length_baseline, warm_length_warmest),
            Amplitude_change = sprintf("%+.1f °C", amplitude_change),
            Months_baseline = n_months_baseline, Months_warmest = n_months_warmest)
out(d1, "DataS1_Polygon_Timing.csv")
out(d1_sst, "DataS1_SST_WarmPeriod.csv")

print(as.data.frame(s2), row.names = FALSE)
print(as.data.frame(s3), row.names = FALSE)
print(as.data.frame(sens), row.names = FALSE)
cat("Data S1:", nrow(d1), "biomass rows,", nrow(d1_sst), "SST rows\n")
