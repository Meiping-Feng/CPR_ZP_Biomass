# functions.R
# Common functions for CPR biomass analysis
# Author: Meiping Feng
# Date: 2026-03-28; updated 2026-11-26


# ========== Analysis constants (shared by 01_preprocess.Rmd and 02_analysis.Rmd) ==========
PRODUCTIVE_MONTHS <- 5:9                         # productive season (May-Sep)
REST_MONTHS       <- setdiff(1:12, PRODUCTIVE_MONTHS)  # rest of the year (Oct-Apr)
OC_THRESHOLD     <- 0.5    # hc (high-confidence polygons): OSPAR (2023) overall confidence (temporal + spatial) >= 0.5
PERIOD_MIN_YEARS <- 3      # decadal-comparison polygons (dc): hc polygons with >= 3 analysed years in
                           # both comparison periods; also the minimum for a polygon-period curve
MK_MIN_YEARS     <- 8      # Mann-Kendall only for series with >= 8 values (S approximately normal; Yue & Wang 2004)
DECADE_LABELS    <- c("1958-1970", "1971-1980", "1981-1990", "1991-2000", "2001-2010", "2011-2021")
DECADE_MIDPOINTS <- c(1964, 1975, 1985, 1995, 2005, 2016)
BASELINE_PERIOD  <- "1958-1970"     # first period (baseline)
WARMEST_PERIOD   <- "2001-2010"     # warmest decade
RECENT_PERIOD    <- "2011-2021"     # last period

# Number of years in a period label such as "1958-1970"
period_years <- function(label) {
  y <- as.integer(strsplit(label, "-")[[1]])
  y[2] - y[1] + 1
}

# ========== Text Functions ==========

# Safe text wrapping for captions and titles
safe_wrap_title <- function(text, width = 80) {
  if(is.null(text) || is.na(text) || nchar(text) <= width) return(text)
  
  # Simple word wrap
  words <- strsplit(text, " ")[[1]]
  lines <- character()
  current_line <- ""
  
  for(word in words) {
    test_line <- if(current_line == "") word else paste(current_line, word)
    if(nchar(test_line) <= width) {
      current_line <- test_line
    } else {
      lines <- c(lines, current_line)
      current_line <- word
    }
  }
  if(current_line != "") lines <- c(lines, current_line)
  
  paste(lines, collapse = "\n")
}

# ========== Spatial Functions ==========

# CPR standard-area polygons (WGS84; geometries made valid)
read_cpr_polygons <- function() {
  shape <- suppressWarnings(sf::st_read(here::here("data", "raw", "CPRStdAreasCrudeRes.shp"), quiet = TRUE))
  sf::st_crs(shape) <- 4326
  sf::st_make_valid(shape)
}

# ========== Temporal Classification Functions ==========
assign_decade <- function(year) {
  case_when(
    year <= 1970 ~ "1958-1970",
    year <= 1980 ~ "1971-1980",
    year <= 1990 ~ "1981-1990",
    year <= 2000 ~ "1991-2000",
    year <= 2010 ~ "2001-2010",
    year <= 2021 ~ "2011-2021",
    TRUE ~ NA_character_
  )
}

get_decade_midpoint <- function(decade) {
  DECADE_MIDPOINTS[match(decade, DECADE_LABELS)]
}

# ========== Phenology Analysis Functions ==========

# Calculate Cumulative Percentile of Biomass (CPB) and related phenology metrics
# Input: monthly_biomass - vector of 12 monthly biomass values (one per month)
#        months - vector of month numbers (default 1:12)
# Output: list containing CPB25, CPB50, CPB75, duration, amplitude and peak_month
# Method: each monthly value is placed at the middle of its calendar month (January = day 15.5,
#         February = day 45, ..., December = day 349.5) and linearly interpolated to days 1-365;
#         days before mid-January and after mid-December are interpolated between December and
#         January, as the seasonal cycle is periodic. CPB timings are days of the year on this
#         interpolated daily scale, estimates rather than observed dates.
MONTH_MID_DAY <- cumsum(c(0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30)) +
  c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31) / 2
calculate_cpb <- function(monthly_biomass, months = 1:12) {
  # Safety check: at least 8 months. Not a data-selection rule: after averaging
  # within a polygon-decade every curve has >= 9 months, so this never triggers.
  if(length(monthly_biomass) < 8 || sum(!is.na(monthly_biomass)) < 8) {
    return(list(CPB25 = NA, CPB50 = NA, CPB75 = NA, duration = NA, amplitude = NA, peak_month = NA))
  }
  
  # Daily interpolation from mid-month values; the last month before and the first month after
  # the year are added so that the year ends wrap around (a month without data is left out)
  ok <- !is.na(monthly_biomass)
  x <- MONTH_MID_DAY[months[ok]]
  y <- monthly_biomass[ok]
  daily_biomass <- approx(
    x = c(x[length(x)] - 365, x, x[1] + 365),
    y = c(y[length(y)], y, y[1]),
    xout = 1:365
  )$y
  
  # Remove negative values from interpolation artifacts
  daily_biomass[daily_biomass < 0] <- 0
  
  # Calculate cumulative biomass
  cumulative_biomass <- cumsum(daily_biomass)
  total_biomass <- sum(daily_biomass)
  
  if(total_biomass == 0 || is.na(total_biomass)) {
    return(list(CPB25 = NA, CPB50 = NA, CPB75 = NA, duration = NA, amplitude = NA, peak_month = NA))
  }
  
  cumulative_proportion <- cumulative_biomass / total_biomass
  
  # Find CPB percentiles (day of year on the interpolated daily scale)
  day_of_year <- 1:365
  cpb25_day <- day_of_year[which.min(abs(cumulative_proportion - 0.25))]
  cpb50_day <- day_of_year[which.min(abs(cumulative_proportion - 0.50))]
  cpb75_day <- day_of_year[which.min(abs(cumulative_proportion - 0.75))]
  
  # Duration = time span between 25th and 75th percentile
  duration <- cpb75_day - cpb25_day
  
  # Peak month (largest monthly value; differs from CPB50) and amplitude = max - min
  peak_month <- months[which.max(monthly_biomass)]
  amplitude <- max(monthly_biomass, na.rm = TRUE) - min(monthly_biomass, na.rm = TRUE)
  
  list(CPB25 = cpb25_day, CPB50 = cpb50_day, CPB75 = cpb75_day,
       duration = duration, amplitude = amplitude, peak_month = peak_month)
}

# Timing metrics of one seasonal curve from calculate_cpb(); for SST only the amplitude and the peak
# month (temperature does not accumulate like biomass; SST timing from polygon_warm_period())
curve_timing <- function(variable, curve, months) {
  m <- calculate_cpb(curve, months)
  if (variable == "SST") m[c("amplitude", "peak_month")] else m
}

# Daily values of a monthly seasonal curve, interpolated as in calculate_cpb() (mid-month placement,
# year ends wrapped)
daily_curve <- function(values, months = 1:12) {
  ok <- !is.na(values)
  x <- MONTH_MID_DAY[months[ok]]
  y <- values[ok]
  approx(c(x[length(x)] - 365, x, x[1] + 365), c(y[length(y)], y, y[1]), xout = 1:365)$y
}

# Warm period of an SST seasonal curve: the days with SST above a fixed temperature, so that its start
# and end follow the shift in the seasonal timing of temperatures (Burrows et al. 2011, Science 334:
# 652-655; Poloczanska et al. 2013, Nature Climate Change 3: 919-925). start = first day the daily
# curve rises to the threshold, end = first day it falls below it again, midpoint = mean of start and
# end, length = days at or above the threshold (all on the daily scale of calculate_cpb()).
calculate_warm_period <- function(values, months, threshold) {
  if (sum(!is.na(values)) < 8) return(list(warm_start = NA, warm_mid = NA, warm_end = NA, warm_length = NA))
  d <- daily_curve(values, months)
  up <- which(d[-365] < threshold & d[-1] >= threshold) + 1
  down <- which(d[-365] >= threshold & d[-1] < threshold) + 1
  start <- if (length(up)) up[1] else NA
  end <- if (length(down)) down[length(down)] else NA
  list(warm_start = start, warm_mid = (start + end) / 2, warm_end = end, warm_length = sum(d >= threshold))
}

# Warm period of each polygon and period from the SST seasonal curves (polygon_period_curves()); the
# threshold is the polygon's baseline annual mean SST (mean of the daily baseline curve), the same in
# all periods. Polygons without a baseline curve are left out.
polygon_warm_period <- function(curves, baseline = BASELINE_PERIOD) {
  thr <- curves %>% filter(Decade == baseline) %>% arrange(Name, Month) %>% group_by(Name) %>%
    summarise(warm_threshold = mean(daily_curve(Curve, Month)), .groups = "drop")
  curves %>% inner_join(thr, by = "Name") %>% arrange(Variable, Name, Decade, Month) %>%
    group_by(Variable, Name, Decade, warm_threshold) %>%
    summarise(m = list(calculate_warm_period(Curve, Month, first(warm_threshold))), .groups = "drop") %>%
    unnest_wider(m)
}
# ========== Data Processing Functions ==========
# Gap filling of monthly series: gaps of 1-2 months are filled by linear interpolation between
# the nearest observed months, along a continuous month axis within each polygon, so a gap may
# span the turn of the year. Only rows present in `data` (the retained polygon-years) can serve
# as end points; a missing year breaks the series.

vectorized_gap_fill <- function(data, value_col = "Monthly_Mean_Biomass") {
  data <- data %>%
    arrange(Name, Year, Month) %>%
    group_by(Name) %>%
    mutate(
      axis = Year * 12 + Month,
      prev_val = lag(.data[[value_col]], 1),
      next_val = lead(.data[[value_col]], 1),
      prev2_val = lag(.data[[value_col]], 2),
      next2_val = lead(.data[[value_col]], 2),
      
      # Position on the month axis of the neighbouring rows, to check that they are adjacent
      prev_axis = lag(axis, 1),
      next_axis = lead(axis, 1),
      prev2_axis = lag(axis, 2),
      next2_axis = lead(axis, 2),
      
      # Identify gap types WITH ADJACENCY CHECK
      is_single_gap = is.na(.data[[value_col]]) & 
        !is.na(prev_val) & !is.na(next_val) &
        (axis - prev_axis <= 1) & (next_axis - axis <= 1),
      
      is_two_gap_first = is.na(.data[[value_col]]) & 
        !is.na(prev_val) & 
        is.na(next_val) & !is.na(next2_val) &
        (axis - prev_axis <= 1) & (next2_axis - axis <= 2),
      
      is_two_gap_second = is.na(.data[[value_col]]) & 
        is.na(prev_val) & 
        !is.na(prev2_val) & !is.na(next_val) &
        (axis - prev2_axis <= 2) & (next_axis - axis <= 1)
    ) %>%
    ungroup()
  
  # Fill single-month gaps: mean of the two neighbours
  filled <- ifelse(
    data$is_single_gap,
    (data$prev_val + data$next_val) / 2,
    data[[value_col]]
  )
  
  # Fill two-month gaps: one third and two thirds of the way between the neighbours
  filled <- ifelse(data$is_two_gap_first,
                   data$prev_val + (data$next2_val - data$prev_val) / 3, filled)
  filled <- ifelse(data$is_two_gap_second,
                   data$prev2_val + 2 * (data$next_val - data$prev2_val) / 3, filled)
  data[[paste0(value_col, "_Filled")]] <- filled
  
  # Add fill status
  data$Fill_Status <- case_when(
    !is.na(data[[value_col]]) ~ "Original",
    !is.na(data[[paste0(value_col, "_Filled")]]) ~ "Filled",
    TRUE ~ "Missing"
  )
  
  # Clean up temporary columns
  data <- data %>%
    dplyr::select(-axis, -prev_val, -next_val, -prev2_val, -next2_val,
                  -prev_axis, -next_axis, -prev2_axis, -next2_axis,
                  -is_single_gap, -is_two_gap_first, -is_two_gap_second)
  
  return(data)
}


# Linear gap filling of the monthly table of 05_figS8_ospar_trends.R: runs of up to `max_gap`
# missing months between two values are interpolated along a continuous month axis within each
# polygon, so a run may span the turn of the year. Only rows present in `data` (the retained
# polygon-years) are used; a missing year breaks the series. Returns the filled column, in the
# order Name, Year, Month.
gap_fill_n <- function(data, value_col, max_gap) {
  data %>%
    arrange(Name, Year, Month) %>%
    group_by(Name) %>%
    mutate(axis = Year * 12 + Month, seg = cumsum(c(1, diff(axis) != 1))) %>%
    group_by(Name, seg) %>%
    mutate(v = .data[[value_col]], obs = !is.na(v), i = row_number(),
           prev_i = cummax(ifelse(obs, i, 0L)),
           next_i = rev(cummin(rev(ifelse(obs, i, .Machine$integer.max)))),
           L = next_i - prev_i - 1L,
           ok = !obs & prev_i > 0 & next_i < .Machine$integer.max & L <= max_gap,
           filled = ifelse(ok, v[pmax(prev_i, 1L)] +
                             (i - prev_i) / (L + 1) * (v[pmin(next_i, n())] - v[pmax(prev_i, 1L)]), v)) %>%
    ungroup() %>%
    pull(filled)
}

# Biomass per taxon: abundance x carbon mass, matched by taxon name (all taxa must have a carbon mass)
process_species_vectorized <- function(abundance_df, carbon_df, species_cols) {
  carbon_lookup <- setNames(carbon_df$CarbonMass, carbon_df$accepted_id)
  stopifnot(all(species_cols %in% names(carbon_lookup)))
  biomass_df <- abundance_df
  biomass_df[species_cols] <- sweep(abundance_df[species_cols], 2, carbon_lookup[species_cols], "*")
  biomass_df
}

# ========== Statistics ==========

# ========== Autocorrelation-Corrected Correlation ==========

#' Modified Chelton method for autocorrelation-corrected correlation
#' Based on Pyper & Peterman (1998), Beaugrand (2009)
#' @param X First time series vector
#' @param Y Second time series vector
#' @return List with rho, Ne, p_original, p_corrected, N
modified_chelton <- function(X, Y) {
  # Remove NA pairs
  valid_idx <- complete.cases(X, Y)
  X <- X[valid_idx]
  Y <- Y[valid_idx]
  N <- length(X)
  
  if(N < 5) {
    return(list(rho = NA, Ne = NA, p_original = NA, p_corrected = NA, N = N))
  }
  
  # Pearson correlation
  rho <- cor(X, Y)
  
  # Original p-value (standard t-test)
  t_orig <- rho * sqrt((N - 2) / (1 - rho^2))
  p_original <- 2 * pt(-abs(t_orig), df = N - 2)
  
  # Autocorrelation calculation (lag 1 to N/5)
  max_lag <- max(1, round(N / 5))
  acf_x <- acf(X, lag.max = max_lag, plot = FALSE)$acf[-1]
  acf_y <- acf(Y, lag.max = max_lag, plot = FALSE)$acf[-1]
  
  # Modified Chelton method (Pyper & Peterman 1998, eq. 1)
  acf_product <- acf_x * acf_y
  temp2 <- sum(acf_product)
  temp3 <- (1/N) + (2/N) * temp2
  Ne <- 1 / temp3
  
  # Constrain Ne
  if(Ne > N) Ne <- N
  if(Ne < 2) Ne <- 2
  
  # Corrected p-value
  t_corrected <- rho * sqrt((Ne - 2) / (1 - rho^2))
  p_corrected <- 2 * pt(-abs(t_corrected), df = Ne - 2)
  
  list(rho = rho, Ne = Ne, p_original = p_original, p_corrected = p_corrected, N = N)
}

# =============================================================================
# Mann-Kendall Z-score Functions (Bedford et al. 2020 Method)
# =============================================================================

#' Calculate MK test with Z-score using Kendall package
#' @param y Numeric vector (time series)
#' @param min_points Minimum observations required
#' @return List with S, Z, tau, p_value, var_S, n
calculate_mk_z_bedford <- function(y, min_points = MK_MIN_YEARS) {

  y <- y[!is.na(y)]  # Kendall::MannKendall drops NA as well; done here so min_points counts values
  if (length(y) < min_points) {
    return(list(
      S = NA_integer_,
      Z = NA_real_,
      tau = NA_real_,
      p_value = NA_real_,
      var_S = NA_real_,
      n = 0
    ))
  }
  
  tryCatch({
    # Kendall::MannKendall with default parameters (Bedford method)
    mk <- Kendall::MannKendall(y)
    
    S <- as.integer(mk$S)
    var_S <- as.numeric(mk$varS)
    tau <- as.numeric(mk$tau)
    p_value <- as.numeric(mk$sl)
    
    # Calculate Z from S and var_S
    Z <- S / sqrt(var_S)
    
    list(
      S = S,
      Z = Z,
      tau = tau,
      p_value = p_value,
      var_S = var_S,
      n = length(y)
    )
    
  }, error = function(e) {
    list(S = NA_integer_, Z = NA_real_, tau = NA_real_, 
         p_value = NA_real_, var_S = NA_real_, n = 0)
  })
}

#' Classify Z-scores into trend categories (Bedford 2020 style)
#' |Z| > 1.96 = "strong" (two-sided 5% level of the normal approximation)
#' @param Z Z-score value
#' @return Character vector of trend categories
classify_z <- function(Z, z_crit = qnorm(0.975)) {
  case_when(
    is.na(Z) ~ NA_character_,
    Z < -z_crit ~ "Strong decrease",
    Z < 0 ~ "Weak decrease",
    Z < z_crit ~ "Weak increase",
    TRUE ~ "Strong increase"
  )
}

# ========== Maps ==========

#' Create base polar map layer (reusable geom)
#' @param world_map_polar Transformed world map data frame
#' @param land_color Fill color for land
#' @param land_border Border color for land
#' @return ggplot geom_polygon layer
create_base_map_layer <- function(world_map_polar, 
                                  land_color = "#F2F2F2", 
                                  land_border = "#A0A0A0") {
  geom_polygon(data = world_map_polar,
               aes(x = x, y = y, group = group),
               fill = land_color, color = land_border, linewidth = 0.08)
}

# Map colours
LAND_COLOR <- "#F2F2F2"
LAND_BORDER <- "#A0A0A0"

# Define polar projection (North Polar Stereographic)
polar_crs <- "+proj=stere +lat_0=60 +lat_ts=60 +lon_0=-30 +k=1 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

# Coordinate transformation function
transform_coords <- function(lon, lat) {
  tryCatch({
    valid_idx <- !is.na(lon) & !is.na(lat) & is.finite(lon) & is.finite(lat)
    if (sum(valid_idx) == 0) {
      return(data.frame(x = numeric(0), y = numeric(0)))
    }

    coords_sf <- data.frame(lon = lon[valid_idx], lat = lat[valid_idx]) %>%
      st_as_sf(coords = c("lon", "lat"), crs = 4326) %>%
      st_transform(crs = polar_crs)

    coords_transformed <- st_coordinates(coords_sf)
    result_x <- rep(NA_real_, length(lon))
    result_y <- rep(NA_real_, length(lat))
    result_x[valid_idx] <- coords_transformed[, 1]
    result_y[valid_idx] <- coords_transformed[, 2]

    data.frame(x = result_x, y = result_y)
  }, error = function(e) {
    data.frame(x = rep(NA_real_, length(lon)), y = rep(NA_real_, length(lat)))
  })
}

# World map of the study area in the polar projection
polar_world_map <- function() {
  world_map_filtered <- tryCatch({
    map_data("world") %>%
      filter(lat >= 38 & lat <= 70 & long >= -75 & long <= 15) %>%
      filter(!is.na(lat) & !is.na(long))
  }, error = function(e) {
    cat("Error loading world map data:", e$message, "\n")
    return(NULL)
  })

  if (is.null(world_map_filtered)) {
    return(data.frame(group = numeric(0), region = character(0), x = numeric(0), y = numeric(0)))
  }

  # Merge the country polygons into one land mass, so that only coastlines are drawn
  # (no national boundaries)
  old_s2 <- suppressMessages(sf_use_s2(FALSE))
  on.exit(suppressMessages(sf_use_s2(old_s2)), add = TRUE)
  rings <- lapply(split(world_map_filtered, world_map_filtered$group), function(g) {
    m <- cbind(g$long, g$lat)
    if (nrow(m) < 3) return(NULL)
    st_polygon(list(rbind(m, m[1, ])))
  })
  land <- st_sfc(Filter(Negate(is.null), rings), crs = 4326) %>%
    st_make_valid() %>%
    st_union() %>%
    st_transform(polar_crs) %>%
    st_cast("POLYGON")
  xy <- as.data.frame(st_coordinates(land))
  xy <- xy[xy$L1 == 1, ]   # outer rings only
  data.frame(group = xy$L2, region = "land", x = xy$X, y = xy$Y, stringsAsFactors = FALSE)
}

# ========== Mann-Kendall trends by polygon (Figs 2, 3, S2 and S8) ==========

# COLOR SCHEME (based on Z-score)
Z_COLORS <- c(
  "Strong decrease" = "#08306B",
  "Weak decrease"   = "#6BAED6",
  "Weak increase"   = "#F4A582",
  "Strong increase" = "#B2182B"
)

# Mann-Kendall test of each series (one row per series, values in the list column `x`), Z class and BH-FDR
# within the panel; `keep` = identifying columns of the series
mk_by_series <- function(series, keep) {
  series %>%
    rowwise() %>%
    mutate(
      mk_result = list(calculate_mk_z_bedford(unlist(x))),
      S = mk_result$S,
      Z = mk_result$Z,
      tau = mk_result$tau,
      p_value = mk_result$p_value,
      z_class = classify_z(Z)
    ) %>%
    ungroup() %>%
    mutate(
      p_fdr = p.adjust(p_value, method = "BH"),
      sig_raw = !is.na(p_value) & p_value < 0.05,
      sig_fdr = !is.na(p_fdr)   & p_fdr   < 0.05,
      trend_sig = ifelse(sig_raw, "Significant", "Not significant")
    ) %>%
    dplyr::select(all_of(keep), S, Z, tau, p_value, p_fdr, z_class, sig_raw, sig_fdr, trend_sig)
}

# Seasonal (or annual) series of each polygon: one value per year in `biomass_col`
calculate_seasonal_mk_z <- function(data, biomass_col, season_filter) {
  data %>%
    filter(Season == season_filter) %>%
    group_by(Name) %>%
    filter(n() >= MK_MIN_YEARS) %>%   # Mann-Kendall only for polygons with >= MK_MIN_YEARS analysed years
    arrange(Year) %>%
    summarise(x = list(.data[[biomass_col]]), n_years = n(), .groups = "drop") %>%
    mutate(Season = season_filter) %>%
    mk_by_series(c("Name", "Season", "n_years"))
}

# Series with Z < 0 / Z > 0, of which significant (p < 0.05) and FDR-significant (q < 0.05)
mk_counts <- function(d, group, series) data.frame(
  Group = group, Series = series, n_series = sum(!is.na(d$Z)),
  n_decrease = sum(d$Z < 0, na.rm = TRUE), n_decrease_sig = sum(d$Z < 0 & d$sig_raw, na.rm = TRUE),
  n_decrease_fdr = sum(d$Z < 0 & d$sig_fdr, na.rm = TRUE),
  n_increase = sum(d$Z > 0, na.rm = TRUE), n_increase_sig = sum(d$Z > 0 & d$sig_raw, na.rm = TRUE),
  n_increase_fdr = sum(d$Z > 0 & d$sig_fdr, na.rm = TRUE))

# Z colour bar (Bedford 2020 style); `height` = tile height, `margin_top` = upper plot margin
z_colour_bar <- function(height = 0.3, margin_top = 3) {
  legend_data <- data.frame(
    x = 1:4,
    cat = factor(names(Z_COLORS), levels = names(Z_COLORS))
  )
  ggplot(legend_data, aes(x = x, y = 1, fill = cat)) +
    geom_tile(width = 1, height = height) +
    scale_fill_manual(values = Z_COLORS, drop = FALSE) +
    scale_x_continuous(breaks = c(0.5, 1.5, 2.5, 3.5, 4.5),
                       labels = c("", "-1.96", "0", "1.96", ""),
                       limits = c(0.1, 4.5), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.7, 1.3), expand = c(0, 0)) +
    annotate("text", x = 0.4, y = 1, label = "Z",
             fontface = "italic", size = 3.5, hjust = 1, family = "Arial") +
    theme_void(base_family = "Arial") +
    theme(
      legend.position = "none",
      axis.text.x = element_text(size = 9, face = "bold"),
      plot.margin = margin(margin_top, 20, 3, 20)
    )
}

# Map of the polygon Z classes with significance dots; `polygons` = sf polygons in polar_crs,
# `world_map_polar` = polar_world_map()
create_spatial_map_z <- function(mk_data, group_label, period_label, polygons, world_map_polar) {

  plot_data <- mk_data %>%
    mutate(z_class = factor(z_class,
                            levels = c("Strong decrease", "Weak decrease",
                                      "Weak increase", "Strong increase")))

  spatial_data <- polygons %>%
    left_join(plot_data, by = "Name")

  # Two-line title: group name + period
  title_text <- paste0(group_label, "\n(", period_label, ")")

  p <- ggplot() +
    geom_polygon(data = world_map_polar,
                 aes(x = x, y = y, group = group),
                 fill = LAND_COLOR, color = LAND_BORDER, linewidth = 0.08) +
    geom_sf(data = spatial_data, aes(fill = z_class),
            color = "white", linewidth = 0.15) +
    scale_fill_manual(values = Z_COLORS, na.value = "gray95", drop = FALSE) +
    coord_sf(crs = polar_crs, expand = FALSE) +
    labs(title = title_text) +
    theme_void(base_family = "Arial") +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 9, face = "bold", hjust = 0.5,
                               margin = margin(b = 2), lineheight = 1.1),
      plot.margin = margin(2, 2, 2, 2)
    )

  # High significance (p < 0.01)
  sig_high <- spatial_data %>%
    filter(!is.na(p_value) & p_value < 0.01) %>%
    st_centroid()

  # Low significance (0.01 <= p < 0.05)
  sig_low <- spatial_data %>%
    filter(!is.na(p_value) & p_value >= 0.01 & p_value < 0.05) %>%
    st_centroid()

  # Add high significance markers (black filled with light grey border)
  if(nrow(sig_high) > 0) {
    p <- p + geom_sf(data = sig_high, color = "#D3D3D3",
                     size = 1.5, shape = 21, fill = "black", stroke = 0.45, show.legend = FALSE)
  }

  # Add low significance markers (white filled with light grey border)
  if(nrow(sig_low) > 0) {
    p <- p + geom_sf(data = sig_low, color = "black",
                     size = 1.65, shape = 21, fill = "#D3D3D3", stroke = 0.45, show.legend = FALSE)
  }

  return(p)
}

# Six seasonal maps (Figs 3 and S8): productive season (a-c) above, rest of the year (d-f) below,
# for total biomass, dominant crustaceans and remaining taxa. Each mk_* table holds both seasons
# (calculate_seasonal_mk_z).
seasonal_mk_maps <- function(mk_total, mk_crust, mk_others, polygons, world_map_polar) {
  season_map <- function(mk_data, season, group_label, period_label) {
    create_spatial_map_z(mk_data %>% filter(Season == season), group_label, period_label,
                         polygons, world_map_polar)
  }
  wrap_plots(season_map(mk_total,  "productive", "Total biomass",        "May-Sep"),
             season_map(mk_crust,  "productive", "Dominant crustaceans", "May-Sep"),
             season_map(mk_others, "productive", "Remaining taxa",       "May-Sep"),
             season_map(mk_total,  "rest",       "Total biomass",        "Oct-Apr"),
             season_map(mk_crust,  "rest",       "Dominant crustaceans", "Oct-Apr"),
             season_map(mk_others, "rest",       "Remaining taxa",       "Oct-Apr"),
             ncol = 3, byrow = TRUE) /
    z_colour_bar() +
    plot_layout(heights = unit(c(1, 0.8), c("null", "cm"))) +
    plot_annotation(tag_levels = list(c('a', 'b', 'c', 'd', 'e', 'f', ''))) &
    theme(plot.tag = element_text(size = 12, face = "bold"))
}

# =============================================================================
# Polygon anomalies; the Supplementary tables are written by 03_si_tables.R. Each
# polygon is compared with its own monthly climatology (O'Brien et al. 2013,
# ICES CRR 318, section 2.1), so that differences in which polygons were sampled
# in a year do not enter the basin values. Biomass is averaged on the log10(x + 1)
# scale within polygons (month -> year -> period, i.e. geometric means; Bedford
# et al. 2020) and combined across polygons with the mean. SST and the
# crustacean share stay on the original scale.
# =============================================================================

# Scale of the anomalies: "log1p" = log10(x + 1) (biomass), "log" = log10(x) (MLD),
# "none" = original units (SST, crustacean share)
to_scale <- function(x, scale) {
  scale <- rep_len(scale, length(x)); i <- scale == "log1p"; j <- scale == "log"
  x[i] <- log10(x[i] + 1); x[j] <- log10(x[j]); x
}
from_scale <- function(z, scale) {
  scale <- rep_len(scale, length(z)); i <- scale == "log1p"; j <- scale == "log"
  z[i] <- 10^z[i] - 1; z[j] <- 10^z[j]; z
}
# Change between two values on the transformed scale: log scales 100 * (10^(z2 - z1) - 1) %
# (ratio of geometric means), original scale z2 - z1 (degC, percentage points)
scale_change <- function(z1, z2, scale) {
  d <- z2 - z1; i <- rep_len(scale, length(d)) != "none"; d[i] <- 100 * (10^d[i] - 1); d
}

# Monthly anomalies in long format. `vars` is a named vector of base_monthly columns
# (names become `Variable`). l = x on `scale`; clim = mean of l over all years (1958-2021)
# for that polygon and month; a = l - clim.
monthly_anomalies <- function(data, vars, scale = "log1p") {
  data %>%
    dplyr::select(Name, Year, Month, all_of(unname(vars))) %>%
    pivot_longer(all_of(unname(vars)), names_to = "col", values_to = "value") %>%
    filter(!is.na(value)) %>%
    mutate(Variable = names(vars)[match(col, vars)], Decade = assign_decade(Year),
           scale = scale, l = to_scale(value, scale)) %>%
    group_by(Variable, Name, Month) %>%
    mutate(clim = mean(l), a = l - clim) %>%
    ungroup() %>%
    dplyr::select(Variable, Name, Year, Month, Decade, scale, value, clim, a)
}

# Season climatology of each polygon: mean over `months` of the polygon x month climatology
polygon_season_climatology <- function(anom, months = 1:12) {
  anom %>%
    filter(Month %in% months) %>%
    distinct(Variable, Name, Month, clim) %>%
    group_by(Variable, Name) %>% summarise(C = mean(clim), .groups = "drop")
}

# Basin yearly anomaly series: mean anomaly of each polygon-year (restricted to `months`),
# then the mean across the polygons sampled that year. C = mean across polygons of the
# polygon season climatology; yearly value in the original units = from_scale(C + a).
basin_anomaly_series <- function(anom, months = 1:12) {
  C <- polygon_season_climatology(anom, months) %>%
    group_by(Variable) %>% summarise(C = mean(C), .groups = "drop")
  anom %>%
    filter(Month %in% months) %>%
    group_by(Variable, scale, Name, Year) %>% summarise(a = mean(a), .groups = "drop") %>%
    group_by(Variable, scale, Year) %>% summarise(a = mean(a), n_polygons = n(), .groups = "drop") %>%
    left_join(C, by = "Variable") %>%
    mutate(Decade = assign_decade(Year))
}

# Value of each polygon and period: mean over the months of each polygon-year (restricted to
# `months`) of the anomaly, then over the years of the period, plus the polygon season
# climatology (z = C + a; level = from_scale(z), the geometric mean for biomass); periods with
# fewer than `min_years` analysed years are dropped.
# Change between periods: scale_change(z1, z2, scale).
polygon_period_anomaly <- function(anom, months = 1:12, min_years = PERIOD_MIN_YEARS) {
  anom %>%
    filter(Month %in% months) %>%
    group_by(Variable, scale, Name, Decade, Year) %>% summarise(a = mean(a), .groups = "drop") %>%
    group_by(Variable, scale, Name, Decade) %>% summarise(a = mean(a), n_years = n(), .groups = "drop") %>%
    filter(n_years >= min_years) %>%
    left_join(polygon_season_climatology(anom, months), by = c("Variable", "Name")) %>%
    mutate(z = C + a, level = from_scale(z, scale))
}

# Seasonal curve of each polygon and period: mean of each month over the analysed years of the
# period, for periods with >= `min_years` analysed years; a month without data in the period is
# left out (calculate_cpb interpolates). original = FALSE: mean on the anomaly scale,
# back-transformed (biomass: geometric mean, 10^mean(log10(x + 1)) - 1). original = TRUE: arithmetic
# mean on the original scale (seasonal curves of Fig. 4e-h and S3a-h, and phenology: CPB accumulates
# biomass, Mackas et al. 2012); SST (scale "none") is the same either way.
# Phenology metrics of the original-scale curves from curve_timing(): CPB for biomass; for SST the
# warm period (polygon_warm_period()).
polygon_period_curves <- function(anom, min_years = PERIOD_MIN_YEARS, original = FALSE) {
  anom %>%
    group_by(Variable, Name, Decade) %>% filter(n_distinct(Year) >= min_years) %>%
    group_by(Variable, Name, Decade, Month) %>%
    summarise(Curve = if (original && first(scale) != "none") mean(value) else from_scale(first(clim) + mean(a), first(scale)),
              n_years = n(), .groups = "drop")
}
polygon_curve_phenology <- function(curves) {
  curves %>%
    arrange(Variable, Name, Decade, Month) %>%
    group_by(Variable, Name, Decade) %>%
    summarise(n_months = n(), m = list(curve_timing(first(Variable), Curve, Month)),
              .groups = "drop") %>%
    unnest_wider(m)
}

# Basin seasonal curve per period (display): month-wise median and quartiles across polygons
# of the polygon seasonal curves (polygon_period_curves())
median_period_curves <- function(curves) {
  curves %>%
    group_by(Variable, Decade, Month) %>%
    summarise(Q1 = unname(quantile(Curve, 0.25)), Q3 = unname(quantile(Curve, 0.75)),
              Curve = median(Curve), n_polygons = n(), .groups = "drop")
}
