# CPR_Zoobiomass_analysis_functions.R
# Common functions for CPR biomass analysis
# Author: Meiping Feng
# Date: 2026-03-28

# ========== Text and Memory Management Functions ==========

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

# Memory management function
cleanup_memory <- function(objects_to_remove = NULL, pattern = NULL) {
  if (!is.null(objects_to_remove)) {
    suppressWarnings(rm(list = objects_to_remove, envir = .GlobalEnv))
  }
  if (!is.null(pattern)) {
    obj_list <- ls(envir = .GlobalEnv, pattern = pattern)
    suppressWarnings(rm(list = obj_list, envir = .GlobalEnv))
  }
  invisible(gc(verbose = FALSE))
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
  case_when(
    decade == "1958-1970" ~ 1964,
    decade == "1971-1980" ~ 1975,
    decade == "1981-1990" ~ 1985,
    decade == "1991-2000" ~ 1995,
    decade == "2001-2010" ~ 2005,
    decade == "2011-2021" ~ 2016,
    TRUE ~ NA_real_
  )
}

assign_season <- function(month, grow_months = 5:9) {
  ifelse(month %in% grow_months, "grow", "nongrow")
}

# ========== Phenology Analysis Functions ==========

# Calculate Cumulative Percentile of Biomass (CPB) and related phenology metrics
# Input: monthly_biomass - vector of 12 monthly biomass values (one per month)
#        months - vector of month numbers (default 1:12)
# Output: list containing CPB25, CPB50, CPB75, COG, Duration, Amplitude, and seasonal metrics
# Method: Uses linear interpolation to convert 12 monthly values to 365 daily values
#         following expert recommendation (uniformly distributed time scale)
calculate_cpb <- function(monthly_biomass, months = 1:12) {
  # Data quality check: require at least 8 months
  if(length(monthly_biomass) < 8 || sum(!is.na(monthly_biomass)) < 8) {
    return(list(
      CPB25 = NA, CPB50 = NA, CPB75 = NA, 
      COG = NA, 
      duration = NA, 
      amplitude = NA, 
      peak_month = NA, 
      min_month = NA,
      grow_total_biomass = NA,
      nongrow_total_biomass = NA,
      seasonal_difference = NA
    ))
  }
  
  # Daily interpolation using uniform time scale (1-12 months → 365 days)
  # This follows expert recommendation for consistent temporal weighting
  daily_biomass <- approx(
    x = months,                        # Input: month numbers (1, 2, ..., 12)
    y = monthly_biomass,               # Input: monthly biomass values
    xout = seq(1, 12, length.out = 365), # Output: 365 evenly-spaced points
    rule = 2                           # Extend beyond range if needed
  )$y
  
  # Remove negative values from interpolation artifacts
  daily_biomass[daily_biomass < 0] <- 0
  
  # Calculate cumulative biomass
  cumulative_biomass <- cumsum(daily_biomass)
  total_biomass <- sum(daily_biomass)
  
  if(total_biomass == 0 || is.na(total_biomass)) {
    return(list(
      CPB25 = NA, CPB50 = NA, CPB75 = NA, COG = NA, 
      duration = NA, amplitude = NA, peak_month = NA, min_month = NA,
      grow_total_biomass = NA, nongrow_total_biomass = NA, seasonal_difference = NA
    ))
  }
  
  cumulative_proportion <- cumulative_biomass / total_biomass
  
  # Find CPB percentiles (Julian days in uniform time scale)
  julian_days <- 1:365
  cpb25_day <- julian_days[which.min(abs(cumulative_proportion - 0.25))]
  cpb50_day <- julian_days[which.min(abs(cumulative_proportion - 0.50))]
  cpb75_day <- julian_days[which.min(abs(cumulative_proportion - 0.75))]
  
  # Duration = time span between 25th and 75th percentile
  duration <- cpb75_day - cpb25_day
  
  # COG (Center of Gravity) = biomass-weighted mean month
  COG <- sum(months * monthly_biomass, na.rm = TRUE) / sum(monthly_biomass, na.rm = TRUE)
  
  # Amplitude = annual range (max - min across all months)
  peak_month <- months[which.max(monthly_biomass)]
  min_month <- months[which.min(monthly_biomass)]
  amplitude <- max(monthly_biomass, na.rm = TRUE) - min(monthly_biomass, na.rm = TRUE)
  
  # Seasonal totals for growing (May-Sep) and non-growing (Oct-Apr) seasons
  grow_idx <- months %in% 5:9
  nongrow_idx <- months %in% c(10:12, 1:4)
  
  # Sum biomass for each season (total accumulated biomass)
  grow_total_biomass <- sum(monthly_biomass[grow_idx], na.rm = TRUE)
  nongrow_total_biomass <- sum(monthly_biomass[nongrow_idx], na.rm = TRUE)
  seasonal_difference <- grow_total_biomass - nongrow_total_biomass
  
  return(list(
    CPB25 = cpb25_day,
    CPB50 = cpb50_day,
    CPB75 = cpb75_day,
    COG = COG,
    duration = duration,
    amplitude = amplitude,
    peak_month = peak_month,
    min_month = min_month,
    grow_total_biomass = grow_total_biomass,
    nongrow_total_biomass = nongrow_total_biomass,
    seasonal_difference = seasonal_difference
  ))
}
# ========== Data Processing Functions ==========
# Vectorized gap filling function for time series data

vectorized_gap_fill <- function(data, value_col = "Monthly_Mean_Biomass") {
  data <- data %>%
    arrange(Name, Year, Month) %>%
    group_by(Name, Year) %>%
    mutate(
      prev_val = lag(.data[[value_col]], 1),
      next_val = lead(.data[[value_col]], 1),
      prev2_val = lag(.data[[value_col]], 2),
      next2_val = lead(.data[[value_col]], 2),
      
      # NEW: Check if prev/next are truly adjacent (no large gaps)
      prev_month = lag(Month, 1),
      next_month = lead(Month, 1),
      prev2_month = lag(Month, 2),
      next2_month = lead(Month, 2),
      
      # Identify gap types WITH ADJACENCY CHECK
      is_single_gap = is.na(.data[[value_col]]) & 
        !is.na(prev_val) & !is.na(next_val) &
        (Month - prev_month <= 1) & (next_month - Month <= 1),
      
      is_two_gap_first = is.na(.data[[value_col]]) & 
        !is.na(prev_val) & 
        is.na(next_val) & !is.na(next2_val) &
        (Month - prev_month <= 1) & (next2_month - Month <= 2),
      
      is_two_gap_second = is.na(.data[[value_col]]) & 
        is.na(prev_val) & 
        !is.na(prev2_val) & !is.na(next_val) &
        (Month - prev2_month <= 2) & (next_month - Month <= 1)
    ) %>%
    ungroup()
  
  # Fill single gaps (unchanged)
  data[[paste0(value_col, "_Filled")]] <- ifelse(
    data$is_single_gap,
    (data$prev_val + data$next_val) / 2,
    data[[value_col]]
  )
  
  # Fill two-month gaps (unchanged)
  data <- data %>%
    group_by(Name, Year) %>%
    mutate(
      temp_filled = .data[[paste0(value_col, "_Filled")]],
      temp_filled = ifelse(
        is_two_gap_first,
        prev_val + (next2_val - prev_val) / 3,
        temp_filled
      ),
      temp_filled = ifelse(
        is_two_gap_second,
        prev2_val + 2 * (next_val - prev2_val) / 3,
        temp_filled
      )
    ) %>%
    ungroup()
  
  data[[paste0(value_col, "_Filled")]] <- data$temp_filled
  
  # Add fill status
  data$Fill_Status <- case_when(
    !is.na(data[[value_col]]) ~ "Original",
    !is.na(data[[paste0(value_col, "_Filled")]]) ~ "Filled",
    TRUE ~ "Missing"
  )
  
  # Clean up temporary columns
  data <- data %>%
    dplyr::select(-prev_val, -next_val, -prev2_val, -next2_val,
                  -prev_month, -next_month, -prev2_month, -next2_month,
                  -is_single_gap, -is_two_gap_first, -is_two_gap_second, -temp_filled)
  
  return(data)
}


# Efficient species processing with dual-layer verification
# Layer 1: ORDER-BASED sequence alignment check
# Layer 2: NAME-BASED calculation with full verification
process_species_vectorized <- function(abundance_df, carbon_df, species_cols) {
  
  # ===== LAYER 1: ORDER-BASED SEQUENCE VERIFICATION =====
  species_in_ABdata <- species_cols
  species_in_Carbon <- as.character(carbon_df$accepted_id)
  
  # Length check
  length_match <- length(species_in_ABdata) == length(species_in_Carbon)
  
  # Exact sequence check
  order_match <- identical(species_in_ABdata, species_in_Carbon)
  
  # Detailed difference analysis if not matched
  differences <- list()
  if(!order_match) {
    # Find species in ABdata but not in Carbon
    only_in_AB <- setdiff(species_in_ABdata, species_in_Carbon)
    # Find species in Carbon but not in ABdata
    only_in_Carbon <- setdiff(species_in_Carbon, species_in_ABdata)
    # Find misaligned positions (species exists in both but different order)
    common_species <- intersect(species_in_ABdata, species_in_Carbon)
    if(length(common_species) > 0) {
      position_mismatches <- data.frame(
        species = character(),
        ABdata_position = integer(),
        Carbon_position = integer(),
        stringsAsFactors = FALSE
      )
      for(sp in head(common_species, 10)) {  # Show first 10 misalignments
        ab_pos <- which(species_in_ABdata == sp)
        carbon_pos <- which(species_in_Carbon == sp)
        if(ab_pos != carbon_pos) {
          position_mismatches <- rbind(position_mismatches, 
                                       data.frame(species = sp, 
                                                  ABdata_position = ab_pos, 
                                                  Carbon_position = carbon_pos))
        }
      }
    } else {
      position_mismatches <- NULL
    }
    
    differences <- list(
      only_in_ABdata = only_in_AB,
      only_in_Carbon = only_in_Carbon,
      position_mismatches = position_mismatches
    )
  }
  
  # Print Layer 1 results
  cat("\n========================================\n")
  cat("=== LAYER 1: ORDER-BASED VERIFICATION ===\n")
  cat("========================================\n")
  cat("ABdata species count:", length(species_in_ABdata), "\n")
  cat("CarbonMass species count:", length(species_in_Carbon), "\n")
  cat("Length match:", ifelse(length_match, "✓ YES", "✗ NO"), "\n")
  cat("Order match:", ifelse(order_match, "✓ PERFECTLY ALIGNED", "✗ NOT ALIGNED"), "\n")
  
  if(!order_match) {
    cat("\n--- Alignment Issues Detected ---\n")
    if(length(differences$only_in_ABdata) > 0) {
      cat("Species in ABdata but NOT in CarbonMass:", 
          length(differences$only_in_ABdata), "\n")
      cat("  First 5:", paste(head(differences$only_in_ABdata, 5), collapse = ", "), "\n")
    }
    if(length(differences$only_in_Carbon) > 0) {
      cat("Species in CarbonMass but NOT in ABdata:", 
          length(differences$only_in_Carbon), "\n")
      cat("  First 5:", paste(head(differences$only_in_Carbon, 5), collapse = ", "), "\n")
    }
    if(!is.null(differences$position_mismatches) && nrow(differences$position_mismatches) > 0) {
      cat("\nPosition misalignments (first 5):\n")
      print(head(differences$position_mismatches, 5))
    }
    cat("\n⚠ WARNING: Proceeding with NAME-BASED calculation (Layer 2)\n")
  } else {
    cat("\n✓ Species sequences perfectly aligned - optimal data structure confirmed\n")
  }
  
  # ===== LAYER 2: NAME-BASED CALCULATION & VERIFICATION =====
  # Create carbon lookup (NAME-BASED, order-independent)
  carbon_lookup <- setNames(carbon_df$CarbonMass, carbon_df$accepted_id)
  
  # Species coverage analysis
  species_in_carbon <- species_cols %in% names(carbon_lookup)
  matched_species <- species_cols[species_in_carbon]
  unmatched_species <- species_cols[!species_in_carbon]
  
  cat("\n========================================\n")
  cat("=== LAYER 2: NAME-BASED CALCULATION ===\n")
  cat("========================================\n")
  cat("Total species for calculation:", length(species_cols), "\n")
  cat("Matched in CarbonMass:", length(matched_species), 
      "(", round(length(matched_species)/length(species_cols)*100, 1), "%)\n")
  
  if(length(unmatched_species) > 0) {
    cat("⚠ Unmatched species:", length(unmatched_species), "\n")
    cat("  First 5 unmatched:", paste(head(unmatched_species, 5), collapse = ", "), "\n")
  }
  
  # Execute vectorized multiplication (NAME-BASED matching)
  biomass_df <- abundance_df
  biomass_df[matched_species] <- sweep(
    abundance_df[matched_species], 
    2, 
    carbon_lookup[matched_species],
    "*"
  )
  
  # Set unmatched species to NA
  if(length(unmatched_species) > 0) {
    biomass_df[unmatched_species] <- NA
  }
  
  # Full calculation verification (all species, not sampling)
  cat("\n--- Full Calculation Verification ---\n")
  verification_failed <- 0
  failed_species <- character()
  
  for(sp in matched_species) {
    expected <- abundance_df[[sp]] * carbon_lookup[sp]
    actual <- biomass_df[[sp]]
    if(!isTRUE(all.equal(expected, actual, tolerance = 1e-10))) {
      verification_failed <- verification_failed + 1
      failed_species <- c(failed_species, sp)
    }
  }
  
  if(verification_failed == 0) {
    cat("✓ ALL", length(matched_species), "species calculations VERIFIED CORRECT\n")
  } else {
    cat("✗ CALCULATION ERRORS DETECTED:", verification_failed, "species failed\n")
    cat("  Failed species:", paste(head(failed_species, 5), collapse = ", "), "\n")
  }
  
  cat("\n========================================\n")
  cat("=== DUAL-LAYER VERIFICATION COMPLETE ===\n")
  cat("========================================\n\n")
  
  # Return results with verification details
  return(list(
    biomass = biomass_df,
    order_verification = list(
      length_match = length_match,
      order_match = order_match,
      differences = differences
    ),
    matched = length(matched_species),
    unmatched = unmatched_species,
    verification_passed = (verification_failed == 0),
    calculation_errors = verification_failed
  ))
}

# Data validation function
validate_data_integrity <- function(abundance_data, carbon_mass_data, sample_data) {
  results <- list()
  
  # Check species correspondence
  species_cols <- names(abundance_data)[9:ncol(abundance_data)]
  species_in_carbon <- as.character(carbon_mass_data$accepted_id)
  results$species_match <- all(species_cols %in% species_in_carbon)
  results$n_species <- length(species_cols)
  
  # Check zero abundance
  results$zero_samples <- sum(rowSums(abundance_data[, species_cols], na.rm = TRUE) == 0)
  results$zero_species <- sum(colSums(abundance_data[, species_cols], na.rm = TRUE) == 0)
  
  # Check NA coordinates
  results$na_coords <- sum(is.na(sample_data$Longitude) | is.na(sample_data$Latitude))
  
  # Print summary
  cat("\n=== DATA INTEGRITY CHECK ===\n")
  cat("Species match:", results$species_match, "\n")
  cat("Total species:", results$n_species, "\n")
  cat("Zero abundance samples:", results$zero_samples, "\n")
  cat("Zero abundance species:", results$zero_species, "\n")
  cat("Missing coordinates:", results$na_coords, "\n")
  cat("===========================\n\n")
  
  return(results)
}

# ========== 6C10 Grid Layout Functions ==========

# Safe function to add Row/Col based on polygon Name
add_row_col_safe <- function(data) {
  if(!"Name" %in% names(data)) {
    stop("Data must contain 'Name' column")
  }
  
  # Only add if not already present
  if(!all(c("Row", "Col") %in% names(data))) {
    data <- data %>%
      dplyr::filter(!is.na(Name), Name != "", nchar(as.character(Name)) >= 2) %>%
      dplyr::mutate(
        Row = match(substr(Name, 1, 1), LETTERS[1:6]),
        Col = 11 - as.numeric(substr(Name, 2, nchar(Name)))
      ) %>%
      dplyr::filter(!is.na(Row), !is.na(Col), Row >= 1, Row <= 6, Col >= 1, Col <= 10)
  }
  
  # Ensure it's a data.frame
  as.data.frame(data)
}

# Create empty 6C10 grid structure
create_6x10_grid <- function() {
  expand.grid(Row = 1:6, Col = 1:10) %>%
    dplyr::mutate(
      Name = paste0(LETTERS[Row], 11 - Col)
    )
}

# ========== Trend Calculation Functions ==========

# Safe linear regression
safe_lm_trend <- function(y, x, min_points = 2) {
  if(length(y) < min_points || all(is.na(y))) {
    return(list(slope = NA_real_, intercept = NA_real_, 
                p_value = NA_real_, r_squared = NA_real_))
  }
  
  tryCatch({
    model <- lm(y ~ x)
    list(
      slope = coef(model)[2],
      intercept = coef(model)[1],
      p_value = summary(model)$coefficients[2, 4],
      r_squared = summary(model)$r.squared
    )
  }, error = function(e) {
    list(slope = NA_real_, intercept = NA_real_, 
         p_value = NA_real_, r_squared = NA_real_)
  })
}

# Robust linear regression
safe_rlm_trend <- function(y, x, min_points = 2) {
  if(length(y) < min_points || all(is.na(y))) {
    return(list(slope = NA_real_, intercept = NA_real_, 
                p_value = NA_real_, r_squared = NA_real_))
  }
  
  tryCatch({
    model <- MASS::rlm(y ~ x)
    se <- summary(model)$coefficients[2, 2]
    t_stat <- coef(model)[2] / se
    df <- length(y) - 2
    p_val <- 2 * pt(abs(t_stat), df = df, lower.tail = FALSE)
    
    list(
      slope = coef(model)[2],
      intercept = coef(model)[1],
      p_value = p_val,
      r_squared = cor(y, predict(model), use = "complete.obs")^2
    )
  }, error = function(e) {
    list(slope = NA_real_, intercept = NA_real_, 
         p_value = NA_real_, r_squared = NA_real_)
  })
}

# Mann-Kendall with Sen's slope (OPTIMIZED VERSION)
safe_mk_trend <- function(y, x, min_points = 3) {
  # Check if trend package is available
  if(!requireNamespace("trend", quietly = TRUE)) {
    stop("Please install the 'trend' package: install.packages('trend')")
  }
  
  if(length(y) < min_points || all(is.na(y))) {
    return(list(tau = NA_real_, p_value = NA_real_, 
                sen_slope = NA_real_, n_points = 0))
  }
  
  tryCatch({
    # Mann-Kendall test
    mk_result <- Kendall::MannKendall(y)
    
    # Sen's slope using optimized trend package
    sen_result <- trend::sens.slope(y)
    
    list(
      tau = as.numeric(mk_result$tau),
      p_value = as.numeric(mk_result$sl),
      sen_slope = as.numeric(sen_result$estimates),  # Extract slope estimate
      n_points = length(y)
    )
  }, error = function(e) {
    list(tau = NA_real_, p_value = NA_real_, 
         sen_slope = NA_real_, n_points = 0)
  })
}

# Calculate decadal trends
calculate_decadal_trends <- function(data, season_name) {
  data %>%
    add_row_col_safe() %>%
    group_by(Name, Row, Col) %>%
    filter(n() >= 2) %>%  # Minimum 2 decades
    summarise(
      n_decades = n(),
      ols_slope = safe_lm_trend(Log_Decade_Bio, Decade_Midpoint)$slope,
      ols_p_value = safe_lm_trend(Log_Decade_Bio, Decade_Midpoint)$p_value,
      rlm_slope = safe_rlm_trend(Log_Decade_Bio, Decade_Midpoint)$slope,
      rlm_p_value = safe_rlm_trend(Log_Decade_Bio, Decade_Midpoint)$p_value,
      .groups = "drop"
    ) %>%
    mutate(Season = season_name)
}

# ========== 6C10 Visualization Grid Functions ==========

# Generic 6x10 visualization grid creator
create_6x10_plot_grid <- function(
    data_source,           # Data frame with Name, Row, Col columns
    plot_function,         # Function to create individual plot: f(polygon_name, row, col, ...)
    empty_plot_function = NULL,  # Function for empty cells, if NULL use default
    ...                    # Additional arguments passed to plot_function
) {
  
  # Get unique polygons with positions
  if("Row" %in% names(data_source) && "Col" %in% names(data_source)) {
    polygons <- data_source %>%
      dplyr::select(Name, Row, Col) %>%
      dplyr::distinct()
  } else {
    polygons <- data_source %>%
      add_row_col_safe() %>%
      dplyr::select(Name, Row, Col) %>%
      dplyr::distinct()
  }
  
  # Default empty plot function
  if(is.null(empty_plot_function)) {
    empty_plot_function <- function(row, col) {
      ggplot2::ggplot() + 
        ggplot2::theme_void() +
        ggplot2::labs(title = paste0(LETTERS[row], 11-col)) +
        ggplot2::theme(
          plot.title = ggplot2::element_text(size = 7, hjust = 0.5, color = "gray70"),
          panel.border = ggplot2::element_rect(color = "gray80", fill = NA, linewidth = 0.3),
          panel.background = ggplot2::element_rect(fill = "#F5F5F5", color = NA)
        )
    }
  }
  
  # Create plot list
  plot_list <- list()
  
  for(row in 1:6) {
    for(col in 1:10) {
      poly_info <- polygons %>% 
        dplyr::filter(Row == row, Col == col)
      
      if(nrow(poly_info) > 0) {
        # Create plot for existing polygon
        plot_list[[paste0(row, "_", col)]] <- 
          plot_function(poly_info$Name[1], row, col, ...)
      } else {
        # Create empty plot
        plot_list[[paste0(row, "_", col)]] <- 
          empty_plot_function(row, col)
      }
    }
  }
  
  # Combine using patchwork
  patchwork::wrap_plots(plot_list, nrow = 6, ncol = 10)
}

# Helper function to extract polygon data for visualization
get_polygon_data <- function(
    polygon_name, 
    data_source, 
    value_column = "Log_Decade_Bio",
    time_column = "Decade_Midpoint"
) {
  data_source %>%
    dplyr::filter(Name == polygon_name) %>%
    dplyr::arrange(.data[[time_column]]) %>%
    dplyr::select(all_of(c(time_column, value_column)))
}

# ========== Trend Analysis Functions ==========

# Calculate overall annual trends with statistics
calculate_overall_annual_trends <- function(regional_annual_adequate, hTC_polygons) {
  overall_annual <- regional_annual_adequate %>%
    filter(Name %in% hTC_polygons) %>%
    group_by(Year) %>%
    summarise(
      Mean_Biomass = mean(Log_Annual_Biomass, na.rm = TRUE),
      SE_Biomass = sd(Log_Annual_Biomass, na.rm = TRUE) / sqrt(n()),
      CI_upper = Mean_Biomass + 1.96 * SE_Biomass,
      CI_lower = Mean_Biomass - 1.96 * SE_Biomass,
      n_polygons = n(),
      .groups = "drop"
    )
  
  # Calculate statistics
  annual_lm <- lm(Mean_Biomass ~ Year, data = overall_annual)
  
  list(
    data = overall_annual,
    model = annual_lm,
    slope_per_decade = coef(annual_lm)[2] * 10,
    r2 = summary(annual_lm)$r.squared,
    p_value = summary(annual_lm)$coefficients[2,4]
  )
}

# Calculate seasonal trends
calculate_seasonal_trends <- function(seasonal_annual_data, hTC_polygons, grow_months) {
  seasonal_trends <- seasonal_annual_data %>%
    filter(Name %in% hTC_polygons) %>%
    group_by(Year, Season) %>%
    summarise(
      Mean_Biomass = mean(Log_Seasonal_Biomass, na.rm = TRUE),
      SE_Biomass = sd(Log_Seasonal_Biomass, na.rm = TRUE) / sqrt(n()),
      n_polygons = n(),
      .groups = "drop"
    )
  
  grow_data <- filter(seasonal_trends, Season == "grow")
  nongrow_data <- filter(seasonal_trends, Season == "nongrow")
  
  grow_lm <- lm(Mean_Biomass ~ Year, data = grow_data)
  nongrow_lm <- lm(Mean_Biomass ~ Year, data = nongrow_data)
  
  list(
    grow_data = grow_data,
    nongrow_data = nongrow_data,
    grow_model = grow_lm,
    nongrow_model = nongrow_lm,
    grow_slope = coef(grow_lm)[2] * 10,
    nongrow_slope = coef(nongrow_lm)[2] * 10
  )
}

# ========== Stage 2 Decadal MK Analysis Functions ==========
# Calculate decadal MK trends for seasonal data
calculate_decadal_mk_trends <- function(decadal_data, min_decades = 3) {
  decadal_data %>%
    group_by(Name) %>%
    filter(n() >= min_decades) %>%
    summarise(
      n_decades = n(),
      mk_result = list(safe_mk_trend(Log_Decade_Seasonal_Biomass, Decade_Midpoint)),
      years = list(Decade_Midpoint),
      biomass = list(Log_Decade_Seasonal_Biomass),
      .groups = "drop"
    ) %>%
    unnest_wider(mk_result)
}

# ========== New moved to this file for stage 2 Analysis ==========
# Create enhanced RLM trend plot function for decadal data
create_decadal_rlm_plot <- function(polygon_name, rlm_results, season_name) {
  
  trend_data <- rlm_results %>% filter(Name == polygon_name)
  
  if(nrow(trend_data) == 0) {
    return(ggplot() + theme_void() +
             labs(title = polygon_name) +
             theme(
               plot.title = element_text(size = 7, hjust = 0.5, color = "gray60"),
               panel.border = element_rect(color = "gray85", fill = NA, linewidth = 0.3),
               panel.background = element_rect(fill = "#FAFAFA", color = NA)
             ))
  }
  
  # Enhanced color scheme based on RLM trend significance
  if(!is.na(trend_data$rlm_slope[1])) {
    if(trend_data$rlm_p_value[1] < 0.05) {
      if(trend_data$rlm_slope[1] > 0) {
        line_color <- "#B2182B"    # Dark red for significant increase
        bg_color <- "#FDDBC7"      # Light red background
        line_width <- 2.0          # Thick line for significant
      } else {
        line_color <- "#2166AC"    # Dark blue for significant decrease
        bg_color <- "#D1E5F0"      # Light blue background
        line_width <- 2.0          # Thick line for significant
      }
    } else {
      if(trend_data$rlm_slope[1] > 0) {
        line_color <- "#F4A582"    # Light red for non-significant increase
        bg_color <- "#FDDBC7"      # Same light red background
        line_width <- 1.0          # Thin line for non-significant
      } else {
        line_color <- "#92C5DE"    # Light blue for non-significant decrease
        bg_color <- "#D1E5F0"      # Same light blue background
        line_width <- 1.0          # Thin line for non-significant
      }
    }
  } else {
    line_color <- "#BDC3C7"
    bg_color <- "#F8F9FA"
    line_width <- 1.0
  }
  
  # Extract time series data from stored lists
  if(length(trend_data$decades[[1]]) > 0 && length(trend_data$biomass[[1]]) > 0) {
    plot_data <- data.frame(
      Decade_Midpoint = trend_data$decades[[1]],
      Log_Biomass = trend_data$biomass[[1]]
    )
  } else {
    return(ggplot() + theme_void() + labs(title = polygon_name))
  }
  
  # Enhanced plot aesthetics
  p <- ggplot(plot_data, aes(x = Decade_Midpoint, y = Log_Biomass)) +
    theme_minimal() +
    theme(
      panel.background = element_rect(fill = bg_color, color = NA),
      plot.title = element_text(size = 8, hjust = 0.5, face = "bold", color = "#2C3E50"),
      axis.text = element_text(size = 6, color = "#34495E"),
      axis.text.x = element_text(angle = 0),
      panel.grid = element_blank(),
      panel.border = element_rect(color = "#2C3E50", fill = NA, linewidth = 0.8),
      plot.margin = margin(2, 2, 2, 2),
      axis.ticks = element_line(color = "#2C3E50", linewidth = 0.5),
      axis.ticks.length = unit(2, "pt")
    ) +
    # Uniform gray points
    geom_point(size = 2.5, color = "#666666", alpha = 0.8) +
    # Connect points with gray line
    geom_line(linewidth = 0.6, color = "#666666", alpha = 0.6) +
    scale_x_continuous(breaks = c(1975, 2005),
                       labels = c("'75", "'05")) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 3)) +
    labs(title = polygon_name, x = NULL, y = NULL)
  
  # Add RLM trend line for ALL cases where slope exists
  if(!is.na(trend_data$rlm_slope[1])) {
    mid_year <- median(plot_data$Decade_Midpoint)
    mid_bio <- median(plot_data$Log_Biomass, na.rm = TRUE)
    intercept <- mid_bio - trend_data$rlm_slope[1] * mid_year
    
    # Add trend line with appropriate thickness
    p <- p + 
      geom_abline(intercept = intercept, 
                  slope = trend_data$rlm_slope[1],
                  color = line_color, 
                  linewidth = line_width, 
                  alpha = 0.9)
  }
  
  # Enhanced statistics annotation
  if(!is.na(trend_data$rlm_slope[1])) {
    # Significance symbols
    p_text <- case_when(
      trend_data$rlm_p_value[1] < 0.001 ~ "***",
      trend_data$rlm_p_value[1] < 0.01 ~ "**",
      trend_data$rlm_p_value[1] < 0.05 ~ "*",
      TRUE ~ "ns"
    )
    
    # Add text annotation
    p <- p + 
      annotate("text", 
               x = min(plot_data$Decade_Midpoint) + 2, 
               y = max(plot_data$Log_Biomass) * 0.95,
               label = sprintf("%.3f%s", trend_data$rlm_slope[1], p_text),
               hjust = 0, size = 2.5, color = "#2C3E50", fontface = "bold")
    
    # Add R?? if available
    if(!is.na(trend_data$rlm_r_squared[1])) {
      p <- p + annotate("text", 
                        x = min(plot_data$Decade_Midpoint) + 2, 
                        y = max(plot_data$Log_Biomass) * 0.88,
                        label = sprintf("R??=%.2f", trend_data$rlm_r_squared[1]),
                        hjust = 0, size = 2.2, color = "#7F8C8D")
    }
  }
  
  return(p)
}

# Create enhanced 6x10 grid visualization function
create_rlm_season_grid <- function(rlm_results, season_name) {
  # Add season-specific styling
  season_color <- if(season_name == "grow") "#E74C3C" else "#3498DB"
  
  grid_plot <- create_6x10_plot_grid(
    data_source = rlm_results,
    plot_function = function(name, row, col) {
      create_decadal_rlm_plot(name, rlm_results, season_name)
    }
  )
  
  # Add overall title with season styling
  grid_plot <- grid_plot + 
    plot_annotation(
      title = sprintf("%s Season Decadal Trends (Robust Linear Model)", season_name),
      theme = theme(
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5,
                                  color = season_color, margin = margin(b = 10))
      )
    )
  
  return(grid_plot)
}

# ========== Mann-Kendall Analysis Functions ==========

# Enhanced Mann-Kendall test function
perform_mk_test_enhanced <- function(y, x, min_points = 5) {
  if(length(y) < min_points || all(is.na(y))) {
    return(list(tau = NA_real_, p_value = NA_real_, n_points = 0, slope = NA_real_))
  }
  
  tryCatch({
    # Mann-Kendall test
    mk_result <- Kendall::MannKendall(y)
    
    # Sen's slope
    sen_result <- trend::sens.slope(y)
    
    list(
      tau = as.numeric(mk_result$tau),
      p_value = as.numeric(mk_result$sl),
      n_points = length(y),
      slope = as.numeric(sen_result$estimates)
    )
  }, error = function(e) {
    list(tau = NA_real_, p_value = NA_real_, n_points = 0, slope = NA_real_)
  })
}

# Calculate monthly Mann-Kendall trends
calculate_monthly_mk_trends <- function(data, min_years = 5) {
  data %>%
    filter(!is.na(Monthly_Mean_Total_Biomass_Filled), 
           Monthly_Mean_Total_Biomass_Filled > 0,
           Name %in% hTC_polygons) %>%
    group_by(Name, Month) %>%
    filter(n() >= min_years, n_distinct(Year) >= min_years) %>%
    arrange(Year) %>%
    summarise(
      mk_stats = list(perform_mk_test_enhanced(Monthly_Mean_Total_Biomass_Filled, Year)),
      n_data = n(),
      .groups = "drop"
    ) %>%
    unnest_wider(mk_stats) %>%
    filter(!is.na(tau), !is.na(p_value)) %>%
    mutate(
      trend_sig = case_when(
        p_value <= 0.05 & tau > 0 ~ "Sig_Increase",
        p_value <= 0.05 & tau < 0 ~ "Sig_Decrease", 
        p_value > 0.05 & tau > 0 ~ "NonSig_Increase",
        p_value > 0.05 & tau < 0 ~ "NonSig_Decrease",
        TRUE ~ "NonSig_Increase"
      )
    )
}

# Create MK trend heatmap
create_mk_heatmap <- function(mk_results) {
  trend_colors <- c(
    "Sig_Increase" = "#FF0000",      # Dark red
    "NonSig_Increase" = "#FFB3B3",   # Light red
    "Sig_Decrease" = "#0000FF",      # Dark blue
    "NonSig_Decrease" = "#B3B3FF"   # Light blue
  )
  
  mk_results %>%
    ggplot(aes(x = factor(Month), y = reorder(Name, desc(Name)))) +
    geom_tile(aes(fill = trend_sig), color = "white", linewidth = 0.8) +
    geom_point(
      data = filter(mk_results, p_value <= 0.05),
      color = "white", size = 2, shape = 16
    ) +
    scale_fill_manual(
      values = trend_colors, 
      name = "Trend",
      labels = c("Sig_Increase" = "Sig. Increase", 
                 "NonSig_Increase" = "Non-sig. Increase",
                 "Sig_Decrease" = "Sig. Decrease", 
                 "NonSig_Decrease" = "Non-sig. Decrease")
    ) +
    scale_x_discrete(labels = month.abb) +
    labs(x = "Month", y = "Polygon") +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "right"
    )
}


# ========== Overall Trend Analysis Functions ==========
# Calculate overall annual trends from pre-aggregated data
calculate_overall_annual_trends_simple <- function(annual_data) {
  # Assumes input data is already filtered for high confidence polygons
  overall_annual <- annual_data %>%
    group_by(Year) %>%
    summarise(
      Mean_Biomass = mean(log_annual_meanBio, na.rm = TRUE),
      SE_Biomass = sd(log_annual_meanBio, na.rm = TRUE) / sqrt(n()),
      CI_upper = Mean_Biomass + 1.96 * SE_Biomass,
      CI_lower = Mean_Biomass - 1.96 * SE_Biomass,
      n_polygons = n(),
      .groups = "drop"
    )
  
  # Calculate statistics
  annual_lm <- lm(Mean_Biomass ~ Year, data = overall_annual)
  
  list(
    data = overall_annual,
    model = annual_lm,
    slope_per_decade = coef(annual_lm)[2] * 10,
    r2 = summary(annual_lm)$r.squared,
    p_value = summary(annual_lm)$coefficients[2,4]
  )
}

# Calculate seasonal trends from pre-aggregated data

# Calculate seasonal trends from pre-aggregated data
calculate_seasonal_trends_simple <- function(grow_data, nongrow_data) {
  
  # Aggregate and filter valid data for growing season
  grow_trends <- grow_data %>%
    group_by(Year) %>%
    summarise(
      Mean_Biomass = mean(log_grow_annual_meanBio, na.rm = TRUE),
      SE_Biomass = sd(log_grow_annual_meanBio, na.rm = TRUE) / sqrt(n()),
      n_polygons = n(),
      .groups = "drop"
    ) %>%
    filter(!is.na(Mean_Biomass) & !is.nan(Mean_Biomass) & is.finite(Mean_Biomass))
  
  # Aggregate and filter valid data for non-growing season
  nongrow_trends <- nongrow_data %>%
    group_by(Year) %>%
    summarise(
      Mean_Biomass = mean(log_nongrow_annual_meanBio, na.rm = TRUE),
      SE_Biomass = sd(log_nongrow_annual_meanBio, na.rm = TRUE) / sqrt(n()),
      n_polygons = n(),
      .groups = "drop"
    ) %>%
    filter(!is.na(Mean_Biomass) & !is.nan(Mean_Biomass) & is.finite(Mean_Biomass))
  
  # Check data validity
  if(nrow(grow_trends) < 3 || nrow(nongrow_trends) < 3) {
    warning("Insufficient valid data for seasonal trend analysis (need >= 3 years)")
    return(list(
      grow_data = grow_trends,
      nongrow_data = nongrow_trends,
      grow_model = NULL,
      nongrow_model = NULL,
      grow_slope = NA,
      nongrow_slope = NA,
      error = "Insufficient data"
    ))
  }
  
  # Fit linear models with error handling
  grow_lm <- tryCatch({
    lm(Mean_Biomass ~ Year, data = grow_trends)
  }, error = function(e) {
    warning("Growing season model failed: ", e$message)
    return(NULL)
  })
  
  nongrow_lm <- tryCatch({
    lm(Mean_Biomass ~ Year, data = nongrow_trends)
  }, error = function(e) {
    warning("Non-growing season model failed: ", e$message)
    return(NULL)
  })
  
  # Extract slopes safely
  grow_slope <- if(!is.null(grow_lm)) coef(grow_lm)[2] * 10 else NA
  nongrow_slope <- if(!is.null(nongrow_lm)) coef(nongrow_lm)[2] * 10 else NA
  
  list(
    grow_data = grow_trends,
    nongrow_data = nongrow_trends,
    grow_model = grow_lm,
    nongrow_model = nongrow_lm,
    grow_slope = grow_slope,
    nongrow_slope = nongrow_slope
  )
}


# ========== New moved to this file for other Analysis ==========
# Function to create individual polygon COG plot
create_cog_cell <- function(polygon_name, row_pos, col_pos) {
  
  # Get trend data for this polygon
  polygon_trend <- polygon_cog_trends %>% 
    filter(Name == polygon_name)
  
  # Get time series data
  polygon_series <- annual_cog_by_polygon %>%
    filter(Name == polygon_name)
  
  if(nrow(polygon_trend) == 0 || nrow(polygon_series) < 5) {
    # Empty cell for insufficient data
    return(
      ggplot() + theme_void() +
        labs(title = polygon_name) +
        theme(
          plot.title = element_text(size = 7, hjust = 0.5, color = "gray60"),
          panel.border = element_rect(color = "gray85", fill = NA, linewidth = 0.3),
          panel.background = element_rect(fill = "#FAFAFA", color = NA)
        )
    )
  }
  
  # Determine background color based on COG trend direction
  cog_slope <- polygon_trend$rlm_slope[1]
  
  # Background color: green if earlier (negative), orange if later (positive)
  bg_color <- if(!is.na(cog_slope) && cog_slope < 0) "#E8F5E9" else "#FFF3E0"
  
  # Create base plot
  p <- ggplot() +
    theme_minimal() +
    theme(
      panel.background = element_rect(fill = bg_color, color = NA),
      plot.title = element_text(size = 7, hjust = 0.5, face = "bold"),
      axis.text = element_text(size = 5),
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
      plot.margin = margin(1, 1, 1, 1)
    ) +
    scale_x_continuous(breaks = seq(1960, 2020, 20)) +
    scale_y_continuous(
      limits = c(4, 8),
      breaks = c(4, 5, 6, 7, 8),
      labels = c("Apr", "May", "Jun", "Jul", "Aug")
    ) +
    labs(title = polygon_name, x = NULL, y = NULL)
  
  # Add COG points
  p <- p + geom_point(data = polygon_series,
                      aes(x = Year, y = center_gravity),
                      color = "#762A83", size = 1, alpha = 0.7)
  
  # Add trend line with significance styling
  if(!is.na(polygon_trend$rlm_slope[1])) {
    # Line style based on significance
    line_style <- if(polygon_trend$significant[1]) "solid" else "dashed"
    line_width <- if(polygon_trend$significant[1]) 1.2 else 0.8
    
    p <- p + geom_smooth(data = polygon_series,
                         aes(x = Year, y = center_gravity),
                         method = "lm", se = FALSE,
                         color = "#762A83", linewidth = line_width,
                         linetype = line_style)
    
    # Add slope annotation
    slope_text <- sprintf("%.3f%s", 
                          polygon_trend$slope_months_per_year[1],
                          if(polygon_trend$significant[1]) "*" else "")
    
    p <- p + annotate("text", 
                      x = min(polygon_series$Year) + 5, 
                      y = 7.8,
                      label = slope_text,
                      hjust = 0, size = 2.5, color = "#2C3E50", fontface = "bold")
  }
  
  # Add legend in first cell only
  if(row_pos == 1 && col_pos == 1) {
    p <- p + 
      annotate("text", x = 2015, y = 4.2, label = "COG", 
               color = "#762A83", size = 2.5, fontface = "bold") +
      annotate("text", x = 2015, y = 4.5, label = "* p<0.05", 
               color = "black", size = 2, fontface = "italic")
  }
  
  return(p)
}

# Create function for spatial plots
create_sample_map <- function(data_col, title_text, color_high = "#B2182B") {
  
  # Merge with shapefile
  shape_with_samples <- shape_data %>%
    left_join(sample_counts, by = "Name") %>%
    st_transform(polar_crs)
  
  ggplot() +
    geom_polygon(data = world_map_polar, aes(x = x, y = y, group = group),
                 fill = "#E5E5E5", color = "#CCCCCC", linewidth = 0.1) +
    geom_sf(data = shape_with_samples, 
            aes(fill = !!sym(data_col)), 
            color = "black", linewidth = 0.25) +
    scale_fill_gradient(
      low = "white",
      high = color_high,
      name = "Sample\nCount",
      na.value = "gray95",
      labels = scales::comma_format()
    ) +
    geom_sf_text(data = shape_data_polar, aes(label = Name), 
                 size = 2.5, color = "darkblue", 
                 fill = alpha("white", 0.8), fontface = "bold",
                 label.padding = unit(0.1, "lines"),
                 label.r = unit(0.05, "lines")) +
    coord_sf(crs = polar_crs, expand = FALSE) +
    labs(title = title_text) +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 11, hjust = 0.5, face = "bold"),
      legend.position = "bottom",
      legend.key.width = unit(0.8, "cm"),
      legend.key.height = unit(0.3, "cm"),
      panel.grid = element_blank(),
      axis.text = element_blank(),
      axis.title = element_blank()
    )
}


# ========== Figure Export Functions for Manuscript ==========

#' Export figure for manuscript with consistent TIFF settings
#' @param plot ggplot object or patchwork composition
#' @param filename output filename without extension
#' @param width width in inches (default: 8 for single, 12 for double column)
#' @param height height in inches
#' @param dpi resolution (default: 300 for publication)
export_ms_figure <- function(plot, filename, width = 8, height = 6, dpi = 300) {
  
  # Ensure output directory exists
  if(!dir.exists("manuscript_figures")) {
    dir.create("manuscript_figures")
  }
  
  # Full path
  full_path <- file.path("manuscript_figures", paste0(filename, ".tiff"))
  
  # Export TIFF
  ggsave(
    filename = full_path,
    plot = plot,
    width = width,
    height = height,
    dpi = dpi,
    units = "in",
    compression = "lzw",
    bg = "white",
    device = "tiff"
  )
  
  # Report file size
  file_size <- file.info(full_path)$size / 1024 / 1024  # MB
  cat(sprintf("Exported: %s.tiff (%d x %d in, %d dpi, %.2f MB)\n", 
              filename, width, height, dpi, file_size))
  
  invisible(full_path)
}


# Function: Prepare taxonomic group annual data with seasonal breakdown
prepare_taxa_annual <- function(data, biomass_col) {
  annual_total <- data %>%
    group_by(Year) %>%
    summarise(Mean_Biomass = mean(!!sym(biomass_col), na.rm = TRUE),
              SE_Biomass = sd(!!sym(biomass_col), na.rm = TRUE) / sqrt(n()),
              .groups = "drop") %>%
    mutate(Season = "Total")
  
  annual_grow <- data %>%
    filter(Season == "grow") %>%
    group_by(Year) %>%
    summarise(Mean_Biomass = mean(!!sym(biomass_col), na.rm = TRUE),
              SE_Biomass = sd(!!sym(biomass_col), na.rm = TRUE) / sqrt(n()),
              .groups = "drop") %>%
    mutate(Season = "Growing")
  
  annual_nongrow <- data %>%
    filter(Season == "nongrow") %>%
    group_by(Year) %>%
    summarise(Mean_Biomass = mean(!!sym(biomass_col), na.rm = TRUE),
              SE_Biomass = sd(!!sym(biomass_col), na.rm = TRUE) / sqrt(n()),
              .groups = "drop") %>%
    mutate(Season = "Non-growing")
  
  list(total = annual_total, grow = annual_grow, nongrow = annual_nongrow)
}

# Function: Create taxonomic group trend plot with seasonal patterns
create_taxa_plot <- function(taxa_data, title_text, theme_pub) {
  ggplot() +
    geom_line(data = taxa_data$total, aes(x = Year, y = Mean_Biomass),
              color = "#808080", linewidth = 1.8) +
    geom_ribbon(data = taxa_data$nongrow,
                aes(x = Year, ymin = Mean_Biomass - SE_Biomass, 
                    ymax = Mean_Biomass + SE_Biomass),
                fill = "#3498DB", alpha = 0.25) +
    geom_line(data = taxa_data$nongrow, aes(x = Year, y = Mean_Biomass),
              color = "#3498DB", linewidth = 1.8) +
    geom_smooth(data = taxa_data$nongrow, aes(x = Year, y = Mean_Biomass),
                method = "lm", se = FALSE, color = "#00008B",
                linewidth = 1, linetype = "dashed") +
    geom_ribbon(data = taxa_data$grow,
                aes(x = Year, ymin = Mean_Biomass - SE_Biomass, 
                    ymax = Mean_Biomass + SE_Biomass),
                fill = "#E74C3C", alpha = 0.25) +
    geom_line(data = taxa_data$grow, aes(x = Year, y = Mean_Biomass),
              color = "#E74C3C", linewidth = 1.8) +
    geom_smooth(data = taxa_data$grow, aes(x = Year, y = Mean_Biomass),
                method = "lm", se = FALSE, color = "#8B0000",
                linewidth = 1, linetype = "dashed") +
    scale_x_continuous(breaks = seq(1960, 2020, 10), expand = c(0.02, 0)) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 5), expand = c(0.02, 0)) +
    labs(x = "Year", y = expression(bold("Biomass ("*mu*"g C/m"^3*")")),
         title = title_text) +
    theme_pub
}


# Function: Create monthly pattern plot for taxonomic groups
create_monthly_pattern_plot <- function(base_data, biomass_col, title_text, 
                                        decade_colors, theme_pub, show_legend = TRUE) {
  # Calculate monthly means by decade
  monthly_by_decade <- base_data %>%
    group_by(Decade, Month) %>%
    summarise(Mean_Biomass = mean(!!sym(biomass_col), na.rm = TRUE),
              .groups = "drop")
  
  # Calculate overall monthly means
  meanBio_byMonth <- base_data %>%
    group_by(Month) %>%
    summarise(meanBio = mean(!!sym(biomass_col), na.rm = TRUE),
              SE_Bio = sd(!!sym(biomass_col), na.rm = TRUE) / sqrt(n()),
              .groups = "drop")
  
  # Create plot
  p <- ggplot() +
    annotate("rect", xmin = 4.5, xmax = 9.5, ymin = 0, ymax = Inf,
             fill = "#FFD700", alpha = 0.25) +
    geom_ribbon(data = meanBio_byMonth,
                aes(x = Month, ymin = meanBio - SE_Bio, 
                    ymax = meanBio + SE_Bio),
                fill = "#2C3E50", alpha = 0.2) +
    geom_line(data = meanBio_byMonth, aes(x = Month, y = meanBio),
              linewidth = 1.8, color = "#2C3E50") +
    geom_point(data = monthly_by_decade,
               aes(x = Month, y = Mean_Biomass, color = Decade),
               size = 2.8, alpha = 0.8) +
    scale_color_manual(values = decade_colors, name = "Decade") +
    scale_x_continuous(breaks = seq(1, 12, 2), labels = month.abb[seq(1, 12, 2)],
                       expand = c(0.02, 0)) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 5), expand = c(0.02, 0)) +
    labs(x = "Month", y = expression(bold("Biomass ("*mu*"g C/m"^3*")")), 
         title = title_text) +
    theme_pub +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = 14, face = "bold"))
  
  # Control legend display
  if (!show_legend) {
    p <- p + theme(legend.position = "none")
  } else {
    p <- p + theme(legend.position = "right", legend.key.size = unit(0.5, "cm"))
  }
  
  return(p)
}

# Function: Calculate monthly amplitude statistics for taxonomic groups
calculate_taxa_monthly_stats <- function(base_data, biomass_col) {
  stats <- base_data %>%
    group_by(Month) %>%
    summarise(meanBio = mean(!!sym(biomass_col), na.rm = TRUE),
              SE_Bio = sd(!!sym(biomass_col), na.rm = TRUE) / sqrt(n()),
              .groups = "drop") %>%
    summarise(
      peak_month = Month[which.max(meanBio)],
      peak_value = max(meanBio),
      peak_SE = SE_Bio[which.max(meanBio)],
      min_month = Month[which.min(meanBio)],
      min_value = min(meanBio),
      min_SE = SE_Bio[which.min(meanBio)],
      amplitude = peak_value - min_value
    )
  
  return(stats)
}

# =============================================================================
# LOESS SMOOTHED PANEL FUNCTIONS FOR THREE-DECADE COMPARISON
# =============================================================================

#' Create loess smoothed panel for single polygon
#' @param polygon_name Polygon identifier
#' @param data Monthly biomass data
#' @param cpb_data CPB50 data
#' @param dec1 First decade label
#' @param dec2 Second decade label
#' @param col1 Color for first decade
#' @param col2 Color for second decade
#' @param y_max Y-axis maximum
#' @param shade_color Growing season shading color
create_loess_panel <- function(polygon_name, data, cpb_data, 
                               dec1, dec2, col1, col2, y_max,
                               shade_color = "#A5D6A7") {
  
  poly_data <- data %>% filter(Name == polygon_name)
  
  # Return empty if insufficient data
  if(nrow(poly_data) == 0 || n_distinct(poly_data$Decade) < 2) {
    return(ggplot() + theme_void() + 
             labs(title = polygon_name) +
             theme(plot.title = element_text(size = 7, hjust = 0.5, color = "gray60")))
  }
  
  data1 <- poly_data %>% filter(Decade == dec1) %>% arrange(Month)
  data2 <- poly_data %>% filter(Decade == dec2) %>% arrange(Month)
  
  # Get CPB50 values
  cpb1 <- cpb_data %>% filter(Name == polygon_name, Decade == dec1) %>% pull(CPB50_month)
  cpb2 <- cpb_data %>% filter(Name == polygon_name, Decade == dec2) %>% pull(CPB50_month)
  
  # Theme
  theme_panel <- theme_minimal(base_size = 6) +
    theme(
      axis.title = element_blank(),
      axis.text = element_text(size = 5),
      axis.line = element_line(linewidth = 0.3, color = "black"),
      axis.ticks = element_line(linewidth = 0.2, color = "black"),
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
      plot.title = element_text(size = 7, face = "bold", hjust = 0.5),
      plot.margin = margin(1, 1, 1, 1),
      legend.position = "none"
    )
  
  p <- ggplot() +
    annotate("rect", xmin = 4.5, xmax = 9.5, ymin = 0, ymax = y_max,
             fill = shade_color, alpha = 0.35)
  
  # Loess smoothed lines
  if(nrow(data1) >= 4) {
    p <- p + geom_smooth(data = data1, aes(x = Month, y = Biomass),
                         method = "loess", span = 0.75, se = FALSE,
                         color = col1, linewidth = 0.8)
  }
  if(nrow(data2) >= 4) {
    p <- p + geom_smooth(data = data2, aes(x = Month, y = Biomass),
                         method = "loess", span = 0.75, se = FALSE,
                         color = col2, linewidth = 0.8)
  }
  
  # CPB50 vertical lines
  if(length(cpb1) > 0 && !is.na(cpb1[1])) {
    p <- p + geom_vline(xintercept = cpb1[1], color = col1, 
                        linetype = "dashed", linewidth = 0.5)
  }
  if(length(cpb2) > 0 && !is.na(cpb2[1])) {
    p <- p + geom_vline(xintercept = cpb2[1], color = col2, 
                        linetype = "dashed", linewidth = 0.5)
  }
  
  p + scale_x_continuous(breaks = c(1, 6, 12), labels = c("J", "J", "D"),
                         limits = c(1, 12), expand = c(0.02, 0)) +
    scale_y_continuous(limits = c(0, y_max), expand = c(0, 0)) +
    labs(title = polygon_name) +
    theme_panel
}

#' Create empty placeholder panel (completely invisible)
#' @param row Row index
#' @param col Column index
empty_loess_panel <- function(row, col) {
  ggplot() + theme_void()
}

#' Create legend for loess comparison figure with title
#' @param lab1 Label for first group
#' @param lab2 Label for second group
#' @param col1 Color for first group
#' @param col2 Color for second group
#' @param title_text Main title text (e.g., "Total_Coldest_vs_Warmest")
create_loess_legend <- function(lab1, lab2, col1, col2, title_text = "") {
  ggplot() +
    annotate("segment", x = 1, xend = 2, y = 2, yend = 2, color = col1, linewidth = 1) +
    annotate("segment", x = 2.2, xend = 2.5, y = 2, yend = 2, color = col1, linewidth = 0.6, linetype = "dashed") +
    annotate("text", x = 2.7, y = 2, label = lab1, hjust = 0, size = 3) +
    annotate("segment", x = 7, xend = 8, y = 2, yend = 2, color = col2, linewidth = 1) +
    annotate("segment", x = 8.2, xend = 8.5, y = 2, yend = 2, color = col2, linewidth = 0.6, linetype = "dashed") +
    annotate("text", x = 8.7, y = 2, label = lab2, hjust = 0, size = 3) +
    annotate("text", x = 6, y = 1, label = title_text, size = 3.5, color = "black", fontface = "bold") +
    scale_x_continuous(limits = c(0, 14)) + scale_y_continuous(limits = c(0.5, 2.5)) +
    theme_void()
}

#' Generate complete loess grid figure
#' @param monthly_data Data with columns: Name, Decade, Month, Biomass
#' @param cpb_data CPB50 data with columns: Name, Decade, CPB50_month
#' @param polygon_grid Grid info with columns: Name, Row, Col
#' @param comparison Type: "coldest_warmest" or "first_last"
#' @param group_name For filename: "Total", "Dominant", or "Others"
#' @param output_dir Output directory
generate_loess_grid <- function(monthly_data, cpb_data, polygon_grid,
                                comparison = "coldest_warmest",
                                group_name = "Total",
                                output_dir = "output") {
  
  # Define comparison parameters
  if(comparison == "coldest_warmest") {
    dec1 <- "1958-1970"; dec2 <- "2001-2010"
    col1 <- "#2166AC"; col2 <- "#B2182B"
    lab1 <- "1958-1970 (coldest)"; lab2 <- "2001-2010 (warmest)"
    file_suffix <- "Coldest_vs_Warmest"
  } else {
    dec1 <- "1958-1970"; dec2 <- "2011-2021"
    col1 <- "#2166AC"; col2 <- "grey40"
    lab1 <- "1958-1970 (first)"; lab2 <- "2011-2021 (last)"
    file_suffix <- "First_vs_Last"
  }
  
  # Grid dimensions
  max_row <- max(polygon_grid$Row)
  max_col <- max(polygon_grid$Col)
  
  # Y-axis range for this group
  y_max <- max(monthly_data$Biomass, na.rm = TRUE) * 1.1
  
  # Generate panels
  plot_list <- list()
  for(r in 1:max_row) {
    for(c in 1:max_col) {
      poly_info <- polygon_grid %>% filter(Row == r, Col == c)
      if(nrow(poly_info) > 0) {
        plot_list[[paste0(r, "_", c)]] <- 
          create_loess_panel(poly_info$Name[1], monthly_data, cpb_data,
                             dec1, dec2, col1, col2, y_max)
      } else {
        plot_list[[paste0(r, "_", c)]] <- empty_loess_panel(r, c)
      }
    }
  }
  
  # Combine grid and legend
  grid_plot <- wrap_plots(plot_list, nrow = max_row, ncol = max_col)
  title_text <- paste0(group_name, "_", file_suffix)
  legend_plot <- create_loess_legend(lab1, lab2, col1, col2, title_text)
  final_fig <- grid_plot / legend_plot + plot_layout(heights = c(1, 0.08))
  
  # Save
  filename <- file.path(output_dir, paste0("FigS_Loess_", group_name, "_", file_suffix, ".png"))
  ggsave(filename, final_fig, width = 24, height = 16, units = "cm", dpi = 600)
  
  message(paste("Saved:", filename))
  return(final_fig)
}


# ========== MK Analysis Color Scheme and Classification ==========

#' Standard tau color scheme for MK trend visualization (NC RdBu palette)
TAU_COLORS_DEFAULT <- c(
  "Strong decrease" = "#2166AC",
  "Weak decrease"   = "#92C5DE",
  "Weak increase"   = "#F4A582",
  "Strong increase" = "#B2182B"
)

#' Classify tau values into trend categories
#' @param tau Kendall's tau value
#' @param threshold Threshold for strong/weak classification (default 0.25)
#' @return Character vector of trend categories
classify_tau <- function(tau, threshold = 0.25) {
  case_when(
    is.na(tau) ~ NA_character_,
    tau < -threshold ~ "Strong decrease",
    tau < 0 ~ "Weak decrease",
    tau < threshold ~ "Weak increase",
    TRUE ~ "Strong increase"
  )
}

# ========== Autocorrelation-Corrected Correlation ==========

#' Modified Chelton method for autocorrelation-corrected correlation
#' Based on Pyper & Peterman (1998), Beaugrand (2009)
#' @param X First time series vector
#' @param Y Second time series vector
#' @return List with rho, Ne, p_original, p_corrected, N
mod_glover_chelton <- function(X, Y) {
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

# ========== Efficient MK Calculation Functions ==========

#' Calculate MK test for grouped time series (vectorized version)
#' @param data Data frame with Name, time_col, value_col
#' @param value_col Column name for values
#' @param group_cols Grouping columns (e.g., c("Name", "Month"))
#' @param min_n Minimum observations required
#' @return Data frame with tau, p_value, tau_class
calculate_mk_grouped <- function(data, value_col, group_cols, min_n = 10) {
  data %>%
    group_by(across(all_of(group_cols))) %>%
    filter(n() >= min_n) %>%
    summarise(
      n_obs = n(),
      tau = {
        vals <- .data[[value_col]]
        if(sum(!is.na(vals)) >= min_n) {
          tryCatch(as.numeric(Kendall::MannKendall(vals)$tau), error = function(e) NA_real_)
        } else NA_real_
      },
      p_value = {
        vals <- .data[[value_col]]
        if(sum(!is.na(vals)) >= min_n) {
          tryCatch(as.numeric(Kendall::MannKendall(vals)$sl), error = function(e) NA_real_)
        } else NA_real_
      },
      .groups = "drop"
    ) %>%
    mutate(
      tau_class = classify_tau(tau),
      trend_sig = case_when(
        is.na(p_value) ~ "No_trend",
        p_value <= 0.05 & tau > 0 ~ "Sig_Increase",
        p_value <= 0.05 & tau < 0 ~ "Sig_Decrease",
        TRUE ~ "No_trend"
      )
    )
}

# ========== Spatial Data Preparation ==========

#' Prepare hTC polygon spatial data (call once, reuse everywhere)
#' @param shape_data Original shapefile sf object
#' @param hTC_polygons Vector of hTC polygon names
#' @param polar_crs CRS string for polar projection
#' @return Transformed sf object filtered to hTC polygons
prepare_hTC_spatial <- function(shape_data, hTC_polygons, polar_crs) {
  shape_data %>%
    filter(Name %in% hTC_polygons) %>%
    st_transform(polar_crs)
}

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

# =============================================================================
# Mann-Kendall Z-score Functions (Bedford et al. 2020 Method)
# =============================================================================

#' Calculate MK test with Z-score using Kendall package
#' @param y Numeric vector (time series)
#' @param min_points Minimum observations required
#' @return List with S, Z, tau, p_value, var_S, n
calculate_mk_z_bedford <- function(y, min_points = 10) {
  
  if (length(y) < min_points || all(is.na(y))) {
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
#' @param Z Z-score value
#' @return Character vector of trend categories
classify_z <- function(Z) {
  case_when(
    is.na(Z) ~ NA_character_,
    Z < -2 ~ "Strong decrease",
    Z < 0 ~ "Weak decrease",
    Z < 2 ~ "Weak increase",
    TRUE ~ "Strong increase"
  )
}

#' Calculate decadal geometric means for trend table
#' @param data Data frame with Year and biomass columns
#' @param biomass_col Column name for biomass
#' @param first_period Vector of years for first decade (e.g., 1958:1967)
#' @param last_period Vector of years for last decade (e.g., 2012:2021)
#' @return Data frame with geometric means and change ratio
calculate_decadal_change <- function(data, biomass_col, 
                                     first_period = 1958:1967,
                                     last_period = 2012:2021) {
  data %>%
    filter(Year %in% c(first_period, last_period)) %>%
    mutate(Period = ifelse(Year %in% first_period, "First", "Last")) %>%
    group_by(Period) %>%
    summarise(
      geo_mean = exp(mean(log(.data[[biomass_col]]), na.rm = TRUE)),
      n_years = n(),
      .groups = "drop"
    ) %>%
    pivot_wider(names_from = Period, values_from = c(geo_mean, n_years)) %>%
    mutate(
      change_ratio = geo_mean_Last / geo_mean_First,
      pct_change = (change_ratio - 1) * 100
    )
}

# =============================================================================
# calc_decadal_stats: Calculate decadal trend statistics for Fig.3 Row 1
# Returns list with annual/decadal means, trend slope, R2, p-value, pct change
# =============================================================================
calc_decadal_stats <- function(data, var_col, season_filter = NULL,
                               decade_labels_vec = NULL, decade_midpoints_vec = NULL) {
  if (!is.null(season_filter)) data <- data %>% filter(Season == season_filter)
  
  annual <- data %>%
    group_by(Name, Year, Decade) %>%
    summarise(val = mean(!!sym(var_col), na.rm = TRUE), .groups = "drop") %>%
    group_by(Year, Decade) %>%
    summarise(Mean = mean(val, na.rm = TRUE), .groups = "drop")
  
  decadal <- annual %>%
    group_by(Decade) %>%
    summarise(
      Decadal_Mean = mean(Mean, na.rm = TRUE),
      Decadal_SD   = sd(Mean, na.rm = TRUE),
      Decadal_SE   = sd(Mean, na.rm = TRUE) / sqrt(n()),
      n_years      = n(),
      .groups = "drop"
    ) %>%
    mutate(Decade_Center = decade_midpoints_vec[match(Decade, decade_labels_vec)])
  
  first_dec  <- decadal %>% slice_head(n = 1)
  last_dec   <- decadal %>% slice_tail(n = 1)
  pct_change <- (last_dec$Decadal_Mean - first_dec$Decadal_Mean) /
    first_dec$Decadal_Mean * 100
  
  dec_lm  <- lm(Decadal_Mean ~ Decade_Center, data = decadal)
  lm_summ <- summary(dec_lm)
  
  list(
    annual           = annual,
    decadal          = decadal,
    first_mean       = first_dec$Decadal_Mean,
    first_sd         = first_dec$Decadal_SD,
    last_mean        = last_dec$Decadal_Mean,
    last_sd          = last_dec$Decadal_SD,
    pct_change       = pct_change,
    slope            = coef(dec_lm)[2],
    slope_per_decade = coef(dec_lm)[2] * 10,
    r2               = lm_summ$r.squared,
    p                = lm_summ$coefficients[2, 4]
  )
}

# =============================================================================
# get_tableS1_row: Generate one row for Table S1 (decadal comparison)
# Compares coldest/warmest/last decades with Wilcoxon tests
# =============================================================================
get_tableS1_row <- function(data, var_col, row_name,
                            month_filter = NULL, season_filter = NULL,
                            dec_cold = "1958-1970", dec_warm = "2001-2010") {
  # Subset by season or month
  data_sub <- if (!is.null(month_filter)) {
    data %>% filter(Month %in% month_filter)
  } else if (!is.null(season_filter)) {
    data %>% filter(Season == season_filter)
  } else {
    data
  }
  
  # Decadal pooled means and SDs
  dec_stats <- data_sub %>%
    group_by(Decade) %>%
    summarise(Mean = mean(!!sym(var_col), na.rm = TRUE),
              SD   = sd(!!sym(var_col),   na.rm = TRUE),
              .groups = "drop")
  
  coldest <- dec_stats %>% filter(Decade == dec_cold)
  warmest <- dec_stats %>% filter(Decade == dec_warm)
  
  # Annual means for Wilcoxon test (coldest vs warmest)
  annual <- data_sub %>%
    group_by(Year, Decade) %>%
    summarise(val = mean(!!sym(var_col), na.rm = TRUE), .groups = "drop")
  
  p_val <- tryCatch(
    wilcox.test(annual %>% filter(Decade == dec_cold) %>% pull(val),
                annual %>% filter(Decade == dec_warm) %>% pull(val),
                exact = FALSE)$p.value,
    error = function(e) NA
  )
  
  data.frame(
    Metric               = row_name,
    Coldest_Mean         = round(coldest$Mean, 1),
    Coldest_SD           = round(coldest$SD,   1),
    Warmest_Mean         = round(warmest$Mean, 1),
    Warmest_SD           = round(warmest$SD,   1),
    Change_Warm_Cold_pct = round((warmest$Mean - coldest$Mean) / coldest$Mean * 100, 2),
    p_Warm_vs_Cold       = round(p_val, 4),
    stringsAsFactors     = FALSE
  )
}