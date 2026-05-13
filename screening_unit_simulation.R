
library(tidyverse)
library(pROC)
library(epiR)


# Reshape simulated data into a Month x Year wide table of monthly subsets
split_by_month <- function(df) {
  
  df %>%
    mutate(Year = year(simulation_date),
           Month = month(simulation_date, label = TRUE, abbr = TRUE)) %>%
    group_by(Year, Month) %>%
    summarise(subset = list(pick(everything())), .groups = "drop") %>%
    pivot_wider(names_from = Year, values_from = subset)
}


# Pull required month subset(s) from the wide table for a given year
get_subset <- function(wide_df, months, year) {
  
  year <- as.character(year)
  
  wide_df %>%
    filter(Month %in% months) %>%
    pull(all_of(year)) %>%
    bind_rows()
}


# First-reader recall rate for a monthly subset
get_first_reader_recall_rate <- function(df) {
  stopifnot("reader_decision" %in% names(df))
  mean(df$reader_decision == 1)
}


# Risk parallel of calculate_detection_thresholds(), set by target recall rate instead of specificity
calculate_risk_thresholds <- function(baseline_df, algorithm_cols, target_recall_rate = 0.04) {
  
  message("RISK: Setting thresholds using baseline data (n = ", nrow(baseline_df), ")")
  message("Target recall rate: ", sprintf("%.1f%%", target_recall_rate * 100))
  
  map_dfr(algorithm_cols, function(alg) {
    threshold_value <- as.numeric(quantile(baseline_df[[alg]], probs = 1 - target_recall_rate, na.rm = TRUE))
    
    tibble(
      algorithm = alg,
      threshold = threshold_value,
      target_recall_rate = target_recall_rate,
      type = "risk"
    )
  })
}


# Apply a fixed threshold and return recall rate, cancer detection rate per 1,000, and epi.test confusion matrices 
evaluate_algorithm_fixed_threshold <- function(df, algorithm_col, threshold_value,
                                               truth_col = "detection_ground_truth") {
  
  df$ai_decision <- ifelse(df[[algorithm_col]] > threshold_value, 1, 0)
  
  positives <- df %>% filter(!!sym(algorithm_col) > threshold_value)
  
  tp <- nrow(df %>% filter(ai_decision == 1 & !!sym(truth_col) == 1))
  fp <- nrow(df %>% filter(ai_decision == 1 & !!sym(truth_col) == 0))
  tn <- nrow(df %>% filter(ai_decision == 0 & !!sym(truth_col) == 0))
  fn <- nrow(df %>% filter(ai_decision == 0 & !!sym(truth_col) == 1))
  
  result_matrix <- matrix(c(tp, fp, fn, tn), nrow = 2, byrow = TRUE)
  stats <- epi.tests(result_matrix, conf.level = 0.95, digits = 4)
  
  recall_rate_raw <- nrow(positives) / nrow(df)
  cancer_detection_rate <- (tp / nrow(df)) * 1000
  
  list(
    recall_rate_raw = recall_rate_raw,
    recall_rate_pct = recall_rate_raw * 100,
    cancer_detection_rate = cancer_detection_rate,
    tp = tp, fp = fp, tn = tn, fn = fn,
    n = nrow(df),
    sensitivity = stats$detail$est[3] * 100,
    specificity = stats$detail$est[4] * 100
  )
}


# Compile per-month, per-algorithm results across simulated years, using fixed baseline thresholds.
# Output: one row per (Year, Month), with the first-reader recall rate plus the algorithm's: 
# - recall rate
# - cancer detection rate
# - absolute and relative differences compared with the first reader
compile_results_with_fixed_thresholds <- function(wide_df, years, baseline_thresholds, months = 1:12) {
  
  years <- as.character(years)
  month_names <- month.abb[months]
  
  results <- map_dfr(years, function(yr) {
    
    year_results <- tibble(
      Month = month_names, Year = yr,
      
      first_reader_recall_rate = map_dbl(month_names, function(m) {
        subset <- wide_df %>% filter(Month == m) %>% pull(all_of(yr)) %>% .[[1]]
        get_first_reader_recall_rate(subset)
      })
    )
    
    for (i in 1:nrow(baseline_thresholds)) {
      
      alg <- baseline_thresholds$algorithm[i]
      threshold_val <- baseline_thresholds$threshold[i]
      alg_type <- baseline_thresholds$type[i]
      
      truth_col <- ifelse(alg_type == "detection", "detection_ground_truth", "risk_ground_truth")
      
      year_results[[alg]] <- map_dbl(month_names, function(m) {
        subset <- wide_df %>% filter(Month == m) %>% pull(all_of(yr)) %>% .[[1]]
        evaluate_algorithm_fixed_threshold(subset, alg, threshold_val, truth_col)$recall_rate_raw
      })
      
      cdr_col_name <- paste0(alg, "_CDR")
      year_results[[cdr_col_name]] <- map_dbl(month_names, function(m) {
        subset <- wide_df %>% filter(Month == m) %>% pull(all_of(yr)) %>% .[[1]]
        evaluate_algorithm_fixed_threshold(subset, alg, threshold_val, truth_col)$cancer_detection_rate
      })
    }
    
    year_results
  })
  
  results$Month <- factor(results$Month, levels = month.abb)
  
  for (i in 1:nrow(baseline_thresholds)) {
    alg <- baseline_thresholds$algorithm[i]
    diff_col <- paste0(alg, "_SR_diff")
    rel_col <- paste0(alg, "_SR_relative_change")
    
    results[[diff_col]] <- results[[alg]] - results$first_reader_recall_rate
    results[[rel_col]] <- (results[[alg]] - results$first_reader_recall_rate) / results$first_reader_recall_rate
  }
  
  results
}


# Ex.

# First define the columns corresponding to the detection and risk algorithms (implemented for preliminary
# testing of a limited number of algorithms)
detection_algorithm_cols <- c("DL_Dx_1", "DL_Dx_2", "DL_Dx_3", "DL_Dx_4", "DL_Dx_5")
risk_algorithm_cols <- c("DL_Risk_1", "DL_Risk_2", "DL_Risk_3", "DL_Risk_4")

# Then run the simulation with a constant vendor mix and compile results:

# (1) Establish simulation df with constant vendor mix (vendor_a fixed at 75%)
constant_mix <- simulate_vendor_transition(
  df, 
  schedule = tibble(simulation_month = c(1, 36), 
                    vendor_a_prop = c(0.75, 0.75))
)

# (2) Split into monthly subsets...
constant_mix_monthly_subsets <- split_by_month(constant_mix)
# ...and extract the first three months to set the baseline thresholds
baseline_month_mixed <- get_subset(constant_mix_monthly_subsets, month = c("Jan", "Feb", "Mar"), year = 2050)

# (3) Handle detection and risk thresholds separately
baseline_thresholds_detection_mixed <- calculate_detection_thresholds(
  baseline_month_mixed, 
  algorithm_cols = detection_algorithm_cols)
# +
baseline_thresholds_risk_mixed <- calculate_risk_thresholds(
  baseline_month_mixed,
  algorithm_cols = risk_algorithm_cols,
  target_recall_rate = 0.04)

# ...and combine
baseline_thresholds_all_mixed <- bind_rows(baseline_thresholds_detection_mixed, baseline_thresholds_risk_mixed)

# (4) Now compile results across all months and years using fixed thresholds
constant_mix_results <- compile_results_with_fixed_thresholds(
  constant_mix_monthly_subsets,
  years = 2050:2052, 
  baseline_thresholds = baseline_thresholds_all_mixed)


# To decompose the aggregate results in constant_mix_results to individual sites:

# Site_A only:
constant_mix_site_A <- constant_mix %>% filter(site == "Site_A")
constant_mix_site_A_monthly_subsets <- split_by_month(constant_mix_site_A)

constant_mix_site_A_results <- compile_results_with_fixed_thresholds(
  constant_mix_site_A_monthly_subsets,
  years = 2050:2052, 
  baseline_thresholds = baseline_thresholds_all_mixed)  # same thresholds!

# Equivalent for Site_B:
constant_mix_site_B <- constant_mix %>% filter(site == "Site_B")
constant_mix_site_B_monthly_subsets <- split_by_month(constant_mix_site_B)

# Use SAME thresholds as the aggregate
constant_mix_site_B_results <- compile_results_with_fixed_thresholds(
  constant_mix_site_B_monthly_subsets,
  years = 2050:2052,
  baseline_thresholds = baseline_thresholds_all_mixed
)


