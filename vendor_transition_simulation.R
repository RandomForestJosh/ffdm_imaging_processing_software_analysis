
library(tidyverse)
library(pROC)
library(epiR)
library(lubridate)


# Simulate linear vendor transition
simulate_vendor_transition <- function(df, start_year = 2050, n_years = 3, seed = 2026,
                                       schedule = tibble(
                                         simulation_month = c(1, 3, 34, 36),
                                         vendor_a_prop = c(1, 1, 0, 0)
                                       )){
  
  set.seed(seed)
  
  df <- df %>% mutate(month_label = month(date, label = TRUE, abbr = TRUE))
  month_counts <- df %>% count(month_label)
  
  proportion_function <- approxfun(schedule$simulation_month, schedule$vendor_a_prop, rule = 2)
  
  map_dfr(seq_len(n_years * 12), function(m) {
    
    current_year <- start_year + (m - 1) %/% 12
    current_month <- ((m - 1) %% 12) + 1
    month_label <- month.abb[current_month]
    
    target_vendor_a <- proportion_function(m)
    n_total <- month_counts$n[month_counts$month_label == month_label]
    
    n_vendor_a <- round(n_total * target_vendor_a)
    n_vendor_b <- n_total - n_vendor_a
    
    vendor_a <- df %>% filter(site == "Site_A", month_label == !!month_label)
    vendor_b <- df %>% filter(site == "Site_B", month_label == !!month_label)
    
    bind_rows(
      vendor_a[sample(nrow(vendor_a), n_vendor_a, replace = TRUE),],
      vendor_b[sample(nrow(vendor_b), n_vendor_b, replace = TRUE),]
    ) %>%
      mutate(
        simulation_month = m,
        simulation_year = current_year,
        simulation_date = make_date(current_year, current_month, 1)
      )
  })
}


# Calculate threshold from baseline data
calculate_detection_thresholds <- function(df, algorithm_cols) {
  
  tp <- nrow(df %>% filter(reader_decision == 1 & detection_ground_truth == 1))
  fp <- nrow(df %>% filter(reader_decision == 1 & detection_ground_truth == 0))
  tn <- nrow(df %>% filter(reader_decision == 0 & detection_ground_truth == 0))
  fn <- nrow(df %>% filter(reader_decision == 0 & detection_ground_truth == 1))
  
  result_matrix <- matrix(c(tp, fp, fn, tn), nrow = 2, byrow = TRUE)
  target_specificity <- epi.tests(result_matrix)$detail$est[4]
  
  map_dfr(algorithm_cols, function(alg) {
    
    roc_obj <- roc(df$detection_ground_truth, df[[alg]], quiet = TRUE)
    threshold_value <- roc_obj$thresholds[which.min(abs(roc_obj$specificities - target_specificity))]
    tibble(algorithm = alg, threshold = threshold_value)
  })
  
}


# Apply fixed threshold and calculate recall rate
evaluate_algorithm <- function(df, algorithm_col, threshold_value, truth_col) {
  
  df <- df %>%
    mutate(ai_decision = ifelse(get(algorithm_col) > threshold_value, 1, 0))
  
  tp <- nrow(df %>% filter(ai_decision == 1 & get(truth_col) == 1))
  fp <- nrow(df %>% filter(ai_decision == 1 & get(truth_col) == 0))
  
  list(
    recall_rate = (tp + fp) / nrow(df),
    cancer_detection_rate = (tp / nrow(df)) * 1000
  )
}


# Apply evaluation across simulated months
compile_simulation_results <- function(df, thresholds, algorithm_col, truth_col) {
  
  threshold_value <- thresholds %>%
    filter(algorithm == algorithm_col) %>%
    pull(threshold)
  
  df %>% group_by(simulation_year, simulation_month) %>%
    
    group_modify(~ {
      results <- evaluate_algorithm(.x, algorithm_col, threshold_value, truth_col)
      tibble(recall_rate = results$recall_rate, cancer_detection_rate = results$cancer_detection_rate)}) %>%
    
    ungroup()
}


# Ex.

simulation_df <- simulate_vendor_transition(df)
baseline_df <- simulation_df %>% filter(simulation_month == 1)
thresholds <- calculate_detection_thresholds(baseline_df, algorithm_cols = c("algorithm_1", "algorithm_2"))

compile_simulation_results(simulation_df, thresholds, algorithm_col = "algorithm_1", truth_col = "detection_ground_truth")
