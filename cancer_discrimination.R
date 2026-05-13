
library(tidyverse)
library(pROC)


# Get ROC object with its estimated AUC and 95% CIs
calc_auc_ci <- function(data, predictor_col, truth_col) {
  
  roc_obj <- roc(data[[truth_col]], data[[predictor_col]], quiet = TRUE)
  ci_obj <- ci.auc(roc_obj, conf.level = 0.95)
  
  list(
    auc = as.numeric(roc_obj$auc),
    ci_low = as.numeric(ci_obj[1]),
    ci_high = as.numeric(ci_obj[3]),
    roc_obj = roc_obj
  )
}

# Compare two unpaired ROCs using DeLong's test
compare_rocs_delong <- function(roc1, roc2) {
  
  test_result <- roc.test(roc1, roc2, method = "delong", paired = FALSE)
  return(test_result$p.value)
}


# Apply both:
# Use calc_auc_ci() to estimate AUCs for a given algorithm for each cohort subgroup,
# then use compare_rocs_delong() to assess differences.
process_algorithm <- function(df, predictor_col, truth_col) {
  
  # Define subsets
  philips_all <- df %>% filter(ffdm_vendor == "Philips")
  ge_all <- df %>% filter(ffdm_vendor == "GE")
  
  philips_a <- df %>% filter(ffdm_software_version == "Philips_A")
  philips_b <- df %>% filter(ffdm_software_version == "Philips_B")
  ge_a <- df %>% filter(ffdm_software_version == "GE_A")
  ge_b <- df %>% filter(ffdm_software_version == "GE_B")
  
  # Estimate AUCs
  auc_philips <- calc_auc_ci(philips_all, predictor_col, truth_col)
  auc_ge <- calc_auc_ci(ge_all, predictor_col, truth_col)
  
  auc_philips_a <- calc_auc_ci(philips_a, predictor_col, truth_col)
  auc_philips_b <- calc_auc_ci(philips_b, predictor_col, truth_col)
  
  auc_ge_a <- calc_auc_ci(ge_a, predictor_col, truth_col)
  auc_ge_b <- calc_auc_ci(ge_b, predictor_col, truth_col)
  
  # Calculate p-values
  p_philips_vs_ge <- compare_rocs_delong(auc_philips$roc_obj, auc_ge$roc_obj)
  p_philips_ab <- compare_rocs_delong(auc_philips_a$roc_obj, auc_philips_b$roc_obj)
  p_ge_ab <- compare_rocs_delong(auc_ge_a$roc_obj, auc_ge_b$roc_obj)
  
  list(
    philips = auc_philips,
    ge = auc_ge,
    p_philips_vs_ge = p_philips_vs_ge,
    philips_a = auc_philips_a,
    philips_b = auc_philips_b,
    p_philips_ab = p_philips_ab,
    ge_a = auc_ge_a,
    ge_b = auc_ge_b,
    p_ge_ab = p_ge_ab
  )
}


# Ex.
process_algorithm(df, "algorithm_name", "algorithm_predictor", "detection_ground_truth")

