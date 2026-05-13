
library(tidyverse)
library(pROC)
library(epiR)


# Calculate specificity from binary predictions
calc_specificity <- function(tp, fp, tn, fn) {
  
  result_matrix <- matrix(c(tp, fp, fn, tn), nrow = 2, byrow = TRUE)
  stats <- epi.tests(result_matrix, conf.level = 0.95, digits = 4)
  as.numeric(stats$detail$est[4])
}


# Determine a detection algorithm's operating threshold to match single-reader specificity
generalize_detection <- function(threshold_df, evaluation_df, algorithm_col) {
  
  tp <- nrow(threshold_df %>% filter(reader_decision == 1 & detection_ground_truth == 1))
  fp <- nrow(threshold_df %>% filter(reader_decision == 1 & detection_ground_truth == 0))
  tn <- nrow(threshold_df %>% filter(reader_decision == 0 & detection_ground_truth == 0))
  fn <- nrow(threshold_df %>% filter(reader_decision == 0 & detection_ground_truth == 1))
  
  target_specificity <- calc_specificity(tp, fp, tn, fn)
  
  roc_obj <- roc(threshold_df$detection_ground_truth, threshold_df[[algorithm_col]], quiet = TRUE)
  
  threshold_value <- roc_obj$thresholds[which.min(abs(roc_obj$specificities - target_specificity))]
  
  evaluation_df <- evaluation_df %>% mutate(ai_decision = ifelse(get(algorithm_col) > threshold_value, 1, 0))
  
  tp <- nrow(evaluation_df %>% filter(ai_decision == 1 & detection_ground_truth == 1))
  fp <- nrow(evaluation_df %>% filter(ai_decision == 1 & detection_ground_truth == 0))
  recalled <- tp + fp
  
  list(
    recall_rate = recalled / nrow(evaluation_df),
    cancer_detection_rate = (tp / nrow(evaluation_df)) * 1000
  )
}


# Determine a risk prediction algorithm's operating threshold for a fixed recall rate
generalize_risk <- function(threshold_df, evaluation_df, algorithm_col, target_recall_rate = 0.04) {
  
  threshold_value <- quantile(threshold_df[[algorithm_col]], probs = 1 - target_recall_rate)
  
  evaluation_df <- evaluation_df %>% mutate(ai_decision = ifelse(get(algorithm_col) > threshold_value, 1, 0))
  
  tp <- nrow(evaluation_df %>% filter(ai_decision == 1 & risk_ground_truth == 1))
  fp <- nrow(evaluation_df %>% filter(ai_decision == 1 & risk_ground_truth == 0))
  recalled <- tp + fp
  
  list(
    recall_rate = recalled / nrow(evaluation_df),
    cancer_detection_rate = (tp / nrow(evaluation_df)) * 1000
  )
}


# Apply threshold generalization across vendor/software subgroups
generate_results <- function(df, algorithm_cols, analysis_type = c("detection", "risk"),
                             metric = c("recall_rate", "cancer_detection_rate")) {
  
  analysis_type <- match.arg(analysis_type)
  metric <- match.arg(metric)
  
  subgroups <- c("GE_A", "GE_B", "Philips_A", "Philips_B")
  
  expand.grid(threshold_group = subgroups, evaluation_group = subgroups,
              algorithm = algorithm_cols, stringsAsFactors = FALSE) %>%
    
    rowwise() %>%
    mutate(
      result = list(
        if (analysis_type == "detection") {
          generalize_detection(threshold_df = df %>% filter(ffdm_software_version == threshold_group),
                               evaluation_df = df %>% filter(ffdm_software_version == evaluation_group),
                               algorithm_col = algorithm)
        } else {
          generalize_risk(threshold_df = df %>% filter(ffdm_software_version == threshold_group),
                          evaluation_df = df %>% filter(ffdm_software_version == evaluation_group),
                          algorithm_col = algorithm)
        }
      ), value = result[[metric]]) %>%
    
    ungroup() %>%
    select(threshold_group, evaluation_group, algorithm, value)
}


# Ex.
generate_results(df, algorithm_cols = c("algorithm_1","algorithm_2"), analysis_type = "detection", metric = "recall_rate")
