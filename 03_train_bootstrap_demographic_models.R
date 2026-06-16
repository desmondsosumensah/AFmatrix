```r
###############################################################################
# AFmatrix Bootstrap Demographic Model Training Pipeline
#
# Description:
# This script trains bootstrap ensembles of the three demographic models used
# in AFmatrix projections:
#
#   1. Mortality model        -> response variable: M
#   2. Diameter growth model  -> response variable: dD
#   3. Recruitment model      -> response variable: R
#
# Each bootstrap replicate contains one mortality model, one diameter-growth
# model, and one recruitment model trained from bootstrap-resampled data.
#
# Output structure:
#
# bootstrap_models/
#   boot_01/
#     model_M_ranger.rds
#     model_dD_ranger.rds
#     model_R_ranger.rds
#   boot_02/
#     model_M_ranger.rds
#     model_dD_ranger.rds
#     model_R_ranger.rds
#   ...
#
# Associated manuscript:
# A harmonized continental dataset of forest demographic processes and
# structural projections across African forests
#
# Version:
# 1.0
###############################################################################

# ------------------------------------------------------------------
# 1. Load required packages
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(mlr)
  library(ranger)
  library(readr)
  library(parallel)
})

# ------------------------------------------------------------------
# 2. Helper functions
# ------------------------------------------------------------------

detect_cores <- function() {
  slurm_cores <- Sys.getenv("SLURM_CPUS_PER_TASK", unset = "")
  
  if (nchar(slurm_cores) &&
      !is.na(suppressWarnings(as.numeric(slurm_cores)))) {
    return(as.numeric(slurm_cores))
  }
  
  parallel::detectCores()
}

get_id_vector <- function(df_ids) {
  id_col <- intersect(names(df_ids), c("PlotID", "plotid", "x", "X"))[1]
  
  if (is.na(id_col)) {
    stop("cv_plot_ids must contain a PlotID, plotid, x, or X column.")
  }
  
  as.character(df_ids[[id_col]])
}

median_impute_numeric <- function(df, exclude = character()) {
  numeric_columns <- names(df)[sapply(df, is.numeric)]
  numeric_columns <- setdiff(numeric_columns, exclude)
  
  for (column_name in numeric_columns) {
    if (anyNA(df[[column_name]])) {
      column_median <- median(df[[column_name]], na.rm = TRUE)
      df[[column_name]][is.na(df[[column_name]])] <- column_median
    }
  }
  
  df
}

drop_constant_columns <- function(df, exclude = character()) {
  keep_columns <- names(df)
  
  for (column_name in setdiff(names(df), exclude)) {
    values <- df[[column_name]]
    
    is_constant <- (
      all(is.na(values)) ||
        dplyr::n_distinct(values, na.rm = TRUE) <= 1
    )
    
    if (isTRUE(is_constant)) {
      keep_columns <- setdiff(keep_columns, column_name)
    }
  }
  
  df[, keep_columns, drop = FALSE]
}

make_model_frame <- function(
    df,
    response_variable,
    drop_columns = c(
      "PlotID", "Longitude", "Latitude", "LAT", "LON", "X", "Y"
    ),
    factor_columns = c(
      "SPCD", "PrevDGP", "DGP", "BIOME", "ECO_NAME", "BIOME_NAME"
    )
) {
  if (!response_variable %in% names(df)) {
    stop("Response variable not found in input data: ", response_variable)
  }
  
  df_model <- df %>%
    select(-any_of(drop_columns)) %>%
    drop_na(all_of(response_variable)) %>%
    as.data.frame()
  
  for (factor_column in intersect(factor_columns, names(df_model))) {
    df_model[[factor_column]] <- as.factor(df_model[[factor_column]])
  }
  
  df_model <- drop_constant_columns(df_model, exclude = response_variable)
  df_model <- median_impute_numeric(df_model, exclude = response_variable)
  
  df_model
}

train_ranger_boot_model <- function(
    df_raw,
    response_variable,
    num_trees,
    mtry,
    min_node_size,
    threads = min(10, detect_cores()),
    seed = 2025,
    save_path_model,
    save_path_features,
    save_path_fit_summary
) {
  set.seed(seed)
  
  df_model <- make_model_frame(
    df = df_raw,
    response_variable = response_variable
  )
  
  task <- mlr::makeRegrTask(
    data = df_model,
    target = response_variable
  )
  
  learner <- mlr::makeLearner(
    "regr.ranger",
    num.trees = num_trees,
    mtry = mtry,
    min.node.size = min_node_size,
    num.threads = threads,
    importance = "impurity"
  )
  
  fitted_model <- mlr::train(learner, task)
  
  in_sample_prediction <- predict(fitted_model, task = task)
  
  features <- setdiff(names(df_model), response_variable)
  
  fit_summary <- list(
    model = fitted_model,
    response_variable = response_variable,
    in_sample = list(
      rmse = mlr::performance(in_sample_prediction, measures = mlr::rmse),
      rsq = mlr::performance(in_sample_prediction, measures = mlr::rsq)
    ),
    parameters = list(
      num.trees = num_trees,
      mtry = mtry,
      min.node.size = min_node_size
    ),
    features = features
  )
  
  saveRDS(fitted_model, save_path_model)
  writeLines(features, save_path_features)
  saveRDS(fit_summary, save_path_fit_summary)
  
  fit_summary
}

train_bootstrap_model_set <- function(
    model_name,
    input_file,
    response_variable,
    output_model_file,
    output_feature_file,
    output_summary_file,
    cv_ids,
    bootstrap_parent_dir,
    n_boot = 10,
    base_seed = 2025,
    num_trees,
    mtry,
    min_node_size,
    threads = min(10, detect_cores())
) {
  cat("\n====================================\n")
  cat("Training bootstrap model set:", model_name, "\n")
  cat("Response variable:", response_variable, "\n")
  cat("Input file:", input_file, "\n")
  cat("Bootstrap replicates:", n_boot, "\n")
  cat("====================================\n")
  
  df_raw <- read.csv(input_file)
  
  df_train <- df_raw %>%
    filter(!PlotID %in% cv_ids)
  
  if (nrow(df_train) == 0) {
    stop("No training rows remain after removing withheld validation plots.")
  }
  
  for (bootstrap_id in seq_len(n_boot)) {
    cat("\n-----------------------------\n")
    cat("Training", model_name, "bootstrap", bootstrap_id, "of", n_boot, "\n")
    cat("-----------------------------\n")
    
    set.seed(base_seed + bootstrap_id)
    
    bootstrap_index <- sample.int(
      n = nrow(df_train),
      size = nrow(df_train),
      replace = TRUE
    )
    
    df_bootstrap <- df_train[bootstrap_index, , drop = FALSE]
    
    bootstrap_dir <- file.path(
      bootstrap_parent_dir,
      sprintf("boot_%02d", bootstrap_id)
    )
    
    dir.create(bootstrap_dir, recursive = TRUE, showWarnings = FALSE)
    
    fit_summary <- train_ranger_boot_model(
      df_raw = df_bootstrap,
      response_variable = response_variable,
      num_trees = num_trees,
      mtry = mtry,
      min_node_size = min_node_size,
      threads = threads,
      seed = base_seed + bootstrap_id,
      save_path_model = file.path(bootstrap_dir, output_model_file),
      save_path_features = file.path(bootstrap_dir, output_feature_file),
      save_path_fit_summary = file.path(bootstrap_dir, output_summary_file)
    )
    
    cat("Saved", model_name, "model to:", bootstrap_dir, "\n")
    print(fit_summary$in_sample)
  }
  
  cat("\nCompleted bootstrap model set:", model_name, "\n")
}

# ------------------------------------------------------------------
# 3. User settings
# ------------------------------------------------------------------
# Replace placeholder paths with the correct local or cluster paths.

project_dir <- "PATH_TO_PROJECT_DIRECTORY"

model_data_dir <- file.path(project_dir, "Covariate_Outputs_and_Models_AF")
cv_plot_file <- file.path(project_dir, "cv_plot_ids.csv")
bootstrap_parent_dir <- file.path(project_dir, "bootstrap_models_africa")

dir.create(bootstrap_parent_dir, recursive = TRUE, showWarnings = FALSE)

n_boot <- 10
threads <- min(10, detect_cores())

# ------------------------------------------------------------------
# 4. Load withheld validation plot IDs
# ------------------------------------------------------------------

cv_plot_ids <- read.csv(cv_plot_file)
cv_ids <- get_id_vector(cv_plot_ids)

# ------------------------------------------------------------------
# 5. Define model configurations
# ------------------------------------------------------------------
# Hyperparameters should be replaced with the final selected values from
# model tuning or prior optimized model runs.

model_configs <- list(
  mortality = list(
    model_name = "mortality",
    input_file = file.path(model_data_dir, "mortality_cov.csv"),
    response_variable = "M",
    output_model_file = "model_M_ranger.rds",
    output_feature_file = "model_M_features.txt",
    output_summary_file = "fit_M_summary.rds",
    base_seed = 2025,
    num_trees = 800,
    mtry = 28,
    min_node_size = 1
  ),
  
  upgrowth = list(
    model_name = "diameter growth",
    input_file = file.path(model_data_dir, "upgrowth_cov.csv"),
    response_variable = "dD",
    output_model_file = "model_dD_ranger.rds",
    output_feature_file = "model_dD_features.txt",
    output_summary_file = "fit_dD_summary.rds",
    base_seed = 4025,
    num_trees = 609,
    mtry = 11,
    min_node_size = 5
  ),
  
  recruitment = list(
    model_name = "recruitment",
    input_file = file.path(model_data_dir, "recruitment_cov.csv"),
    response_variable = "R",
    output_model_file = "model_R_ranger.rds",
    output_feature_file = "model_R_features.txt",
    output_summary_file = "fit_R_summary.rds",
    base_seed = 3025,
    num_trees = 482,
    mtry = 28,
    min_node_size = 1
  )
)

# ------------------------------------------------------------------
# 6. Train bootstrap ensembles
# ------------------------------------------------------------------
# Each boot_xx folder will contain one mortality model, one diameter-growth
# model, and one recruitment model.

for (model_id in names(model_configs)) {
  config <- model_configs[[model_id]]
  
  train_bootstrap_model_set(
    model_name = config$model_name,
    input_file = config$input_file,
    response_variable = config$response_variable,
    output_model_file = config$output_model_file,
    output_feature_file = config$output_feature_file,
    output_summary_file = config$output_summary_file,
    cv_ids = cv_ids,
    bootstrap_parent_dir = bootstrap_parent_dir,
    n_boot = n_boot,
    base_seed = config$base_seed,
    num_trees = config$num_trees,
    mtry = config$mtry,
    min_node_size = config$min_node_size,
    threads = threads
  )
}

cat("\nAll bootstrap demographic model ensembles have been trained.\n")

# ------------------------------------------------------------------
# End of AFmatrix bootstrap demographic model training pipeline
# ------------------------------------------------------------------
```
