```r
###############################################################################
# AFmatrix Forward Projection Validation Pipeline
#
# Description:
# This script applies trained random forest demographic models for mortality,
# diameter growth, and recruitment to plot-level abundance matrices. The workflow
# projects each plot from Inventory 1 to Inventory 2 over the observed census
# interval and compares projected basal area and tree density against observed
# values at Inventory 2.
#
# Author:
# Desmond S. Mensah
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

library(tidyverse)
library(ranger)
library(stats)
library(doParallel)
library(foreach)
library(mlr)

# ------------------------------------------------------------------
# 2. Define input and output directories
# ------------------------------------------------------------------
# Replace these placeholder paths with the appropriate local or HPC paths.

project_dir <- "PATH_TO_PROJECT_DIRECTORY"
model_dir <- file.path(project_dir, "Covariate_Outputs_and_Models_AF")
output_dir <- model_dir

setwd(model_dir)

# ------------------------------------------------------------------
# 3. Load trained demographic models
# ------------------------------------------------------------------

mortality_model <- readRDS(file.path(model_dir, "model_M_ranger.rds"))
growth_model <- readRDS(file.path(model_dir, "model_dD_ranger.rds"))
recruitment_model <- readRDS(file.path(model_dir, "model_R_ranger.rds"))

# ------------------------------------------------------------------
# 4. Load input datasets
# ------------------------------------------------------------------

t1_all <- read.csv(
  file.path(model_dir, "plotT1_cov.csv"),
  stringsAsFactors = FALSE
) %>%
  mutate(PlotID = as.character(PlotID))

t2_all <- read.csv(
  file.path(project_dir, "plotsT2_biome_ohe.csv"),
  stringsAsFactors = FALSE
)

dffinal <- read.csv(
  file.path(project_dir, "dffinal_Africa.csv"),
  stringsAsFactors = FALSE
)

cv_plot_ids <- read.csv(
  file.path(project_dir, "cv_plot_ids.csv"),
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------------
# 5. Helper function for reading validation plot IDs
# ------------------------------------------------------------------
# The selected plot IDs represent withheld validation plots.
# These plots were excluded from model training and are used only
# for independent forward-projection validation.

get_id_vector <- function(df_ids) {
  id_col <- intersect(names(df_ids), c("PlotID", "plotid", "x", "X"))[1]
  
  if (is.na(id_col)) {
    stop("cv_plot_ids must contain a PlotID, plotid, x, or X column.")
  }
  
  as.character(df_ids[[id_col]])
}

cv_ids <- get_id_vector(cv_plot_ids)

# Exclude validation plots from the projection dataset
t1_all <- t1_all %>%
  filter(!PlotID %in% cv_ids)

# ------------------------------------------------------------------
# 6. Calculate mean DBH for each diameter group
# ------------------------------------------------------------------

dbh_mean_all <- dffinal %>%
  group_by(DGP) %>%
  summarise(DBH = mean(DBH, na.rm = TRUE), .groups = "drop")

dbh_reference <- tibble(DGP = 1:20) %>%
  left_join(dbh_mean_all %>% rename(DBH_all = DBH), by = "DGP") %>%
  mutate(DBH = DBH_all)

all_dbh_vec <- dbh_reference$DBH_all
drc_dbh_vec <- dbh_reference$DBH

# ------------------------------------------------------------------
# 7. Define single-plot projection function
# ------------------------------------------------------------------

project_plot <- function(
    plt_vec,
    all_dbh_vec,
    drc_dbh_vec,
    mortality_model,
    growth_model,
    recruitment_model
) {
  
  DBH <- all_dbh_vec
  
  if (grepl("DRC", plt_vec$PlotID[1])) {
    DBH <- drc_dbh_vec
  }
  
  pred_vec <- plt_vec %>%
    pivot_longer(
      cols = matches("^S\\d{2}_D\\d{2}$"),
      names_to = "S_D",
      values_to = "TPH"
    ) %>%
    mutate(
      SPCD = as.factor(as.numeric(substr(S_D, 2, 3))),
      DGP = as.numeric(substr(S_D, 6, 7)),
      PrevDGP = factor(DGP),
      PrevDBH = DBH[DGP]
    ) %>%
    group_by(PlotID) %>%
    mutate(
      PrevB = sum(TPH * (DBH[DGP]^2 / 40000) * pi, na.rm = TRUE),
      PrevN = sum(TPH, na.rm = TRUE),
      Hs = n_distinct(SPCD[TPH > 0]),
      Hd = n_distinct(DGP[TPH > 0])
    ) %>%
    ungroup()
  
  present_tbl <- pred_vec %>%
    group_by(SPCD) %>%
    summarise(present = any(TPH > 0), .groups = "drop")
  
  pred_vec <- pred_vec %>%
    left_join(present_tbl, by = "SPCD")
  
  # --------------------------------------------------------------
  # Initial diversity calculations
  # --------------------------------------------------------------
  
  diversity_dgp <- pred_vec %>%
    group_by(PlotID, DGP) %>%
    summarise(TPH_sum = sum(TPH), .groups = "drop") %>%
    group_by(PlotID) %>%
    mutate(
      p = TPH_sum / sum(TPH_sum),
      Shannon_DGP = -sum(p * log(p), na.rm = TRUE),
      Simpson_DGP = sum(p^2, na.rm = TRUE)
    ) %>%
    select(PlotID, Shannon_DGP, Simpson_DGP) %>%
    distinct(PlotID, .keep_all = TRUE)
  
  diversity_spcd <- pred_vec %>%
    group_by(PlotID, SPCD) %>%
    summarise(TPH_sum = sum(TPH), .groups = "drop") %>%
    group_by(PlotID) %>%
    mutate(
      p = TPH_sum / sum(TPH_sum),
      Shannon_SPCD = -sum(p * log(p), na.rm = TRUE),
      Simpson_SPCD = sum(p^2, na.rm = TRUE)
    ) %>%
    select(PlotID, Shannon_SPCD, Simpson_SPCD) %>%
    distinct(PlotID, .keep_all = TRUE)
  
  pred_vec <- pred_vec %>%
    left_join(diversity_dgp, by = "PlotID") %>%
    left_join(diversity_spcd, by = "PlotID")
  
  pred_vec <- pred_vec[, !duplicated(colnames(pred_vec))]
  
  component_tracker <- tibble()
  
  # --------------------------------------------------------------
  # Annual forward projection loop
  # --------------------------------------------------------------
  
  projection_years <- trunc(plt_vec[["dYR"]])
  
  for (year_i in seq_len(projection_years)) {
    
    required_m_vars <- mortality_model$features
    required_u_vars <- growth_model$features
    required_r_vars <- recruitment_model$features
    
    missing_m_vars <- setdiff(required_m_vars, names(pred_vec))
    missing_u_vars <- setdiff(required_u_vars, names(pred_vec))
    missing_r_vars <- setdiff(required_r_vars, names(pred_vec))
    
    if (length(missing_m_vars) > 0) {
      stop("Missing variables for mortality model: ",
           paste(missing_m_vars, collapse = ", "))
    }
    
    if (length(missing_u_vars) > 0) {
      stop("Missing variables for growth model: ",
           paste(missing_u_vars, collapse = ", "))
    }
    
    if (length(missing_r_vars) > 0) {
      stop("Missing variables for recruitment model: ",
           paste(missing_r_vars, collapse = ", "))
    }
    
    pred_vec <- pred_vec %>%
      mutate(
        mort = predict(
          mortality_model,
          newdata = pred_vec[, required_m_vars, drop = FALSE]
        )$data$response,
        
        up = predict(
          growth_model,
          newdata = pred_vec[, required_u_vars, drop = FALSE]
        )$data$response / 5,
        
        rec_raw = predict(
          recruitment_model,
          newdata = pred_vec[, required_r_vars, drop = FALSE]
        )$data$response,
        
        rec = ifelse(DGP == 1 & present, pmax(rec_raw, 0), 0),
        up = ifelse(DGP >= 20 | up < 0, 0, up),
        mort = pmin(mort, 1),
        up = pmax(pmin(up, 1 - mort), 0),
        TPH_1 = TPH,
        stasis = TPH * (1 - mort - up)
      ) %>%
      group_by(SPCD) %>%
      mutate(
        added = ifelse(DGP == 1, rec, lag(up * TPH_1, order_by = DGP))
      ) %>%
      ungroup() %>%
      replace(is.na(.), 0) %>%
      mutate(
        TPH = stasis + added,
        Hs = n_distinct(SPCD[TPH > 0]),
        Hd = n_distinct(DGP[TPH > 0]),
        PrevB = sum(TPH * (DBH[DGP]^2 / 40000) * pi, na.rm = TRUE),
        PrevN = sum(TPH, na.rm = TRUE)
      )
    
    component_tracker <- bind_rows(
      component_tracker,
      pred_vec %>%
        select(PlotID, S_D, TPH, mort, up, rec) %>%
        mutate(Year = year_i)
    )
    
    # Recalculate diversity after each projection step
    diversity_dgp <- pred_vec %>%
      group_by(PlotID, DGP) %>%
      summarise(TPH_sum = sum(TPH), .groups = "drop") %>%
      group_by(PlotID) %>%
      mutate(
        p = TPH_sum / sum(TPH_sum),
        Shannon_DGP = -sum(p * log(p), na.rm = TRUE),
        Simpson_DGP = sum(p^2, na.rm = TRUE)
      ) %>%
      select(PlotID, Shannon_DGP, Simpson_DGP) %>%
      distinct(PlotID, .keep_all = TRUE)
    
    diversity_spcd <- pred_vec %>%
      group_by(PlotID, SPCD) %>%
      summarise(TPH_sum = sum(TPH), .groups = "drop") %>%
      group_by(PlotID) %>%
      mutate(
        p = TPH_sum / sum(TPH_sum),
        Shannon_SPCD = -sum(p * log(p), na.rm = TRUE),
        Simpson_SPCD = sum(p^2, na.rm = TRUE)
      ) %>%
      select(PlotID, Shannon_SPCD, Simpson_SPCD) %>%
      distinct(PlotID, .keep_all = TRUE)
    
    pred_vec <- pred_vec %>%
      select(-any_of(c(
        "Shannon_DGP",
        "Simpson_DGP",
        "Shannon_SPCD",
        "Simpson_SPCD"
      ))) %>%
      left_join(diversity_dgp, by = "PlotID") %>%
      left_join(diversity_spcd, by = "PlotID")
  }
  
  # --------------------------------------------------------------
  # Reshape final projected plot state
  # --------------------------------------------------------------
  
  pred_wide <- pred_vec %>%
    select(
      PlotID, dYR, PrevB, PrevN,
      Shannon_DGP, Simpson_DGP,
      Shannon_SPCD, Simpson_SPCD,
      S_D, TPH
    ) %>%
    rename(B = PrevB, N = PrevN) %>%
    pivot_wider(names_from = S_D, values_from = TPH)
  
  list(pred = pred_wide, comp = component_tracker)
}

# ------------------------------------------------------------------
# 8. Run forward projection validation
# ------------------------------------------------------------------

start_time <- Sys.time()

t1 <- t1_all
t2 <- t2_all %>%
  filter(PlotID %in% t1_all$PlotID)

# ------------------------------------------------------------------
# 9. Set up parallel processing
# ------------------------------------------------------------------

cores <- 30

cl <- makeCluster(cores)
registerDoParallel(cl)

clusterEvalQ(cl, {
  library(tidyverse)
  library(ranger)
  library(mlr)
})

clusterExport(
  cl,
  varlist = c(
    "project_plot",
    "all_dbh_vec",
    "drc_dbh_vec",
    "mortality_model",
    "growth_model",
    "recruitment_model"
  ),
  envir = environment()
)

# ------------------------------------------------------------------
# 10. Project each plot in parallel
# ------------------------------------------------------------------

predictions_list <- foreach(
  i = seq_len(nrow(t1)),
  .packages = c("tidyverse", "ranger", "mlr"),
  .export = c("project_plot")
) %dopar% {
  project_plot(
    plt_vec = t1[i, ],
    all_dbh_vec = all_dbh_vec,
    drc_dbh_vec = drc_dbh_vec,
    mortality_model = mortality_model,
    growth_model = growth_model,
    recruitment_model = recruitment_model
  )
}

stopCluster(cl)
registerDoSEQ()

# ------------------------------------------------------------------
# 11. Combine projection outputs
# ------------------------------------------------------------------

predictions <- bind_rows(lapply(predictions_list, `[[`, "pred"))

component_tracker <- bind_rows(lapply(predictions_list, `[[`, "comp"))

truth <- t2_all %>%
  filter(PlotID %in% t1_all$PlotID) %>%
  distinct(PlotID, .keep_all = TRUE) %>%
  select(PlotID, B, N) %>%
  rename(trueB = B, trueN = N)

final_df <- predictions %>%
  left_join(truth, by = "PlotID") %>%
  rename(predB = B, predN = N) %>%
  select(PlotID, dYR, predB, predN, trueB, trueN, everything())

# ------------------------------------------------------------------
# 12. Save validation outputs
# ------------------------------------------------------------------

write.csv(
  final_df,
  file.path(output_dir, "all_predictions_all.csv"),
  row.names = FALSE
)

write.csv(
  component_tracker,
  file.path(output_dir, "component_predictions_all.csv"),
  row.names = FALSE
)

cat("Forward projection validation completed in:\n")
print(Sys.time() - start_time)

# ------------------------------------------------------------------
# End of AFmatrix forward projection validation pipeline
# ------------------------------------------------------------------
```
