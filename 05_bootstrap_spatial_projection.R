###############################################################################
# AFmatrix Bootstrap Spatial Projection Pipeline
#
# Description:
# Projects African forest structure from 2010–2100 under constant climate,
# SSP1-2.6, and SSP5-8.5 scenarios using trained demographic models.
#
# Outputs:
#   - Annual basal area projections
#   - Stem density projections
#   - Diversity projections
#   - Bootstrap uncertainty estimates
#
# Associated manuscript:
# A harmonized continental dataset of forest demographic processes and
# structural projections across African forests
###############################################################################
# ------------------------------------------------------------------
# Run bootstrap model ensembles
# ------------------------------------------------------------------
# Each bootstrap replicate consists of one mortality model,
# one growth model, and one recruitment model trained from the
# same bootstrap resample.
#
# Example:
#
# Bootstrap 1:
#   model_M_ranger.rds
#   model_dD_ranger.rds
#   model_R_ranger.rds
#
# Bootstrap 2:
#   model_M_ranger.rds
#   model_dD_ranger.rds
#   model_R_ranger.rds
#
# ...
#
# Bootstrap 10:
#   model_M_ranger.rds
#   model_dD_ranger.rds
#   model_R_ranger.rds
#
# Projections are performed independently for each ensemble and
# summarized across ensembles.
# ------------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(ranger)
  library(stats)
  library(dplyr)
  library(mlr)
  library(data.table)
  library(doParallel)
  library(foreach)
})

run_projection_bootstrap <- function(
    model_dirs,
    clim_data_dir,
    data_dir,
    chunk_name,
    output_dir,
    summary_dir,
    scenario_name = c("constant", "ssp126", "ssp585"),
    n_boot_cores = 10
) {
  scenario_name <- tolower(scenario_name)
  scenario_name <- match.arg(scenario_name, choices = c("constant", "ssp126", "ssp585"))
  
  cat("====================================\n")
  cat("Running bootstrap projection\n")
  cat("Scenario     :", scenario_name, "\n")
  cat("Chunk        :", chunk_name, "\n")
  cat("Model sets   :", length(model_dirs), "\n")
  cat("Climate dir  :", clim_data_dir, "\n")
  cat("Data dir     :", data_dir, "\n")
  cat("Output dir   :", output_dir, "\n")
  cat("Summary dir  :", summary_dir, "\n")
  cat("Boot cores   :", n_boot_cores, "\n")
  cat("====================================\n")
  
  if (!dir.exists(summary_dir)) dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  chunk_id <- tools::file_path_sans_ext(chunk_name)
  
  # --------------------------------------------------------------------------
  # Shared inputs
  # --------------------------------------------------------------------------
  Biomass <- as.data.frame(fread("BIOMASS_AF.csv")) %>%
    mutate(SPCD = as.factor(SPCD), DGP = as.numeric(DGP))
  
  dffinal <- as.data.frame(fread("/depot/liang292/data/Desmond/New_Africa/dffinal_Africa.csv"))
  
  dbh_mean_all <- dffinal %>%
    group_by(DGP) %>%
    summarise(DBH = mean(DBH, na.rm = TRUE), .groups = "drop")
  
  ref <- tibble(DGP = 1:20) %>%
    left_join(dbh_mean_all %>% rename(DBH_all = DBH), by = "DGP") %>%
    mutate(DBH = coalesce(DBH_all))
  
  all_dbh_vec <- ref$DBH_all
  drc_dbh_vec <- ref$DBH
  
  data_file <- file.path(data_dir, chunk_name)
  if (!file.exists(data_file)) stop("Chunk file not found: ", data_file)
  
  # --------------------------------------------------------------------------
  # Climate preparation
  # --------------------------------------------------------------------------
  future_grid   <- readRDS(file.path(clim_data_dir, "grid_3km_forest_extent_future.rds"))
  constant_grid <- readRDS(file.path(clim_data_dir, "grid_3km_forest_extent_constant_cov.rds"))
  t1_all_raw    <- as.data.frame(fread(data_file)) %>%
    distinct(PlotID, .keep_all = TRUE)
  
  future_grid[is.na(future_grid)]     <- 0
  constant_grid[is.na(constant_grid)] <- 0
  t1_all_raw[is.na(t1_all_raw)]       <- 0
  
  constant_grid <- constant_grid %>% select(-any_of(c("Longitude", "Latitude")))
  
  pet_lm <- lm(C21 ~ ., data = constant_grid %>% select(C1:C19, C21))
  
  t1_all_with_clim <- t1_all_raw %>%
    left_join(constant_grid, by = "PlotID")
  
  df_filtered <- future_grid %>%
    filter(PlotID %in% t1_all_with_clim$PlotID)
  
  climate_2010 <- t1_all_with_clim %>%
    select(PlotID, C1:C19)
  
  reorder_bios <- function(D) {
    D <- as.data.frame(D)
    
    if (!"PlotID" %in% names(D)) {
      stop("PlotID column is missing.")
    }
    
    nm <- names(D)[names(D) != "PlotID"]
    
    if (length(nm) == 0) {
      stop("No scenario climate columns found after PlotID.")
    }
    
    bio_num <- as.integer(sub("^.*bio(\\d+).*", "\\1", tolower(nm)))
    
    if (any(is.na(bio_num))) {
      stop("Could not parse bio numbers from: ",
           paste(nm[is.na(bio_num)], collapse = ", "))
    }
    
    D[, c("PlotID", nm[order(bio_num)]), drop = FALSE]
  }
  
  interpolate_climate <- function(start_data, end_data, years_range) {
    start_year <- years_range[1]
    end_year   <- years_range[length(years_range)]
    
    merged_data <- merge(start_data, end_data, by = "PlotID", suffixes = c("_start", "_end"))
    
    start_cols <- grep("_start$", colnames(merged_data), value = TRUE)
    end_cols   <- grep("_end$", colnames(merged_data), value = TRUE)
    
    if (length(start_cols) != length(end_cols)) {
      stop("Mismatch in number of start and end climate columns.")
    }
    
    start_values <- as.matrix(merged_data[, start_cols, drop = FALSE])
    end_values   <- as.matrix(merged_data[, end_cols, drop = FALSE])
    increment    <- (end_values - start_values) / (end_year - start_year)
    
    interpolated_data <- vector("list", length(years_range))
    
    for (k in seq_along(years_range)) {
      year <- years_range[k]
      delta_years <- year - start_year
      interpolated_year <- merged_data[, c("PlotID", start_cols), drop = FALSE]
      interpolated_year[, -1] <- start_values + delta_years * increment
      interpolated_year$Year <- year
      colnames(interpolated_year) <- gsub("_start", "", colnames(interpolated_year))
      interpolated_data[[k]] <- interpolated_year
    }
    
    bind_rows(interpolated_data)
  }
  
  build_scenario_climate <- function(scenario_name) {
    
    if (scenario_name == "constant") {
      clim_const <- t1_all_with_clim %>%
        select(PlotID, C1:C19) %>%
        distinct()
      
      years <- 2010:2100
      Climate_data <- bind_rows(lapply(years, function(y) {
        clim_const %>% mutate(Year = y)
      }))
      
      Climate_data <- Climate_data %>%
        select(PlotID, Year, C1:C19) %>%
        mutate(
          C3  = ifelse(C7 == 0, NA, (C2 / C7) * 100),
          C21 = predict(pet_lm, newdata = select(., C1:C19)),
          C20 = (C12 / C21) * 100
        )
      
      Climate_data[is.na(Climate_data)] <- 0
      return(Climate_data)
    }
    
    scenario_prefix <- switch(
      scenario_name,
      ssp126 = "ssp126_bio",
      ssp585 = "ssp585_bio"
    )
    
    get_period_cols <- function(df, scenario_prefix, period_regex) {
      df <- as.data.frame(df)
      nm <- names(df)
      
      cols <- nm[grepl(scenario_prefix, nm, fixed = TRUE) & grepl(period_regex, nm)]
      
      cat("Scenario:", scenario_prefix, "| regex:", period_regex, "| matched cols:", length(cols), "\n")
      
      if (!"PlotID" %in% nm) {
        stop("PlotID is not present in df.")
      }
      
      if (length(cols) == 0) {
        stop(
          "No columns found for scenario_prefix = ", scenario_prefix,
          " and period_regex = ", period_regex,
          ". Example available names: ",
          paste(head(nm, 30), collapse = ", ")
        )
      }
      
      out <- df[, c("PlotID", cols), drop = FALSE]
      
      if (!"PlotID" %in% names(out)) {
        stop("PlotID was lost inside get_period_cols.")
      }
      
      out
    }
    
    climate_2040 <- get_period_cols(df_filtered, scenario_prefix, "2011[._-]?2040")
    climate_2070 <- get_period_cols(df_filtered, scenario_prefix, "2041[._-]?2070")
    climate_2100 <- get_period_cols(df_filtered, scenario_prefix, "2071[._-]?2100")
    
    climate_2040 <- reorder_bios(climate_2040)
    climate_2070 <- reorder_bios(climate_2070)
    climate_2100 <- reorder_bios(climate_2100)
    
    cat("Scenario prefix:", scenario_prefix, "\n")
    cat("climate_2040 ncol:", ncol(climate_2040), "\n")
    cat("climate_2070 ncol:", ncol(climate_2070), "\n")
    cat("climate_2100 ncol:", ncol(climate_2100), "\n")
    
    if (ncol(climate_2040) != 20) {
      stop("climate_2040 has ", ncol(climate_2040), " columns; expected 20. Columns found: ",
           paste(names(climate_2040), collapse = ", "))
    }
    if (ncol(climate_2070) != 20) {
      stop("climate_2070 has ", ncol(climate_2070), " columns; expected 20. Columns found: ",
           paste(names(climate_2070), collapse = ", "))
    }
    if (ncol(climate_2100) != 20) {
      stop("climate_2100 has ", ncol(climate_2100), " columns; expected 20. Columns found: ",
           paste(names(climate_2100), collapse = ", "))
    }
    
    colnames(climate_2040) <- c("PlotID", paste0("C", 1:19))
    colnames(climate_2070) <- c("PlotID", paste0("C", 1:19))
    colnames(climate_2100) <- c("PlotID", paste0("C", 1:19))
    
    climate_2010_2040 <- interpolate_climate(climate_2010, climate_2040, 2010:2040)
    climate_2041_2070 <- interpolate_climate(climate_2040, climate_2070, 2041:2070)
    climate_2071_2100 <- interpolate_climate(climate_2070, climate_2100, 2071:2100)
    
    Climate_data <- bind_rows(climate_2010_2040, climate_2041_2070, climate_2071_2100) %>%
      select(PlotID, Year, C1:C19) %>%
      mutate(
        C3  = ifelse(C7 == 0, NA, (C2 / C7) * 100),
        C21 = predict(pet_lm, newdata = select(., C1:C19)),
        C20 = (C12 / C21) * 100
      )
    
    Climate_data[is.na(Climate_data)] <- 0
    Climate_data
  }
  
  Climate_data <- build_scenario_climate(scenario_name)
  climate_cols <- paste0("C", 1:21)
  Climate_data_split <- split(Climate_data, Climate_data$PlotID)
  
  # --------------------------------------------------------------------------
  # Memory check
  # --------------------------------------------------------------------------
  cat("\n===== MEMORY CHECK =====\n")
  cat("future_grid:        ", format(object.size(future_grid), units = "GB"), "\n")
  cat("constant_grid:      ", format(object.size(constant_grid), units = "GB"), "\n")
  cat("t1_all_with_clim:   ", format(object.size(t1_all_with_clim), units = "GB"), "\n")
  cat("Climate_data:       ", format(object.size(Climate_data), units = "GB"), "\n")
  cat("Climate_data_split: ", format(object.size(Climate_data_split), units = "GB"), "\n")
  cat("Biomass:            ", format(object.size(Biomass), units = "MB"), "\n")
  cat("dffinal:            ", format(object.size(dffinal), units = "GB"), "\n")
  
  m_test <- readRDS(file.path(model_dirs[1], "model_M_ranger.rds"))
  u_test <- readRDS(file.path(model_dirs[1], "model_dD_ranger.rds"))
  r_test <- readRDS(file.path(model_dirs[1], "model_R_ranger.rds"))
  cat("model_M_ranger:     ", format(object.size(m_test), units = "GB"), "\n")
  cat("model_dD_ranger:    ", format(object.size(u_test), units = "GB"), "\n")
  cat("model_R_ranger:     ", format(object.size(r_test), units = "GB"), "\n")
  cat("========================\n\n")
  rm(m_test, u_test, r_test)
  gc()
  
  # --------------------------------------------------------------------------
  # Prediction helpers
  # --------------------------------------------------------------------------
  get_model_features <- function(mod) {
    if (!is.null(mod$features)) return(mod$features)
    if (!is.null(mod$learner.model$forest$independent.variable.names)) {
      return(mod$learner.model$forest$independent.variable.names)
    }
    stop("Could not determine model features.")
  }
  
  predict_model <- function(mod, newdata) {
    if (!is.null(mod$learner)) {
      return(predict(mod, newdata = newdata)$data$response)
    }
    if (!is.null(mod$forest)) {
      return(predict(mod, data = newdata)$predictions)
    }
    stop("Unsupported model object.")
  }
  
  calc_diversity <- function(x) {
    x <- x[is.finite(x) & x > 0]
    if (length(x) == 0 || sum(x) == 0) {
      return(c(shannon = 0, simpson = 0))
    }
    p <- x / sum(x)
    c(
      shannon = -sum(p * log(p), na.rm = TRUE),
      simpson = sum(p^2, na.rm = TRUE)
    )
  }
  
  project_plot <- function(plt_vec, m, u, r) {
    plot_id <- plt_vec$PlotID[1]
    
    s_cols <- grep("^S\\d{2}_D\\d{2}$", names(plt_vec), value = TRUE)
    if (length(s_cols) == 0) {
      stop(sprintf(
        "No Sxx_Dyy columns found for PlotID=%s. First 10 cols: %s",
        as.character(plot_id),
        paste(head(names(plt_vec), 10), collapse = ", ")
      ))
    }
    
    plot_climate <- Climate_data_split[[as.character(plot_id)]]
    if (is.null(plot_climate) || nrow(plot_climate) == 0) {
      stop("No climate data found for PlotID: ", plot_id)
    }
    plot_climate <- plot_climate[order(plot_climate$Year), c("Year", climate_cols), drop = FALSE]
    
    DBH <- all_dbh_vec
    if (grepl("DRC", plot_id)) DBH <- drc_dbh_vec
    
    pred_vec <- plt_vec %>%
      pivot_longer(cols = all_of(s_cols), names_to = "S_D", values_to = "TPH") %>%
      mutate(
        SPCD    = as.factor(as.numeric(substr(S_D, 2, 3))),
        DGP     = as.numeric(substr(S_D, 6, 7)),
        PrevDGP = DGP,
        PrevDBH = DBH[DGP]
      ) %>%
      group_by(PlotID) %>%
      mutate(
        PrevB = sum((TPH * (DBH[DGP]^2 / 40000) * pi), na.rm = TRUE),
        PrevN = sum(TPH, na.rm = TRUE),
        Hs = n_distinct(SPCD[TPH > 0]),
        Hd = n_distinct(DGP[TPH > 0])
      ) %>%
      ungroup()
    
    present_tbl <- pred_vec %>%
      group_by(SPCD) %>%
      summarise(present = any(TPH > 0), .groups = "drop")
    
    pred_vec <- pred_vec %>%
      left_join(present_tbl, by = "SPCD") %>%
      left_join(Biomass, by = c("SPCD", "DGP")) %>%
      mutate(
        mean_biomass_Mg = ifelse(is.na(mean_biomass_Mg), 0, mean_biomass_Mg),
        biomass_ha1 = TPH * mean_biomass_Mg
      )
    
    if (!"mean_biomass_Mg" %in% names(pred_vec)) {
      stop("mean_biomass_Mg not found after Biomass join. Columns are: ",
           paste(names(pred_vec), collapse = ", "))
    }
    
    dgp_sums_init <- pred_vec %>%
      group_by(DGP) %>%
      summarise(TPH_sum = sum(TPH), .groups = "drop")
    
    spcd_sums_init <- pred_vec %>%
      group_by(SPCD) %>%
      summarise(TPH_sum = sum(TPH), .groups = "drop")
    
    div_dgp_init  <- calc_diversity(dgp_sums_init$TPH_sum)
    div_spcd_init <- calc_diversity(spcd_sums_init$TPH_sum)
    
    pred_vec <- pred_vec %>%
      mutate(
        Shannon_DGP  = div_dgp_init["shannon"],
        Simpson_DGP  = div_dgp_init["simpson"],
        Shannon_SPCD = div_spcd_init["shannon"],
        Simpson_SPCD = div_spcd_init["simpson"]
      )
    
    required_m_vars <- get_model_features(m)
    required_u_vars <- get_model_features(u)
    required_r_vars <- get_model_features(r)
    
    missing_m_vars <- setdiff(required_m_vars, names(pred_vec))
    missing_u_vars <- setdiff(required_u_vars, names(pred_vec))
    missing_r_vars <- setdiff(required_r_vars, names(pred_vec))
    
    if (length(missing_m_vars) > 0) stop("Missing variables for mortality model: ", paste(missing_m_vars, collapse = ", "))
    if (length(missing_u_vars) > 0) stop("Missing variables for upgrowth model: ", paste(missing_u_vars, collapse = ", "))
    if (length(missing_r_vars) > 0) stop("Missing variables for recruitment model: ", paste(missing_r_vars, collapse = ", "))
    
    pred_vec <- pred_vec %>%
      select(-matches("^C([1-9]|1[0-9])$"), -any_of(c("C20", "C21")))
    
    summary_results <- vector("list", nrow(plot_climate))
    
    for (year_idx in seq_len(nrow(plot_climate))) {
      year <- plot_climate$Year[year_idx]
      current_climate <- plot_climate[year_idx, climate_cols, drop = FALSE]
      
      for (cc in climate_cols) {
        pred_vec[[cc]] <- current_climate[[cc]][1]
      }
      
      pred_vec <- pred_vec %>%
        mutate(
          mort    = predict_model(m, pred_vec[, required_m_vars, drop = FALSE]),
          up      = predict_model(u, pred_vec[, required_u_vars, drop = FALSE]) / 5,
          rec_raw = predict_model(r, pred_vec[, required_r_vars, drop = FALSE]),
          rec     = ifelse(DGP == 1 & present, pmax(rec_raw, 0), 0),
          up      = ifelse(DGP >= 20 | up < 0, 0, up),
          TPH_1   = TPH,
          stasis  = TPH * (1 - mort - up)
        ) %>%
        group_by(SPCD) %>%
        mutate(added = ifelse(DGP == 1, rec, lag((up * TPH), order_by = DGP))) %>%
        ungroup() %>%
        replace(is.na(.), 0) %>%
        group_by(SPCD) %>%
        mutate(up_vec = ifelse(DGP == 1, 0, lag((TPH_1 * up), order_by = DGP))) %>%
        ungroup() %>%
        replace(is.na(.), 0)
      
      ba_per_tree <- (pi * (DBH[pred_vec$DGP]^2)) / 40000
      
      BA_prev_class <- pred_vec$TPH_1 * ba_per_tree
      B_prev <- sum(BA_prev_class, na.rm = TRUE)
      
      mort_BA_class <- pred_vec$TPH_1 * pred_vec$mort * ba_per_tree
      M_BA <- sum(mort_BA_class, na.rm = TRUE)
      
      rec_BA_class <- ifelse(pred_vec$DGP == 1, pred_vec$rec * ba_per_tree, 0)
      R_BA <- sum(rec_BA_class, na.rm = TRUE)
      
      pred_vec <- pred_vec %>%
        mutate(
          TPH = stasis + added,
          Hs = n_distinct(SPCD[TPH > 0]),
          Hd = n_distinct(DGP[TPH > 0]),
          PrevB = sum((TPH * (DBH[DGP]^2 / 40000) * pi), na.rm = TRUE),
          PrevN = sum(TPH),
          rec_BA  = ifelse(DGP == 1, rec * (pi * (DBH[DGP]^2) / 40000), 0),
          up_BA   = ifelse(DGP > 1, (up_vec - TPH_1 * up) * (pi * (DBH[DGP]^2) / 40000), 0),
          mort_BA = TPH_1 * mort * (pi * (DBH[DGP]^2) / 40000),
          biomass_loss_mort = TPH_1 * mort * mean_biomass_Mg,
          biomass_gain_up   = (up_vec - TPH_1 * up) * mean_biomass_Mg,
          biomass_gain_up01 = up_vec * mean_biomass_Mg,
          biomass_gain_rec  = ifelse(DGP == 1, rec * mean_biomass_Mg, 0),
          biomass_ha        = TPH * mean_biomass_Mg
        )
      
      dgp_sums <- pred_vec %>%
        group_by(DGP) %>%
        summarise(TPH_sum = sum(TPH), .groups = "drop")
      
      spcd_sums <- pred_vec %>%
        group_by(SPCD) %>%
        summarise(TPH_sum = sum(TPH), .groups = "drop")
      
      div_dgp  <- calc_diversity(dgp_sums$TPH_sum)
      div_spcd <- calc_diversity(spcd_sums$TPH_sum)
      
      pred_vec <- pred_vec %>%
        mutate(
          Shannon_DGP  = div_dgp["shannon"],
          Simpson_DGP  = div_dgp["simpson"],
          Shannon_SPCD = div_spcd["shannon"],
          Simpson_SPCD = div_spcd["simpson"]
        )
      
      BA_end_class <- pred_vec$TPH * ba_per_tree
      B_end <- sum(BA_end_class, na.rm = TRUE)
      
      Delta_B <- B_end - B_prev
      G_BA    <- Delta_B - R_BA + M_BA
      
      summary_results[[year_idx]] <- tibble(
        PlotID = plot_id,
        Year = year,
        mean_B = mean(pred_vec$PrevB, na.rm = TRUE),
        mean_N = mean(pred_vec$PrevN, na.rm = TRUE),
        mean_biomass_ha = sum(pred_vec$biomass_ha, na.rm = TRUE),
        mean_biomass_ha1 = sum(pred_vec$biomass_ha1, na.rm = TRUE),
        mean_Hd = mean(pred_vec$Hd, na.rm = TRUE),
        mean_Hs = mean(pred_vec$Hs, na.rm = TRUE),
        mean_Shannon_DGP = div_dgp["shannon"],
        mean_Simpson_DGP = div_dgp["simpson"],
        mean_Shannon_SPCD = div_spcd["shannon"],
        mean_Simpson_SPCD = div_spcd["simpson"],
        net_gain_BA = G_BA,
        net_rec_BA = R_BA,
        net_loss_BA = M_BA,
        total_net_BA = Delta_B
      )
      
      pred_vec <- pred_vec %>%
        select(-any_of(climate_cols))
    }
    
    bind_rows(summary_results)
  }
  
  # --------------------------------------------------------------------------
  # Run bootstrap model sets in parallel
  # --------------------------------------------------------------------------
  n_boot_cores <- min(n_boot_cores, length(model_dirs))
  cat("Running", length(model_dirs), "bootstrap sets using", n_boot_cores, "cores\n")
  
  cluster_type <- if (.Platform$OS.type == "unix") "FORK" else "PSOCK"
  cl <- makeCluster(n_boot_cores, type = cluster_type)
  registerDoParallel(cl)
  
  bootstrap_results <- foreach(
    b = seq_along(model_dirs),
    .packages = c("dplyr", "tidyverse", "ranger", "mlr", "data.table"),
    .export = c(
      "project_plot",
      "get_model_features",
      "predict_model",
      "calc_diversity",
      "t1_all_with_clim",
      "Climate_data_split",
      "Biomass",
      "all_dbh_vec",
      "drc_dbh_vec",
      "climate_cols"
    )
  ) %dopar% {
    model_dir <- model_dirs[b]
    cat("Running bootstrap set", b, "of", length(model_dirs), ":", model_dir, "\n")
    
    m <- readRDS(file.path(model_dir, "model_M_ranger.rds"))
    u <- readRDS(file.path(model_dir, "model_dD_ranger.rds"))
    r <- readRDS(file.path(model_dir, "model_R_ranger.rds"))
    
    all_summaries_list <- vector("list", nrow(t1_all_with_clim))
    
    for (i in seq_len(nrow(t1_all_with_clim))) {
      if (i == 1 || i %% 10 == 0 || i == nrow(t1_all_with_clim)) {
        cat("  bootstrap", b, "- row", i, "of", nrow(t1_all_with_clim), "\n")
        flush.console()
      }
      
      all_summaries_list[[i]] <- project_plot(t1_all_with_clim[i, , drop = FALSE], m, u, r)
    }
    
    all_summaries_b <- bind_rows(all_summaries_list)
    all_summaries_b$bootstrap_id <- b
    rm(all_summaries_list, m, u, r)
    gc()
    all_summaries_b
  }
  
  stopCluster(cl)
  
  all_boot <- bind_rows(bootstrap_results)
  
  aggregated <- all_boot %>%
    group_by(PlotID, Year) %>%
    summarise(
      mean_B_mean = mean(mean_B, na.rm = TRUE),
      mean_B_sd   = sd(mean_B, na.rm = TRUE),
      mean_B_se   = mean_B_sd / sqrt(dplyr::n()),
      mean_B_ci_low  = quantile(mean_B, 0.025, na.rm = TRUE),
      mean_B_ci_high = quantile(mean_B, 0.975, na.rm = TRUE),
      
      mean_N_mean = mean(mean_N, na.rm = TRUE),
      mean_N_sd   = sd(mean_N, na.rm = TRUE),
      mean_N_se   = mean_N_sd / sqrt(dplyr::n()),
      mean_N_ci_low  = quantile(mean_N, 0.025, na.rm = TRUE),
      mean_N_ci_high = quantile(mean_N, 0.975, na.rm = TRUE),
      
      mean_biomass_ha_mean = mean(mean_biomass_ha, na.rm = TRUE),
      mean_biomass_ha_sd   = sd(mean_biomass_ha, na.rm = TRUE),
      mean_biomass_ha_se   = mean_biomass_ha_sd / sqrt(dplyr::n()),
      mean_biomass_ha_ci_low  = quantile(mean_biomass_ha, 0.025, na.rm = TRUE),
      mean_biomass_ha_ci_high = quantile(mean_biomass_ha, 0.975, na.rm = TRUE),
      
      net_gain_BA_mean = mean(net_gain_BA, na.rm = TRUE),
      net_gain_BA_sd   = sd(net_gain_BA, na.rm = TRUE),
      net_gain_BA_se   = net_gain_BA_sd / sqrt(dplyr::n()),
      net_gain_BA_ci_low  = quantile(net_gain_BA, 0.025, na.rm = TRUE),
      net_gain_BA_ci_high = quantile(net_gain_BA, 0.975, na.rm = TRUE),
      
      net_rec_BA_mean = mean(net_rec_BA, na.rm = TRUE),
      net_rec_BA_sd   = sd(net_rec_BA, na.rm = TRUE),
      net_rec_BA_se   = net_rec_BA_sd / sqrt(dplyr::n()),
      net_rec_BA_ci_low  = quantile(net_rec_BA, 0.025, na.rm = TRUE),
      net_rec_BA_ci_high = quantile(net_rec_BA, 0.975, na.rm = TRUE),
      
      net_loss_BA_mean = mean(net_loss_BA, na.rm = TRUE),
      net_loss_BA_sd   = sd(net_loss_BA, na.rm = TRUE),
      net_loss_BA_se   = net_loss_BA_sd / sqrt(dplyr::n()),
      net_loss_BA_ci_low  = quantile(net_loss_BA, 0.025, na.rm = TRUE),
      net_loss_BA_ci_high = quantile(net_loss_BA, 0.975, na.rm = TRUE),
      
      total_net_BA_mean = mean(total_net_BA, na.rm = TRUE),
      total_net_BA_sd   = sd(total_net_BA, na.rm = TRUE),
      total_net_BA_se   = total_net_BA_sd / sqrt(dplyr::n()),
      total_net_BA_ci_low  = quantile(total_net_BA, 0.025, na.rm = TRUE),
      total_net_BA_ci_high = quantile(total_net_BA, 0.975, na.rm = TRUE),
      
      n_boot = dplyr::n(),
      .groups = "drop"
    )
  
  agg_file <- file.path(summary_dir, paste0("summary_", chunk_id, "_bootstrap_aggregated.csv"))
  write.csv(aggregated, agg_file, row.names = FALSE)
  
  cat("Saved aggregated bootstrap summary:", agg_file, "\n")
  
  invisible(aggregated)
}



