```r
###############################################################################
# AFmatrix Covariate Extraction Pipeline
#
# Description:
# This script extracts environmental covariates for AFmatrix input datasets using
# plot longitude and latitude coordinates. Extracted covariates include
# anthropogenic, bioclimatic, aridity, potential evapotranspiration, soil, and
# topographic variables.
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

library(sp)
library(raster)
library(sf)
library(stars)
library(tidyverse)
library(dplyr)

# ------------------------------------------------------------------
# 2. Define directories
# ------------------------------------------------------------------
# Replace these placeholder paths with the appropriate local or HPC paths.

project_dir <- "PATH_TO_PROJECT_DIRECTORY"
covariate_dir <- "PATH_TO_COVARIATE_DIRECTORY"
arcgis_dir <- "PATH_TO_ARCGIS_DIRECTORY"

main_output_dir <- file.path(project_dir, "Covariate_Outputs_and_Models_AF")
plot_output_dir <- file.path(project_dir, "Plot_climate")

dir.create(main_output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(plot_output_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------
# 3. Define covariate extraction function
# ------------------------------------------------------------------

extract_covariates <- function(dat, covariate_dir, arcgis_dir) {
  
  # Check required coordinate columns
  if (!all(c("Longitude", "Latitude") %in% colnames(dat))) {
    stop("Input dataset must contain Longitude and Latitude columns.")
  }
  
  # Convert input data to spatial points
  points_t <- dat
  coordinates(points_t) <- ~ Longitude + Latitude
  proj4string(points_t) <- CRS("+init=epsg:4326")
  
  coord_xy <- data.frame(coordinates(points_t))
  df_cov <- as.data.frame(points_t)
  
  # ----------------------------------------------------------------
  # 3.1 Anthropogenic covariates
  # ----------------------------------------------------------------
  
  hfp_2009 <- raster(file.path(arcgis_dir, "HumFootPrint", "hfp2009"))
  hfp_1993 <- raster(file.path(arcgis_dir, "HumFootPrint", "hfp1993"))
  
  h1 <- raster::extract(hfp_2009, coord_xy, method = "simple", df = TRUE)
  h2 <- raster::extract(hfp_1993, coord_xy, method = "simple", df = TRUE)
  
  names(h1) <- c("ID", "Anthr_2009")
  names(h2) <- c("ID", "Anthr_1993")
  
  df_cov$H1 <- h1$Anthr_2009
  df_cov$H2 <- h1$Anthr_2009 - h2$Anthr_1993
  
  cat("- Finished anthropogenic covariates -\n")
  
  # ----------------------------------------------------------------
  # 3.2 Bioclimatic covariates from CHELSA
  # ----------------------------------------------------------------
  
  chelsa_dir <- file.path(covariate_dir, "CHELSA_historic", "historic_normals")
  
  for (i in 1:19) {
    chelsa_file <- file.path(
      chelsa_dir,
      paste0("CHELSA_bio", i, "_1981-2010_V.2.1.tif")
    )
    
    r <- raster(chelsa_file)
    
    extracted_values <- raster::extract(
      x = r,
      y = df_cov[, c("Longitude", "Latitude")],
      method = "simple",
      df = TRUE
    )
    
    df_cov[[paste0("C", i)]] <- extracted_values[, 2]
    
    rm(r, extracted_values)
  }
  
  cat("- Finished CHELSA bioclimatic covariates -\n")
  
  # ----------------------------------------------------------------
  # 3.3 Aridity index and potential evapotranspiration
  # ----------------------------------------------------------------
  
  ai_et_dir <- file.path(covariate_dir, "Global_AI_ET")
  
  aridity_raster <- raster(file.path(ai_et_dir, "ai_v3_yr.tif"))
  aridity_values <- raster::extract(
    x = aridity_raster,
    y = df_cov[, c("Longitude", "Latitude")],
    method = "simple",
    df = TRUE
  )
  df_cov$C20 <- aridity_values[, 2]
  
  pet_raster <- raster(file.path(ai_et_dir, "et0_v3_yr.tif"))
  pet_values <- raster::extract(
    x = pet_raster,
    y = df_cov[, c("Longitude", "Latitude")],
    method = "simple",
    df = TRUE
  )
  df_cov$C21 <- pet_values[, 2]
  
  cat("- Finished aridity index and potential evapotranspiration -\n")
  
  # ----------------------------------------------------------------
  # 3.4 Soil covariates from WISE30sec
  # ----------------------------------------------------------------
  
  soil_gis_dir <- file.path(covariate_dir, "Soil_WISE30sec", "GISfiles")
  soil_table_dir <- file.path(covariate_dir, "Soil_WISE30sec", "Interchangeable_format")
  
  soil_raster <- raster(file.path(soil_gis_dir, "wise30sec_fin"))
  
  soil_extracted <- raster::extract(
    x = soil_raster,
    y = df_cov[, c("Longitude", "Latitude")],
    method = "simple",
    df = TRUE
  )
  
  soil_raster_attributes <- data.frame(soil_raster@data@attributes)
  soil_codes <- soil_raster_attributes[
    match(soil_extracted[, 2], soil_raster_attributes[, 2]),
    7
  ]
  
  soil_table <- read.table(
    file.path(soil_table_dir, "HW30s_FULL.txt"),
    sep = ",",
    header = TRUE
  )
  
  df_cov$O1 <- soil_table[match(soil_codes, soil_table[, 1]), 20] # Bulk density
  df_cov$O5 <- soil_table[match(soil_codes, soil_table[, 1]), 26] # Total nitrogen
  df_cov$O4 <- soil_table[match(soil_codes, soil_table[, 1]), 28] # C/N ratio
  df_cov$O2 <- soil_table[match(soil_codes, soil_table[, 1]), 44] # Soil pH
  df_cov$O3 <- soil_table[match(soil_codes, soil_table[, 1]), 50] # Electrical conductivity
  
  cat("- Finished soil covariates -\n")
  
  # ----------------------------------------------------------------
  # 3.5 Topographic covariates
  # ----------------------------------------------------------------
  
  topo_dir <- file.path(covariate_dir, "Topography_Amatulli_etal")
  
  topo_files <- c(
    "aspectcosine_1KMmn_GMTEDmd.tif",
    "aspectsine_1KMmn_GMTEDmd.tif",
    "dx_1KMmn_GMTEDmd.tif",
    "dxx_1KMmn_GMTEDmd.tif",
    "dy_1KMmn_GMTEDmd.tif",
    "dyy_1KMmn_GMTEDmd.tif",
    "pcurv_1KMmn_GMTEDmd.tif",
    "roughness_1KMmn_GMTEDmd.tif",
    "slope_1KMmn_GMTEDmd.tif",
    "tcurv_1KMmn_GMTEDmd.tif",
    "tpi_1KMmn_GMTEDmd.tif",
    "tri_1KMmn_GMTEDmd.tif",
    "elevation_1KMmn_GMTEDmd.tif"
  )
  
  for (i in seq_along(topo_files)) {
    topo_raster <- raster(file.path(topo_dir, topo_files[i]))
    
    topo_values <- raster::extract(
      x = topo_raster,
      y = df_cov[, c("Longitude", "Latitude")],
      method = "simple",
      df = TRUE
    )
    
    df_cov[[paste0("T", i)]] <- topo_values[, 2]
    
    rm(topo_raster, topo_values)
  }
  
  cat("- Finished topographic covariates -\n")
  
  return(df_cov)
}

# ------------------------------------------------------------------
# 4. Define helper function for mean imputation
# ------------------------------------------------------------------

impute_numeric_means <- function(df) {
  numeric_columns <- sapply(df, is.numeric)
  
  df[numeric_columns] <- lapply(df[numeric_columns], function(x) {
    x[is.na(x)] <- mean(x, na.rm = TRUE)
    return(x)
  })
  
  return(df)
}

# ------------------------------------------------------------------
# 5. Define datasets for covariate extraction
# ------------------------------------------------------------------

datasets <- list(
  mortality = file.path(project_dir, "mortality_biome_ohe.csv"),
  upgrowth = file.path(project_dir, "upgrowth_biome_ohe.csv"),
  recruitment = file.path(project_dir, "recruitment_biome_ohe.csv"),
  plotT1 = file.path(project_dir, "plotsT1_biome_ohe.csv")
)

# ------------------------------------------------------------------
# 6. Extract covariates for modeling datasets
# ------------------------------------------------------------------

for (dataset_name in names(datasets)) {
  
  cat("\nProcessing:", dataset_name, "\n")
  
  dat <- read.csv(datasets[[dataset_name]])
  
  if (!all(c("Longitude", "Latitude") %in% colnames(dat))) {
    warning(dataset_name, " skipped because Longitude or Latitude is missing.")
    next
  }
  
  df_cov <- extract_covariates(
    dat = dat,
    covariate_dir = covariate_dir,
    arcgis_dir = arcgis_dir
  )
  
  df_cov_filled <- impute_numeric_means(df_cov)
  
  output_file <- file.path(main_output_dir, paste0(dataset_name, "_cov.csv"))
  
  write.csv(df_cov_filled, output_file, row.names = FALSE)
  
  cat("Saved:", output_file, "\n")
}

# ------------------------------------------------------------------
# 7. Extract covariates for plot-coordinate dataset
# ------------------------------------------------------------------

plot_datasets <- list(
  plot_forest_extent_constant = file.path(project_dir, "plot_coords.csv")
)

for (dataset_name in names(plot_datasets)) {
  
  cat("\nProcessing:", dataset_name, "\n")
  
  dat <- read.csv(plot_datasets[[dataset_name]])
  
  if (!all(c("Longitude", "Latitude") %in% colnames(dat))) {
    warning(dataset_name, " skipped because Longitude or Latitude is missing.")
    next
  }
  
  df_cov <- extract_covariates(
    dat = dat,
    covariate_dir = covariate_dir,
    arcgis_dir = arcgis_dir
  )
  
  df_cov_filled <- impute_numeric_means(df_cov)
  
  output_file <- file.path(plot_output_dir, paste0(dataset_name, "_cov.csv"))
  
  write.csv(df_cov_filled, output_file, row.names = FALSE)
  
  cat("Saved:", output_file, "\n")
}

# ------------------------------------------------------------------
# End of AFmatrix covariate extraction pipeline
# ------------------------------------------------------------------
```
