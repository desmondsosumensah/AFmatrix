```r
###############################################################################
# AFmatrix Data Processing Pipeline
#
# African Forest Demographic Synthesis (AFmatrix)
#
# Description:
# This script prepares the demographic datasets used for the AFmatrix data paper.
# It assigns species demographic clusters, creates diameter classes, calculates
# plot-level structural and diversity metrics, derives growth, mortality, and
# recruitment datasets, creates abundance matrices, adds biome one-hot encoding,
# and prepares training and validation datasets.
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
library(sf)
library(scales)
library(dendextend)
library(ggplot2)
library(RColorBrewer)
library(dplyr)

# ------------------------------------------------------------------
# 2. Define input and output directories
# ------------------------------------------------------------------
# Replace these placeholder paths with the appropriate local or HPC paths.

project_dir <- "PATH_TO_PROJECT_DIRECTORY"
input_file <- file.path(project_dir, "DATA.csv")
sd_names_file <- file.path(project_dir, "all_sd_names.csv")
covariate_dir <- file.path(project_dir, "Covariate_Outputs_and_Models_AF")

setwd(project_dir)

# ------------------------------------------------------------------
# 3. Load and prepare harmonized inventory data
# ------------------------------------------------------------------

df <- read.csv(input_file)

df2 <- df %>%
  mutate(dD = DBH - PrevDBH) %>%
  select(
    PlotID, Latitude, Longitude, Status, Species,
    dD, DBH, PrevDBH, dYR, TPH, BIOME
  )

# ------------------------------------------------------------------
# 4. Species demographic clustering
# ------------------------------------------------------------------
# Species are clustered based on annualized diameter growth and mortality.

df3 <- df2 %>%
  filter(Status != 2) %>%
  group_by(Species) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(count)

dfbig <- df3 %>%
  filter(count > mean(df3$count))

dfcluster <- df2 %>%
  filter(Species %in% dfbig$Species) %>%
  filter(Status != 2) %>%
  group_by(Species) %>%
  summarise(
    avgdD = mean((dD / dYR)[Status == 0], na.rm = TRUE),
    avgM = sum(Status == 1, na.rm = TRUE) / sum(dYR, na.rm = TRUE),
    .groups = "drop"
  )

dfcluster$Species <- as.factor(dfcluster$Species)
dfcluster <- dfcluster[!is.na(dfcluster$Species), ]
dfcluster <- na.omit(dfcluster)

distance_matrix <- dist(dfcluster[, c("avgdD", "avgM")], method = "euclidean")
hier_cl <- hclust(distance_matrix, method = "ward.D2")

dfcluster$cluster <- cutree(hier_cl, k = 19)

plot(hier_cl, hang = -1, main = "Species dendrogram - Ward.D2")
rect.hclust(hier_cl, k = 19, border = "blue")

write.csv(dfcluster, "dfcluster.csv", row.names = FALSE)

# ------------------------------------------------------------------
# 5. Assign species demographic cluster identifiers
# ------------------------------------------------------------------
# Species not assigned to one of the 19 clusters are placed in the
# additional "Other species" category.

dfsp <- df2 %>%
  left_join(dfcluster[, c("Species", "cluster")], by = "Species") %>%
  mutate(SPCD = as.factor(ifelse(is.na(cluster), 20, cluster)))



# ------------------------------------------------------------------
# 8. Diameter class assignment
# ------------------------------------------------------------------
# Trees are assigned to 5-cm DBH classes beginning at 10 cm.
# The final class represents stems greater than or equal to 105 cm DBH.

DBHseq <- seq(10, 105, 5)

dfsp <- dfsp %>%
  mutate(
    PDBHGP = cut(PrevDBH, breaks = DBHseq, right = FALSE),
    DBHGP = cut(DBH, breaks = DBHseq, right = FALSE),
    DGP = as.factor(ifelse(is.na(DBHGP) & DBH >= 105, 20, as.numeric(DBHGP))),
    PrevDGP = as.factor(
      ifelse(is.na(PDBHGP) & PrevDBH >= 105, 20, as.numeric(PDBHGP))
    )
  )


# ------------------------------------------------------------------
# 10. Plot-level structural attribute calculation
# ------------------------------------------------------------------

dffinal <- dfsp %>%
  mutate(
    newN = ifelse(Status == 1, 0, TPH),
    oldN = ifelse(Status == 2, 0, TPH)
  ) %>%
  group_by(PlotID) %>%
  mutate(
    PrevB = sum(
      ifelse(Status != 2, (PrevDBH^2 / 40000) * pi * oldN, 0),
      na.rm = TRUE
    ),
    PrevN = sum(oldN, na.rm = TRUE),
    B = sum(
      ifelse(Status != 1, (DBH^2 / 40000) * pi * newN, 0),
      na.rm = TRUE
    ),
    N = sum(newN, na.rm = TRUE),
    Hs = n_distinct(SPCD),
    Hd = n_distinct(DGP)
  ) %>%
  ungroup()

# ------------------------------------------------------------------
# 11. Diversity index calculation
# ------------------------------------------------------------------

plot_diversity_dgp <- dffinal %>%
  group_by(PlotID, PrevDGP) %>%
  summarise(TPH_sum = sum(oldN, na.rm = TRUE), .groups = "drop") %>%
  group_by(PlotID) %>%
  mutate(
    p = TPH_sum / sum(TPH_sum),
    Shannon_DGP = -sum(p * log(p), na.rm = TRUE),
    Simpson_DGP = sum(p^2, na.rm = TRUE)
  ) %>%
  select(PlotID, Shannon_DGP, Simpson_DGP) %>%
  distinct()

plot_diversity_sp <- dffinal %>%
  group_by(PlotID, SPCD) %>%
  summarise(TPH_sum = sum(oldN, na.rm = TRUE), .groups = "drop") %>%
  group_by(PlotID) %>%
  mutate(
    p = TPH_sum / sum(TPH_sum),
    Shannon_SPCD = -sum(p * log(p), na.rm = TRUE),
    Simpson_SPCD = sum(p^2, na.rm = TRUE)
  ) %>%
  select(PlotID, Shannon_SPCD, Simpson_SPCD) %>%
  distinct()

dffinal <- dffinal %>%
  left_join(plot_diversity_dgp, by = "PlotID") %>%
  left_join(plot_diversity_sp, by = "PlotID")

# ------------------------------------------------------------------
# 12. Derive demographic training datasets
# ------------------------------------------------------------------

dfup <- dffinal %>%
  filter(Status == 0) %>%
  mutate(dD = dD / dYR) %>%
  select(
    PlotID, Longitude, Latitude, PrevDBH, PrevDGP, SPCD, dD,
    PrevB, PrevN, Hs, Hd,
    Shannon_DGP, Shannon_SPCD, Simpson_DGP, Simpson_SPCD
  ) %>%
  na.omit()

dfmort <- dffinal %>%
  filter(Status != 2) %>%
  group_by(PlotID, PrevDGP, SPCD) %>%
  summarise(
    Mort = sum(ifelse(Status == 1, TPH, 0), na.rm = TRUE),
    X = sum(TPH),
    PrevB = mean(PrevB, na.rm = TRUE),
    PrevN = mean(PrevN, na.rm = TRUE),
    Hs = first(Hs),
    Hd = first(Hd),
    Shannon_DGP = mean(Shannon_DGP, na.rm = TRUE),
    Simpson_DGP = mean(Simpson_DGP, na.rm = TRUE),
    Shannon_SPCD = mean(Shannon_SPCD, na.rm = TRUE),
    Simpson_SPCD = mean(Simpson_SPCD, na.rm = TRUE),
    Longitude = first(Longitude),
    Latitude = first(Latitude),
    dY = first(dYR),
    .groups = "drop"
  ) %>%
  mutate(M = Mort / X / dY) %>%
  filter(is.finite(M), M >= 0, M <= 1) %>%
  select(
    PlotID, Longitude, Latitude, PrevDGP, SPCD, M,
    PrevB, PrevN, Hs, Hd,
    Shannon_DGP, Shannon_SPCD, Simpson_DGP, Simpson_SPCD
  )

dfrec <- dffinal %>%
  filter(Status != 1) %>%
  group_by(PlotID, SPCD) %>%
  summarise(
    R = sum(TPH[Status == 2], na.rm = TRUE) / first(dYR),
    PrevB = mean(PrevB, na.rm = TRUE),
    PrevN = mean(PrevN, na.rm = TRUE),
    Hs = first(Hs),
    Hd = first(Hd),
    Shannon_DGP = mean(Shannon_DGP, na.rm = TRUE),
    Simpson_DGP = mean(Simpson_DGP, na.rm = TRUE),
    Shannon_SPCD = mean(Shannon_SPCD, na.rm = TRUE),
    Simpson_SPCD = mean(Simpson_SPCD, na.rm = TRUE),
    Longitude = first(Longitude),
    Latitude = first(Latitude),
    .groups = "drop"
  ) %>%
  filter(is.finite(R), R >= 0)

# ------------------------------------------------------------------
# 13. Create plot abundance matrices for Inventory 1 and Inventory 2
# ------------------------------------------------------------------

sd_names <- read.csv(sd_names_file)$Names

plotsT1 <- dffinal %>%
  filter(!is.na(PrevDGP)) %>%
  select(PlotID, SPCD, PrevDGP, TPH, dYR, PrevB, PrevN) %>%
  mutate(
    SPCD = as.character(SPCD),
    PrevDGP = as.character(PrevDGP),
    SPCD = ifelse(nchar(SPCD) != 2, paste0("0", SPCD), SPCD),
    PrevDGP = ifelse(nchar(PrevDGP) != 2, paste0("0", PrevDGP), PrevDGP),
    S_D = paste0("S", SPCD, "_", "D", PrevDGP)
  ) %>%
  arrange(PlotID, S_D) %>%
  group_by(PlotID, S_D) %>%
  summarise(
    TPH = sum(TPH, na.rm = TRUE),
    dYR = mean(dYR),
    PrevB = mean(PrevB),
    PrevN = mean(PrevN),
    .groups = "drop"
  ) %>%
  spread(S_D, TPH)

for (col in sd_names) {
  if (!col %in% colnames(plotsT1)) {
    plotsT1[col] <- NA
  }
}

plotsT1 <- plotsT1[, order(names(plotsT1))] %>%
  relocate(PlotID) %>%
  replace(is.na(.), 0)

plotsT2 <- dffinal %>%
  filter(!is.na(DGP)) %>%
  select(PlotID, SPCD, DGP, TPH, dYR, B, N) %>%
  mutate(
    SPCD = as.character(SPCD),
    DGP = as.character(DGP),
    SPCD = ifelse(nchar(SPCD) != 2, paste0("0", SPCD), SPCD),
    DGP = ifelse(nchar(DGP) != 2, paste0("0", DGP), DGP),
    S_D = paste0("S", SPCD, "_", "D", DGP)
  ) %>%
  arrange(PlotID, S_D) %>%
  group_by(PlotID, S_D) %>%
  summarise(
    TPH = sum(TPH, na.rm = TRUE),
    dYR = mean(dYR),
    B = mean(B),
    N = mean(N),
    .groups = "drop"
  ) %>%
  spread(S_D, TPH)

for (col in sd_names) {
  if (!col %in% colnames(plotsT2)) {
    plotsT2[col] <- NA
  }
}

plotsT2 <- plotsT2[, c("PlotID", setdiff(sort(names(plotsT2)), "PlotID"))]

common_plots <- intersect(plotsT1$PlotID, plotsT2$PlotID)

plotsT1 <- plotsT1 %>%
  filter(PlotID %in% common_plots) %>%
  group_by(PlotID) %>%
  slice_max(order_by = dYR, n = 1, with_ties = FALSE) %>%
  ungroup()

plotsT2 <- plotsT2 %>%
  filter(PlotID %in% common_plots) %>%
  group_by(PlotID) %>%
  slice_max(order_by = dYR, n = 1, with_ties = FALSE) %>%
  ungroup()

stopifnot(anyDuplicated(plotsT1$PlotID) == 0)
stopifnot(anyDuplicated(plotsT2$PlotID) == 0)

# ------------------------------------------------------------------
# 14. Extract plot coordinates
# ------------------------------------------------------------------

coords <- df2 %>%
  filter(PlotID %in% plotsT1$PlotID) %>%
  distinct(PlotID, Latitude, Longitude)

plotsT1 <- plotsT1 %>%
  left_join(coords, by = "PlotID")

# ------------------------------------------------------------------
# 15. Export core processed datasets
# ------------------------------------------------------------------

write.csv(plotsT1, "plotsT1.csv", row.names = FALSE)
write.csv(plotsT2, "plotsT2.csv", row.names = FALSE)
write.csv(dfrec, "recruitment.csv", row.names = FALSE)
write.csv(dfmort, "mortality.csv", row.names = FALSE)
write.csv(dfup, "upgrowth.csv", row.names = FALSE)
write.csv(dffinal, "dffinal_Africa.csv", row.names = FALSE)
write.csv(coords, "plot_coords.csv", row.names = FALSE)

# ------------------------------------------------------------------
# 16. Calculate mean DBH by diameter group
# ------------------------------------------------------------------

dffinal <- read.csv("dffinal_Africa.csv")

mean_dbh_by_group <- dffinal %>%
  group_by(DGP) %>%
  summarise(mean_DBH = mean(DBH, na.rm = TRUE), .groups = "drop") %>%
  arrange(as.numeric(as.character(DGP)))

write.csv(mean_dbh_by_group, "mean_dbh_by_group.csv", row.names = FALSE)

# ------------------------------------------------------------------
# 17. Add biome one-hot encoding
# ------------------------------------------------------------------

plot_biome <- df2 %>%
  distinct(PlotID, BIOME)

stopifnot(n_distinct(plot_biome$PlotID) == nrow(plot_biome))

add_biome_ohe <- function(
    df,
    plot_biome,
    biome_levels = c(1, 2, 7, 9, 13),
    add_other = TRUE
) {
  out <- df %>%
    left_join(plot_biome, by = "PlotID")
  
  out$BIOME <- factor(out$BIOME, levels = biome_levels)
  
  mm <- model.matrix(~ BIOME - 1, data = out)
  colnames(mm) <- sprintf("BIOME_%02d", biome_levels)
  
  need <- sprintf("BIOME_%02d", biome_levels)
  miss <- setdiff(need, colnames(mm))
  
  if (length(miss)) {
    mm <- cbind(
      mm,
      setNames(
        replicate(length(miss), rep(0L, nrow(mm)), simplify = FALSE),
        miss
      )
    )
  }
  
  mm <- mm[, need, drop = FALSE]
  
  if (add_other) {
    BIOME_OTH <- as.integer(rowSums(mm) == 0L)
    mm <- cbind(mm, BIOME_OTH = BIOME_OTH)
  }
  
  bind_cols(out, as.data.frame(mm)) %>%
    select(-BIOME)
}

dfup_bio <- add_biome_ohe(dfup, plot_biome)
dfmort_bio <- add_biome_ohe(dfmort, plot_biome)
dfrec_bio <- add_biome_ohe(dfrec, plot_biome)
plotsT1_bio <- add_biome_ohe(plotsT1, plot_biome)
plotsT2_bio <- add_biome_ohe(plotsT2, plot_biome)

write.csv(dfup_bio, "upgrowth_biome_ohe.csv", row.names = FALSE)
write.csv(dfmort_bio, "mortality_biome_ohe.csv", row.names = FALSE)
write.csv(dfrec_bio, "recruitment_biome_ohe.csv", row.names = FALSE)
write.csv(plotsT1_bio, "plotsT1_biome_ohe.csv", row.names = FALSE)
write.csv(plotsT2_bio, "plotsT2_biome_ohe.csv", row.names = FALSE)

# ------------------------------------------------------------------
# 18. Leave-one-country-out spatial validation setup
# ------------------------------------------------------------------
# In this workflow, plots matching the selected PlotID pattern are used
# as the geographically independent validation set.

cv_plot_ids <- df2 %>%
  filter(grepl("^AF130", PlotID)) %>%
  distinct(PlotID) %>%
  pull(PlotID)

write.csv(cv_plot_ids, "cv_plot_ids.csv", row.names = FALSE)

dfup_train <- dfup_bio %>%
  filter(!PlotID %in% cv_plot_ids)

dfmort_train <- dfmort_bio %>%
  filter(!PlotID %in% cv_plot_ids)

dfrec_train <- dfrec_bio %>%
  filter(!PlotID %in% cv_plot_ids)

plotsT1_train <- plotsT1_bio %>%
  filter(!PlotID %in% cv_plot_ids)

plotsT2_train <- plotsT2_bio %>%
  filter(!PlotID %in% cv_plot_ids)

dfup_val <- dfup_bio %>%
  filter(PlotID %in% cv_plot_ids)

dfmort_val <- dfmort_bio %>%
  filter(PlotID %in% cv_plot_ids)

dfrec_val <- dfrec_bio %>%
  filter(PlotID %in% cv_plot_ids)

plotsT1_val <- plotsT1_bio %>%
  filter(PlotID %in% cv_plot_ids)

plotsT2_val <- plotsT2_bio %>%
  filter(PlotID %in% cv_plot_ids)

# ------------------------------------------------------------------
# 19. Save training and validation datasets
# ------------------------------------------------------------------

write.csv(dfup_train, "upgrowth_train.csv", row.names = FALSE)
write.csv(dfmort_train, "mortality_train.csv", row.names = FALSE)
write.csv(dfrec_train, "recruitment_train.csv", row.names = FALSE)
write.csv(plotsT1_train, "plotsT1_train.csv", row.names = FALSE)
write.csv(plotsT2_train, "plotsT2_train.csv", row.names = FALSE)

write.csv(dfup_val, "upgrowth_validation.csv", row.names = FALSE)
write.csv(dfmort_val, "mortality_validation.csv", row.names = FALSE)
write.csv(dfrec_val, "recruitment_validation.csv", row.names = FALSE)
write.csv(plotsT1_val, "plotsT1_validation.csv", row.names = FALSE)
write.csv(plotsT2_val, "plotsT2_validation.csv", row.names = FALSE)

# ------------------------------------------------------------------
# 20. Helper function for reading validation plot IDs
# ------------------------------------------------------------------

get_id_vector <- function(df_ids) {
  id_col <- intersect(names(df_ids), c("PlotID", "plotid", "x", "X"))[1]
  
  if (is.na(id_col)) {
    stop("cv_plot_ids has no PlotID or x column.")
  }
  
  as.character(df_ids[[id_col]])
}

cv_plot_ids_file <- file.path(project_dir, "cv_plot_ids.csv")
cv_plot_ids_df <- read.csv(cv_plot_ids_file)
cv_ids <- get_id_vector(cv_plot_ids_df)

# ------------------------------------------------------------------
# 21. Save covariate-linked training datasets
# ------------------------------------------------------------------
# This section assumes that environmental covariates have already been
# extracted and saved in the covariate output directory.

up <- read.csv(file.path(covariate_dir, "upgrowth_cov.csv")) %>%
  filter(!PlotID %in% cv_ids)

rec <- read.csv(file.path(covariate_dir, "recruitment_cov.csv")) %>%
  filter(!PlotID %in% cv_ids)

mort <- read.csv(file.path(covariate_dir, "mortality_cov.csv")) %>%
  filter(!PlotID %in% cv_ids)

write.csv(
  up,
  file.path(covariate_dir, "upgrowth_cov_loc.csv"),
  row.names = FALSE
)

write.csv(
  rec,
  file.path(covariate_dir, "recruitment_loc.csv"),
  row.names = FALSE
)

write.csv(
  mort,
  file.path(covariate_dir, "mortality_cov_loc.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# 22. Create plot-level training and validation coordinate files
# ------------------------------------------------------------------

cv_ids <- as.character(cv_ids)

plot_level_arc <- df2 %>%
  group_by(PlotID) %>%
  summarise(
    Latitude = first(Latitude),
    Longitude = first(Longitude),
    dYR_mean = mean(dYR, na.rm = TRUE),
    dYR_median = median(dYR, na.rm = TRUE),
    BIOME = first(BIOME),
    .groups = "drop"
  ) %>%
  mutate(
    Dataset = ifelse(PlotID %in% cv_ids, "Validation", "Training")
  )

training_plots <- plot_level_arc %>%
  filter(Dataset == "Training") %>%
  select(-Dataset)

validation_plots <- plot_level_arc %>%
  filter(Dataset == "Validation") %>%
  select(-Dataset)

write.csv(
  training_plots,
  file.path(covariate_dir, "Africa_Training_Plots.csv"),
  row.names = FALSE
)

write.csv(
  validation_plots,
  file.path(covariate_dir, "Africa_Validation_Plots.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# End of AFmatrix data processing pipeline
# ------------------------------------------------------------------
```
