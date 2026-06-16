# AFmatrix

AFmatrix is a harmonized database and modeling framework for African forest demographic analyses. This repository contains the R code used to harmonize inventory data, derive environmental covariates, train demographic models, validate model performance, and generate spatial projections of forest structure under alternative climate scenarios.

## Repository Contents

### 01_processing_pipeline.R

Data harmonization workflow used to:

* Standardize forest inventory datasets
* Assign diameter classes (DGP)
* Assign species demographic clusters (SPCD)
* Generate plot-level structural metrics
* Prepare demographic training and validation datasets

### 02_extract_covariates.R

Environmental covariate extraction workflow used to derive:

* CHELSA bioclimatic variables
* Aridity index and potential evapotranspiration
* Soil properties from WISE30sec
* Topographic variables
* Human footprint variables

### 03_train_bootstrap_demographic_models.R

Bootstrap training workflow for random forest demographic models:

* Mortality (M)
* Upgrowth (dD)
* Recruitment (R)

Ten bootstrap replicates were generated for each demographic process.

### 04_forward_projection_validation.R

Independent validation workflow using withheld plots excluded from model training. This script evaluates model performance through forward projection and comparison against observed inventory measurements.

### 05_bootstrap_spatial_projection.R

Spatial projection workflow used to generate forest structural projections under:

* Constant climate
* SSP1-2.6
* SSP5-8.5

Bootstrap model ensembles are used to quantify projection uncertainty.

## Software Requirements

Analyses were conducted in R.

Primary packages include:

* tidyverse
* ranger
* mlr
* raster
* sf
* sp
* stars
* foreach
* doParallel

Additional package requirements are listed within individual scripts.

## Code Availability

All R scripts used for data harmonization, environmental covariate extraction, demographic model training, model validation, and spatial projection are available in this repository.

Original tree-level inventory records, exact plot coordinates, and harmonized demographic training datasets are not distributed because they are subject to data-sharing restrictions imposed by contributing data providers.

Users with authorized access to the underlying inventory data can reproduce the complete workflow using the scripts provided here.


## Data Availability

Original tree-level inventory records, exact plot coordinates, and harmonized demographic training datasets are not distributed through this repository because they are subject to data-sharing restrictions imposed by contributing data providers.

Processed data products associated with the AFmatrix Data Descriptor are available through the project data repository.

## Reproducibility

The scripts provided here document the complete analytical workflow used in the AFmatrix project. Users with authorized access to the underlying inventory data can reproduce all analyses and projections described in the accompanying manuscript.
