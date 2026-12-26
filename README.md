# Drug Response Prediction using GDSC Data

This repository contains the R code for a machine learning analysis of anticancer drug response. Mutation profiles and gene expression data from the Genomics of Drug Sensitivity in Cancer (GDSC) resource are used to predict drug sensitivity, measured as LN_IC50, for cancer cell lines. Three models are compared, namely Linear Regression, Random Forest and XGBoost, using R², mean absolute error and root mean squared error on a held-out test set.

## Data

The raw data are not included in this repository because of their size and licensing. Download the following files from the GDSC website at https://www.cancerrxgene.org and place them in workspace/00_raw_data/GDSC/

- GDSC2_fitted_dose_response_270ct23.xlsx
- mutations_summary_20260316.csv
- rnaseq_merged_rsem_tpm_20260323.csv

## Requirements

R packages used: readxl, tidyverse, readr, caret, randomForest, xgboost, ggplot2, dplyr

## Running the analysis

Run the scripts in 04_code in numerical order. Update the base directory at the top of each script to match your computer.

## Licence

To be added.
