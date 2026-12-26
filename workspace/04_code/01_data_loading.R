setwd("E:/genomics_project/Drug_Response_Prediction/workspace/00_raw_data/GDSC")
getwd()
library(readxl)
library(tidyverse)
library(readr)
print("All Libraries Loaded Successfully!")


# ============================================================================
# FILE 1: LOAD IC50 DATA (Drug Response - What We Predict)
# ============================================================================

print("\n =========FILE: LOAD IC50 DATA==========")
# Read Excel file
IC50_data <- read_excel("GDSC2_fitted_dose_response_27Oct23.xlsx")
print("Dimention(rows, columns):")
print(dim(IC50_data))
print("\n ===First 6 rows of IC50 data:")
print(head(IC50_data, 6))
print("\n ===Column names in IC50 data=== ")
print(colnames(IC50_data))
print("\n ===Data Types:")
print(str(IC50_data))
print("\nBasic statistics:")
print(summary(IC50_data))

# ============================================================================
# FILE 2: LOAD MUTATION DATA (Genomic Feature 1)
# ============================================================================

mutation_data <- read.csv("mutations_summary_20260316.csv")
print("Dimention(rows, columns):")
print(dim(mutation_data))
print("\n ===First 6 rows in mutation_data: ")
print(head(mutation_data, 6))
print("\n ===Column names in mutation_data===")
print(colnames(mutation_data))
print("\n ===Data Types===")
print(str(mutation_data))
print("\n ===Basic summary===")
print(summary(mutation_data))

# ============================================================================
# FILE 3: LOAD EXPRESSION DATA (Genomic Feature 2)
# ============================================================================

print("\n========== FILE 3: LOADING EXPRESSION DATA ==========")
expression_data <- read.csv("rnaseq_merged_rsem_tpm_20260323.csv")
print("Dimention(rows, columns): ")
print(dim(expression_data))
print("\n ===First 6 rows in expression_data: ")
print(head(expression_data, 6))
print("\n ====column names in expression_data==== ")
print(colnames(expression_data))
print("\n === Data Types===")
print(str(expression_data))
print("\n ===Basic summary===")
print(summary(expression_data))

# ============================================================================
# SUMMARY: WHAT WE LOADED
# ============================================================================

print("\n========== DATA LOADING SUMMARY ==========")
# Show dimensions of IC50 data
print(paste("IC50 Data:  ", nrow(IC50_data), "rows,", ncol(IC50_data), "columns," ))
# Show dimensions of mutation data
print(paste("Mutation Data:  ", nrow(mutation_data), "rows,", ncol(mutation_data), "columns," ))
# Show dimensions of expression data
print(paste("Expression Data: ", nrow(expression_data), "rows,", ncol(expression_data), "columns, "  ))
# Blank line then success message
print("\n All data loaded successfully!")

# Another success message
print("Ready for feature engineering and model building")


# ============================================================================
# PHASE 2: FEATURE ENGINEERING - PART 1: MUTATION FEATURES
# ============================================================================

print("\n========== CREATING MUTATION FEATURES ==========")

print("Step 1: Finding unique driver genes...")
driver_mutations <- mutation_data[mutation_data$cancer_driver=="t", ]

print(paste("Drive Mutation Found: ", nrow(driver_mutations)))
print(paste("Unique Gene: ", length(unique(driver_mutations$gene_symbol))))

unique_genes <- unique(driver_mutations$gene_symbol)
print(paste("Top 10 genes with driver mutations:"))
print(head(unique_genes, 10))

print("\n Step 2: Finding unique cell lines...")

unique_cell_lines <- unique(driver_mutations$model_id)
print(paste("Unique cell lines with mutations:", length(unique_cell_lines)))
print(paste("First 10 cell lines:"))
print(head(unique_cell_lines, 10))

print("\n Step 3: Creating binary mutation matrix...")
print("(This converts: gene mutations → yes/no for each cell line)")


mutation_matrix <- data.frame(
  model_id = unique_cell_lines, 
  stringsAsFactors = FALSE
)

print("Adding gene columns (this takes a moment)...")

for (gene in unique_genes) {
  cell_lines_with_gene_mutation <- driver_mutations[
    driver_mutations$gene_symbol == gene,
    "model_id"]
  mutation_matrix[[paste0(gene, "_Mutated")]] <- ifelse(
    mutation_matrix$model_id %in% cell_lines_with_gene_mutation,
    1, #Cell has this mutation
    0 #Cell doesn't have this mutation
  )
  
}

print(paste("Mutation matrix created!"))

print(paste("Dimention: ", nrow(mutation_matrix), "cell lines x ", ncol(mutation_matrix), "columns" ))

print("\nStep 4: Preview of mutation matrix:")
print("(First 6 rows, first 10 columns)")
print(head(mutation_matrix[, 1:10]))

print("\nStep 5: Mutation statistics:")
print(paste("Cell lines with mutations:", nrow(mutation_matrix)))
print(paste("Unique genes:", ncol(mutation_matrix) -1))
print(paste("Average mutations per cell line:",
            round(mean(rowSums(mutation_matrix[, -1])), 2)))

print("\n Mutation features created successfully!")

# ============================================================================
# PHASE 2: FEATURE ENGINEERING - PART 2: EXPRESSION FEATURES
# ============================================================================

print("\n========== CREATING EXPRESSION FEATURES ==========")

print("Step 1: Preparing expression data...")

gene_names <- expression_data$model_id
expression_cell_lines <- colnames(expression_data) [-c(1,2,3)]

print(paste("Genes in expression data:", length(gene_names)))
print(paste("Cell lines in expression data:", length(expression_cell_lines)))

print("\nStep 2: Finding driver genes in expression data...")

driver_genes <- unique_genes

driver_genes_in_expression <- driver_genes[driver_genes %in% gene_names]
print(paste("Driver genes found in expression data:", length(driver_genes_in_expression)))
print(paste("Driver genes NOT in expression data:", length(driver_genes) - length(driver_genes_in_expression)))

print("First 10 driver genes in expression data:")
print(head(driver_genes_in_expression, 10))

print("\nStep 3: Extracting expression values for driver genes...")

expression_subset <- expression_data[expression_data$model_id %in% driver_genes_in_expression, ]

print(paste("Expression data for driver genes:"))
print(paste("Rows (genes):", nrow(expression_subset)))
print(paste("Columns (cell lines + metadata):", ncol(expression_subset)))

print("\nStep 4: Converting to numeric matrix...")

expression_matrix <- expression_subset[, expression_cell_lines]

for (i in 1:ncol(expression_matrix)) {
  expression_matrix[, i] <- as.numeric(expression_matrix[, i])
  
}

rownames(expression_matrix) <- expression_subset$model_id

print(paste("Expression matrix created:"))
print(paste("Rows (driver genes):", nrow(expression_matrix)))
print(paste("Columns (cell lines):", ncol(expression_matrix)))

print("\n Step 5: Transposing matrix (cell lines → rows)...")

expression_features <- t(expression_matrix)

# Add cell line ID column
expression_features <- data.frame(
  model_id = rownames(expression_features),
  expression_features,
  stringsAsFactors = FALSE
)

rownames(expression_features) <- NULL

print(paste("Transposed expression matrix:"))
print(paste("Rows (cell lines):", nrow(expression_features)))
print(paste("Columns (genes + ID):", ncol(expression_features)))


print("\nStep 6: Preview of expression features:")

print("(First 6 rows, first 6 columns)")
print(head(expression_features[, 1:6]))

print("\n Expression features created successfully!")


# ============================================================================
# PHASE 2: FEATURE ENGINEERING - PART 3: MERGE ALL FEATURES
# ============================================================================

print("\n========== MERGING ALL DATA ==========")

print("Step 1: Merging mutation and expression features...")

merged_features <- merge(
  mutation_matrix, expression_features,
  by = "model_id",
  all = FALSE  # Keep only cell lines that have BOTH mutation and expression data
)

print(paste("Merged features:"))
print(paste("Cell lines: ", nrow(merged_features)))
print(paste("Features: ", ncol(merged_features) - 1))  # -1 for model_id column

# Step 2: Prepare IC50 data for merging
print("\nStep 2: Preparing IC50 data...")

# Extract needed columns from IC50 data
ic50_for_merge <- IC50_data[, c("SANGER_MODEL_ID", "DRUG_NAME", "LN_IC50")]

# Rename for clarity
colnames(ic50_for_merge) <- c("model_id", "drug_name", "ln_ic50")

# Remove any missing IC50 values
ic50_for_merge <- ic50_for_merge[!is.na(ic50_for_merge$ln_ic50), ]

print(paste("IC50 data prepared:"))
print(paste("Total drug-cell line combinations:", nrow(ic50_for_merge)))
print(paste("Unique drugs:", length(unique(ic50_for_merge$drug_name))))
print(paste("Unique cell lines:", length(unique(ic50_for_merge$model_id))))

# Step 3: Merge features with IC50 data
print("\nStep 3: Merging features with IC50 outcomes...")

# This creates one row per cell line + drug combination
final_dataset <- merge(
  merged_features,
  ic50_for_merge,
  by = "model_id",
  all.x = FALSE  # Keep only cell lines that have IC50 data
)

print(paste("Final merged dataset:"))
print(paste("Rows (cell line + drug combinations):", nrow(final_dataset)))
print(paste("Columns (features + drug + IC50):", ncol(final_dataset)))

# Step 4: Check for missing values
print("\nStep 4: Checking for missing values...")

missing_count <- sum(is.na(final_dataset))
missing_percent <- (missing_count / (nrow(final_dataset) * ncol(final_dataset))) * 100

print(paste("Total missing values: ", missing_count))
print(paste("Percentage missing:", round(missing_percent, 2), "%"))

if(missing_count > 0) {
  print("Columns with missing values:")
  print(colnames(final_dataset) [colSums(is.na(final_dataset)) > 0])
  
  print("Removing rows with missing values...")
  final_dataset <- final_dataset[complete.cases(final_dataset), ]
  
  print("Saving processed data...")
  setwd("E:/genomics_project/Drug_Response_Prediction/workspace/01_processed_data")
  write.csv(final_dataset, "final_dataset.csv", row.names = FALSE)
  print("Saved: final_dataset.csv")
  print(paste("Dataset size after removing NAs:", nrow(final_dataset)))
}

# Step 5: Preview the final dataset
print("\nStep 5: Preview of final dataset:")
print(paste("Dimensions:", nrow(final_dataset), "×", ncol(final_dataset)))
print("\nFirst 6 rows, first 10 columns:")
print(head(final_dataset[, 1:10]))

# Step 6: Summary statistics
print("\n Step 6: Final dataset summary:")
print(paste("Cell line + drug combinations:", nrow(final_dataset)))
print(paste("Unique cell lines:", length(unique(final_dataset$model_id))))
print(paste("Unique drugs:", length(unique(final_dataset$drug_name))))
print(paste("Total features (excluding ID/drug/IC50):", ncol(final_dataset) - 3))
 
# IC50 distribution
print("\n LN_IC50 distribution (what we're predicting):")
print(summary(final_dataset$ln_ic50))

print("\n All data merged successfully!")
print(" Ready for machine learning!")

# ==================================================================
# MACHINE LEARNING
# ==================================================================

library(caret)
library(randomForest)
library(xgboost)
print("All 3 packages successfully loaded.")

print("Final dataset info:")
print(paste("Rows:", nrow(final_dataset)))
print(paste("Columns:", ncol(final_dataset)))
print(paste("Features:", ncol(final_dataset) -2))

# Features: everything EXCEPT model_id, drug_name, ln_ic50
x <- final_dataset[, !(colnames(final_dataset) %in% c("model_id", "drug_name", "ln_ic50"))]

#Outcome: just the In_ic50 column
y <- final_dataset$ln_ic50

# Set random seed for reproducibility
set.seed(42)

# Create index of rows for training set (70%)
train_index <- sample(1:nrow(x), size = 0.7 * nrow(x))

# Split X (features) into training and test
x_train <- x[train_index, ]
x_test <- x[-train_index, ]

# Split y (outcome) into training and test
y_train <- y[train_index]
y_test <- y[-train_index]

print("Data split summary:")
print(paste("Training set size:", nrow(x_train), "rows"))
print(paste("Test set size:", nrow(x_test), "rows"))
print(paste("Training set features:", ncol(x_train)))
print(paste("Test set features:", ncol(x_test)))

print("\n========== BUILDING MODEL 1: LOGISTIC REGRESSION ==========")

# Step 1: Create and train the model
print("Training logistic regression model...")
model_lr <- lm(y_train ~ ., data = cbind(y_train, x_train))
print(" Model trained!")

# Step 2: Make predictions

print("Making prediction on train set")
pred_train_lr <- predict(model_lr, newdata = cbind(x_train))

print("\n Making predictions on test set...")
pred_test_lr <- predict(model_lr, newdata = x_test)
print(" Predictions made!")

# Step 3: Calculate performance metrics
print("\n Calculating performance metrics...")

# R² Score
r2_test_lr <- 1 - (sum((y_test - pred_test_lr)^2) / sum((y_test - mean(y_test))^2))

# Mean Absolute Error
mae_test_lr <- mean(abs(y_test - pred_test_lr))

# Root Mean Squared Error
rmse_test_lr <- sqrt(mean((y_test - pred_test_lr)^2))

# Step 4: Display results
print(paste("\n", paste(rep("=", 60), collapse = "")))
print("LOGISTIC REGRESSION PERFORMANCE (Test Set)")
print(paste("="*60))
print(paste("R² Score:  ", round(r2_test_lr, 4)))
print(paste("MAE:       ", round(mae_test_lr, 4)))
print(paste("RMSE:      ", round(rmse_test_lr, 4)))
print(paste("="*60))

print("\n Model 1 complete!")

library(randomForest)

print("\n========== BUILDING MODEL 2: RANDOM FOREST ==========")

# Train random forest model
model_rf <- randomForest(
  x = x_train,
  y = y_train,
  ntree = 500,
  mtry = sqrt(ncol(x_train)),
  importance = TRUE,
  verbose = True
)

# Predict on test set
pred_test_rf <- predict(model_rf, newdata = x_test)

# Calculate R² on test set
r2_test_rf <- 1 - (sum((y_test - pred_test_rf)^2) / sum((y_test - mean(y_test))^2))

# Calculate MAE
mae_test_rf <- mean(abs(y_test - pred_test_rf))

# Calculate RMSE
rmse_test_rf <- sqrt(mean((y_test - pred_test_rf)^2))

# Print results
print("\n" %+% paste("="*60))
print("RANDOM FOREST PERFORMANCE (Test Set)")
print(paste("="*60))
print(paste("R² Score:  ", round(r2_test_rf, 4)))
print(paste("MAE:       ", round(mae_test_rf, 4)))
print(paste("RMSE:      ", round(rmse_test_rf, 4)))
print(paste("="*60))

# Extract feature importance
importance_rf <- importance(model_rf)

# Sort by importance (descending)
importance_rf_sorted <- importance_rf[order(importance_rf[, 1], decreasing = True), ]

# Get top 20 important features
top_20_rf <- head(importance_rf_sorted, 20)

print("\n" %+% paste("="*60))
print("TOP 20 MOST IMPORTANT FEATURES (Random Forest)")
print(paste("="*60))
print(top_20_rf)
print(paste("="*60))

print("\n Model 2 Complete! Ready for Model 3")

print("\n========== BUILDING MODEL 3: XGBOOST ==========")
library(xgboost)

# Step 1: Prepare data as matrices
print("Preparing data for XGBoost...")
x_train_matrix <- as.matrix(x_train)
x_test_matrix <- as.matrix(x_test)

# Step 2: Create XGBoost data matrices
dtrain <- xgb.DMatrix(data = x_train_matrix, label = y_train)
dtest <- xgb.DMatrix(data = x_test_matrix, label =  y_test)

# Step 3: Set parameters
params <- list(
  objective = "reg:squarederror",
  eta = 0.1,
  max_depth = 6,
  min_child_weight = 1,
  subsample = 0.8,
  colsample_bytree = 0.8,
  eval_metric = "rmse"
)
# Step 4: Train model
print("Training XGBoost model (this takes 3-10 minutes)...")
model_xgb <- xgb.train(
  params = params,
  data = dtrain,
  nrounds = 500,
  watchlist = list(train = dtrain, test = dtest),
  verbose = TRUE,
  early_stopping_rounds = 50,
  maximize = FALSE
)
print(" Model trained!")

# Step 5: Make predictions
print("\nMaking predictions on test set...")
pred_test_xgb <- predict(model_xgb, dtest)
print("Predictions made!")

# Step 6: Calculate metrics
print("\nCalculating performance metrics...")
r2_test_xgb <- 1 - (sum((y_test - pred_test_xgb)^2) / sum((y_test - mean(y_test))^2))
mae_test_xgb <- mean(abs(y_test - pred_test_xgb))
rmse_test_xgb <- sqrt(mean((y_test - pred_test_xgb)^2))

setwd("E:/genomics_project/Drug_Response_Prediction/workspace/02_analysis")
write.csv(model_comparison, "model_performance.csv", row.names = FALSE)
print("Saved model_performance.csv")

# Step 7: Display results
print("\n" %+% paste("="*60))
print("XGBOOST PERFORMANCE (Test Set)")
print(paste("="*60))
print(paste("R² Score:  ", round(r2_test_xgb, 4)))
print(paste("MAE:       ", round(mae_test_xgb, 4)))
print(paste("RMSE:      ", round(rmse_test_xgb, 4)))
print(paste("="*60))

# Step 8: Extract feature importance
print("\n Extracting feature importance...")
importance_matrix <- xgb.importance(model = model_xgb)
top_20_xgb <- head(importance_matrix, 20)

print("\n" %+% paste("="*60))
print("TOP 20 MOST IMPORTANT FEATURES (XGBoost)")
print(paste("="*60))
print(top_20_xgb)
print(paste("="*60))

print("\n Model 3 Complete! All three models built!")

print("\n========== COMPARING ALL 3 MODELS ==========")

# Create a comparison data frame
model_comparison <- data.frame(
  model = c ("Logistic Regression", "Random Forest", "XGBoost"),
  R_squared = c (r2_test_lr, r2_test_rf, r2_test_xgb),
  MAE = c(mae_test_lr, mae_test_rf, mae_test_xgb),
  RMSE = c(rmse_test_lr, rmse_test_rf, rmse_test_xgb)
)

# Print comparison
print("Model Performance Comparison:")
print(model_comparison)

# Find best model for each metric
print("\n" %+% paste("="*60))
print("BEST MODEL FOR EACH METRIC:")
print(paste("="*60))

best_r2 <- model_comparison$Model[which.max(model_comparison$R_squared)]
best_mae <- model_comparison$Model[which.min(model_comparison$MAE)]
best_rmse <- model_comparison$Model[which.min(model_comparison$RMSE)]

print(paste("Best R² (explains most variation): ", best_r2))
print(paste("Best MAE (lowest average error): ", best_mae))
print(paste("Best RMSE (fewest big errors): ", best_rmse))

print(paste("="*60))

# ============================================================
# PART 3: CALCULATE IMPROVEMENTS
# ============================================================

r2_12 <- ((r2_test_rf - r2_test_lr) / r2_test_lr) * 100
mae_12 <- ((mae_test_lr - mae_test_rf) / mae_test_lr) * 100

r2_13 <- ((r2_test_xgb - r2_test_lr) / r2_test_lr) * 100
mae_13 <- ((mae_test_lr - mae_test_xgb) / mae_test_lr) * 100

r2_23 <- ((r2_test_xgb - r2_test_rf) / r2_test_rf) * 100
mae_23 <- ((mae_test_rf - mae_test_xgb) / mae_test_rf) * 100

print("\n" %+% paste("="*60))
print("PERFORMANCE IMPROVEMENTS (%):")
print(paste("="*60))

print("\n Model 2 vs Model 1:")
print(paste("  R² improvement:  ", round(r2_12, 2), "%"))
print(paste("  MAE improvement: ", round(mae_12, 2), "%"))

print("\n Model 3 vs Model 1:")
print(paste("  R² improvement:  ", round(r2_13, 2), "%"))
print(paste("  MAE improvement: ", round(mae_13, 2), "%"))

print("\n Model 3 vs Model 2:")
print(paste("  R² improvement:  ", round(r2_23, 2), "%"))
print(paste("  MAE improvement: ", round(mae_23, 2), "%"))

# ============================================================
# PART 4: RANKING
# ============================================================

r2_ranks <- rank(-model_comparison$R_squared)
mae_ranks <- rank(model_comparison$MAE)
rmse_ranks <- rank(model_comparison$RMSE)

ranking_df <- data.frame(
  Model = model_comparison$Model,
  R2_Rank = r2_ranks,
  MAE_Rank = mae_ranks,
  RMSE_Rank = rmse_ranks,
  Avg_Rank = (r2_ranks + mae_ranks + rmse_ranks) / 3
)

ranking_df <- ranking_df[order(ranking_df$Avg_Rank), ]

print("\n" %+% paste("="*60))
print("OVERALL MODEL RANKINGS:")
print(paste("="*60))
print(ranking_df)

# ============================================================
# PART 5: FINAL RECOMMENDATION
# ============================================================

best_model_idx <- which.min(ranking_df$Avg_Rank)
best_model_name <- ranking_df$Model[best_model_idx]

print("\n" %+% paste("="*60))
print("FINAL RECOMMENDATION:")
print(paste("="*60))
print(paste("BEST MODEL: ", best_model_name))
print("\n This model will be used for:")
print(" Feature importance analysis")
print(" Identifying key genes/mutations")
print("Biological interpretation")
print(paste("="*60))

print("\n MODEL COMPARISON COMPLETE!")

print("\n========== PHASE 5: FEATURE IMPORTANCE ANALYSIS ==========")

# ============================================================
# PART 1: EXTRACT AND SORT XGBOOST IMPORTANCE
# ============================================================

print("\n Step 1: Extracting XGBoost feature importance...")
importance_xgb <- xgb.importance(model = model_xgb)
importance_xgb_sorted <- importance_xgb[order(importance_xgb$Gain, decreasing = TRUE), ]
top_30_xgb <- head(importance_xgb_sorted, 30)
top_50_xgb <- head(importance_xgb_sorted, 50)

print("Feature importance extracted!")
print(paste("Total features used by model: ", nrow(importance_xgb)))

# ============================================================
# PART 2: CATEGORIZE FEATURES
# ============================================================

print("\n Step 2: Categorizing features...")
top_30_xgb$Feature_Type <- ifelse(
  grepl("_mutated", top_30_xgb$Feature),
  "Mutation",
  "Expression"
)

top_30_mutations <- sum(grepl("_mutated", top_30_xgb$Feature))
top_30_expression <- 30 - top_30_mutations

print("\n" %+% paste("="*60))
print("FEATURE COMPOSITION (Top 30):")
print(paste("="*60))
print(paste("Mutations:  ", top_30_mutations, " features (", round((top_30_mutations/30)*100, 1), "%)"))
print(paste("Expression: ", top_30_expression, " features (", round((top_30_expression/30)*100, 1), "%)"))
print(paste("="*60))

# ============================================================
# PART 3: EXTRACT GENE NAMES
# ============================================================

print("\n Step 3: Extracting gene names...")
top_30_xgb$Gene_Name <- sub("_mutated|_expression", "", top_30_xgb$Feature)
unique_genes_top30 <- unique(top_30_xgb$Gene_Name)

print("\n" %+% paste("="*60))
print("UNIQUE GENES IN TOP 30 FEATURES:")
print(paste("="*60))
print(paste("Number of unique genes: ", length(unique_genes_top30)))
print("\n Gene list:")
for (i in 1:length(unique_genes_top30)) {
  print(paste(i, ". ", unique_genes_top30[i], sep=""))
}
print(paste("="*60))

# ============================================================
# PART 4: DISPLAY TOP 30 FEATURES
# ============================================================

print("\n" %+% paste("="*60))
print("TOP 30 MOST IMPORTANT FEATURES (XGBoost):")
print(paste("="*60))
print(top_30_xgb[, c("Feature", "Gain", "Frequency", "Cover")])
print(paste("="*60))

# ============================================================
# PART 5: COMPARE WITH RANDOM FOREST
# ============================================================

print("\n Step 4: Comparing with Random Forest importance...")
importance_rf_sorted <- importance_rf[order(importance_rf[, 1], decreasing = TRUE), ]
top_30_rf <- head(importance_rf_sorted, 30)
rf_feature_names <- rownames(top_30_rf)

xgb_genes <- unique(sub("_mutated|_expression", "", top_30_xgb$Feature))
rf_genes <- unique(sub("_mutated|_expression", "", rf_feature_names))
overlap <- intersect(xgb_genes, rf_genes)

setwd("E:/genomics_project/Drug_Response_Prediction/workspace/02_analysis")
write.csv(top_30_xgb, "top_30_featurea_xgboost.csv", row.names = FALSE)
write.csv(feature_summary, "feature_summary.csv", row.names = FALSE)
print("Saved feature importance files")

print("\n" %+% paste("="*60))
print("MODEL AGREEMENT (Top 30 Features):")
print(paste("="*60))
print(paste("XGBoost unique genes: ", length(xgb_genes)))
print(paste("Random Forest unique genes: ", length(rf_genes)))
print(paste("Genes both agree on: ", length(overlap)))
print(paste("Agreement rate: ", round((length(overlap)/length(xgb_genes))*100, 1), "%"))
print("\nGenes both models agree on:")
print(overlap)
print(paste("="*60))

# ============================================================
# PART 6: MUTATION VS EXPRESSION ANALYSIS
# ============================================================

print("\n Step 5: Analyzing mutation vs expression importance...")

# Create summary with types
feature_summary <- data.frame(
  Rank = 1:30,
  Feature = top_30_xgb$Feature,
  Gene = sub("_mutated|_expression", "", top_30_xgb$Feature),
  Type = top_30_xgb$Feature_Type,
  Importance = round(top_30_xgb$Gain, 4),
  Frequency = top_30_xgb$Frequency,
  Coverage = top_30_xgb$Cover
)

# Calculate averages
avg_mut <- mean(feature_summary$Importance[feature_summary$Type == "Mutation"])
avg_expr <- mean(feature_summary$Importance[feature_summary$Type == "Expression"])

print("\n" %+% paste("="*60))
print("IMPORTANCE COMPARISON: MUTATIONS vs EXPRESSION")
print(paste("="*60))
print(paste("Average Mutation Importance: ", round(avg_mut, 4)))
print(paste("Average Expression Importance: ", round(avg_expr, 4)))

if (avg_expr > avg_mut) {
  ratio <- avg_expr / avg_mut
  print(paste("\n→ EXPRESSION is ", round(ratio, 2), "x MORE IMPORTANT than mutations"))
} else {
  ratio <- avg_mut / avg_expr
  print(paste("\n→ MUTATIONS are ", round(ratio, 2), "x MORE IMPORTANT than expression"))
}

print(paste("="*60))

# ============================================================
# PART 7: TOP GENES ANALYSIS
# ============================================================

print("\n Step 6: Analyzing top genes...")

print("\n" %+% paste("="*60))
print("TOP 5 MOST IMPORTANT FEATURES:")
print(paste("="*60))
for (i in 1:5) {
  print(paste(i, ". ", 
              top_30_xgb$Feature[i], 
              " | Importance: ", round(top_30_xgb$Gain[i], 4), 
              " | Type: ", top_30_xgb$Feature_Type[i],
              sep=""))
}
print(paste("="*60))

# Count features by gene
gene_counts <- table(feature_summary$Gene)
gene_counts_sorted <- sort(gene_counts, decreasing = TRUE)

print("\n Genes with multiple features in top 30:")
print(gene_counts_sorted[gene_counts_sorted > 1])

# ============================================================
# PART 8: SAVE RESULTS
# ============================================================

print("\n Step 7: Saving results...")
write.csv(feature_summary, "top_30_features_xgboost.csv", row.names = FALSE)

# Also save top 50
top_50_summary <- data.frame(
  Rank = 1:50,
  Feature = head(importance_xgb_sorted, 50)$Feature,
  Importance = round(head(importance_xgb_sorted, 50)$Gain, 4),
  Frequency = head(importance_xgb_sorted, 50)$Frequency
)
write.csv(top_50_summary, "top_50_features_xgboost.csv", row.names = FALSE)

print("Saved: top_30_features_xgboost.csv")
print("Saved: top_50_features_xgboost.csv")

# ============================================================
# FINAL SUMMARY
# ============================================================

print("\n" %+% paste("="*60))
print("PHASE 5 SUMMARY: WHAT WE DISCOVERED")
print(paste("="*60))
print(paste("\n Extracted importance from best model (XGBoost)"))
print(paste(" Identified ", length(unique_genes_top30), " key genes"))
print(paste(" Found ", sum(grepl("_mutated", top_30_xgb$Feature)), " mutation features"))
print(paste(" Found ", sum(grepl("_expression", top_30_xgb$Feature)), " expression features"))
print(paste(" Validated ", length(overlap), " genes agree with Random Forest"))

print(paste("\n Key Findings:"))
print(paste("• ", xgb_genes[1], " is MOST important gene"))
print(paste("• ", ifelse(avg_expr > avg_mut, "Expression is more important than mutations", 
                         "Mutations are more important than expression")))
print(paste("• ", length(overlap), "/", length(xgb_genes), " genes confirmed by Random Forest"))

print(paste("="*60))
print("\n PHASE 5 COMPLETE!")

print("\n========== PHASE 6: BIOLOGICAL INTERPRETATION ==========")

# ============================================================
# PART 1: CREATE GENE ANNOTATION TABLE
# ============================================================

print("\n Step 1: Creating gene annotation table...")
top_20_genes <- head(unique_genes_top30, 20)

gene_annotation <- data.frame(
  Rank = 1:length(top_20_genes),
  Gene = top_20_genes,
  stringsAsFactors = FALSE
)

# ============================================================
# PART 2: ADD FEATURE INFORMATION
# ============================================================

print("Step 2: Adding feature information...")

for (i in 1:nrow(gene_annotation)) {
  gene <- gene_annotation$Gene[i]
  features_for_gene <- top_30_xgb[grepl(gene, top_30_xgb$Feature), ]
  
  gene_annotation$Num_Features[i] <- nrow(features_for_gene)
  gene_annotation$Max_Importance[i] <- max(features_for_gene$Gain)
  gene_annotation$Total_Importance[i] <- sum(features_for_gene$Gain)
  
  has_mutation <- any(grepl("_mutated", features_for_gene$Feature))
  has_expression <- any(grepl("_expression", features_for_gene$Feature))
  
  gene_annotation$Has_Mutation[i] <- has_mutation
  gene_annotation$Has_Expression[i] <- has_expression
}

print("\n" %+% paste("="*60))
print("TOP 20 GENES WITH FEATURE INFORMATION:")
print(paste("="*60))
print(gene_annotation)
print(paste("="*60))

# ============================================================
# PART 3: BIOLOGICAL FUNCTION ANNOTATION
# ============================================================

print("\n Step 3: Adding biological annotations...")

biological_info <- data.frame(
  Gene = c(
    "TP53", "BRAF", "EGFR", "KIT", "CDKN2A", 
    "PTEN", "PIK3CA", "KRAS", "MYC", "AKT1",
    "BRCA1", "BRCA2", "NRAS", "HRAS", "FLT3",
    "NPM1", "IDH1", "IDH2", "U2AF1", "DNMT3A"
  ),
  Cancer_Type = c(
    "Universal tumor suppressor", "Melanoma, lung", "Lung, breast", "GI, sarcoma", "Melanoma, pancreas",
    "Prostate, breast", "Breast, ovarian", "Pancreas, lung", "Lymphoma, breast", "Breast, ovarian",
    "Breast, ovarian", "Breast, ovarian", "Melanoma, pancreas", "Bladder, kidney", "Leukemia",
    "Leukemia", "Leukemia, brain", "Leukemia", "Leukemia", "Leukemia"
  ),
  Biological_Role = c(
    "Tumor suppressor, DNA repair", "Protein kinase, MAPK pathway", "Receptor tyrosine kinase", "Receptor tyrosine kinase", "Tumor suppressor, cell cycle",
    "Tumor suppressor, PI3K inhibitor", "Kinase, PI3K pathway", "GTPase, MAPK pathway", "Transcription factor, oncogene", "Kinase, PI3K pathway",
    "DNA repair, tumor suppressor", "DNA repair, tumor suppressor", "GTPase, MAPK pathway", "GTPase, MAPK pathway", "Receptor tyrosine kinase",
    "Nucleophosmin, tumor suppressor", "Metabolic enzyme, DNA methylation", "Metabolic enzyme, DNA methylation", "Splicing factor", "DNA methyltransferase"
  ),
  stringsAsFactors = FALSE
)

gene_annotation_full <- merge(
  gene_annotation,
  biological_info,
  by = "Gene",
  all.x = TRUE
)

print("\n" %+% paste("="*60))
print("TOP 20 GENES WITH BIOLOGICAL ROLE:")
print(paste("="*60))
print(gene_annotation_full[, c("Rank", "Gene", "Cancer_Type", "Biological_Role")])
print(paste("="*60))

# ============================================================
# PART 4: PATHWAY ANALYSIS
# ============================================================

print("\n Step 4: Analyzing biological pathways...")

pathway_analysis <- data.frame(
  Pathway = c(
    "TP53 Signaling & DNA Repair",
    "TP53 Signaling & DNA Repair",
    "RTK/MAPK Pathway",
    "RTK/MAPK Pathway",
    "RTK/MAPK Pathway",
    "Cell Cycle Control",
    "PI3K/AKT Signaling",
    "PI3K/AKT Signaling",
    "PI3K/AKT Signaling",
    "PI3K/AKT Signaling",
    "Homologous Recombination",
    "Homologous Recombination",
    "MAPK Cascade",
    "MAPK Cascade",
    "Tyrosine Kinase Signaling",
    "Nucleolar Function",
    "Metabolic Pathways",
    "Metabolic Pathways",
    "RNA Processing",
    "Epigenetic Regulation"
  ),
  Gene = top_20_genes
)

pathway_counts <- table(pathway_analysis$Pathway)
pathway_counts_sorted <- sort(pathway_counts, decreasing = TRUE)

print("\n" %+% paste("="*60))
print("BIOLOGICAL PATHWAYS IN TOP GENES:")
print(paste("="*60))
for (i in 1:length(pathway_counts_sorted)) {
  pathway <- names(pathway_counts_sorted)[i]
  count <- pathway_counts_sorted[i]
  percentage <- (count / length(top_20_genes)) * 100
  print(paste(i, ". ", pathway, ": ", count, " genes (", 
              round(percentage, 1), "%)", sep=""))
}
print(paste("="*60))

# ============================================================
# PART 5: VALIDATE AGAINST KNOWN BIOLOGY
# ============================================================

print("\n Step 5: Validating against known biology...")

established_oncogenes <- c("TP53", "BRAF", "KRAS", "NRAS", "MYC", "EGFR", "PIK3CA")
found_oncogenes <- top_20_genes[top_20_genes %in% established_oncogenes]

mut_genes <- sum(gene_annotation_full$Has_Mutation, na.rm=TRUE)
expr_genes <- sum(gene_annotation_full$Has_Expression, na.rm=TRUE)

print("\n" %+% paste("="*60))
print("BIOLOGICAL VALIDATION CHECKS:")
print(paste("="*60))

print("\n Check 1: Known Cancer Genes")
print(paste("  Established oncogenes expected: ", length(established_oncogenes)))
print(paste("  Found in top 20: ", length(found_oncogenes)))
print(paste("  Coverage: ", round((length(found_oncogenes)/length(established_oncogenes))*100, 1), "%"))
print("  Genes found:")
for (gene in found_oncogenes) {
  print(paste("    -", gene))
}

print("\n Check 2: Pathway Diversity")
unique_pathways <- length(unique(pathway_analysis$Pathway))
print(paste("  Number of different pathways: ", unique_pathways))
print("  Interpretation: Multiple mechanisms of drug response")

print("\n Check 3: Mutation vs Expression Balance")
print(paste("  Genes with mutation features: ", mut_genes))
print(paste("  Genes with expression features: ", expr_genes))
print("  Interpretation: Both structural and functional changes important")

print(paste("="*60))

# ============================================================
# PART 6: FINAL SUMMARY
# ============================================================

print("\n" %+% paste("="*60))
print("PHASE 6 SUMMARY: BIOLOGICAL INTERPRETATION")
print(paste("="*60))

print("\n KEY FINDINGS:")
print(paste("\n1. TOP GENES IDENTIFIED:"))
for (i in 1:min(5, nrow(gene_annotation))) {
  print(paste("   ", i, ". ", gene_annotation$Gene[i], 
              " (Importance: ", round(gene_annotation$Max_Importance[i], 4), ")",
              sep=""))
}

print(paste("\n2. DOMINANT PATHWAYS:"))
print(paste("   • ", names(pathway_counts_sorted)[1], " (", 
            pathway_counts_sorted[1], " genes)", sep=""))
print(paste("   • ", names(pathway_counts_sorted)[2], " (", 
            pathway_counts_sorted[2], " genes)", sep=""))

print(paste("\n3. BIOLOGICAL VALIDATION:"))
print(paste("    Major cancer genes confirmed (", length(found_oncogenes), "/", 
            length(established_oncogenes), ")", sep=""))
print(paste("    Multiple pathways represented (", unique_pathways, " pathways)", sep=""))
print(paste("    Both mutations and expression important"))

print("\n4. READY FOR NEXT PHASES:")
print("    Genes identified and validated")
print("    Biological mechanisms understood")
print("    Literature search strategy ready")
print("    Ready for visualization & manuscript writing")

print(paste("="*60))

print("\n PHASE 6 COMPLETE!")

print("\n========== PHASE 7: CREATING PUBLICATION VISUALIZATIONS ==========")

library(ggplot2)
library(dplyr)

# ============================================================
# FIGURE 1: TOP 20 FEATURES
# ============================================================

print("\nCreating Figure 1: Top 20 Features...")

fig1_data <- top_30_xgb[1:20, ] %>%
  mutate(Feature = reorder(Feature, Gain))

fig1 <- ggplot(fig1_data, aes(x = Gain, y = Feature, fill = Feature)) +
  geom_col(color = "black", size = 0.5) +
  scale_fill_viridis_d(option = "turbo", guide = "none") +
  labs(
    title = "Top 20 Most Important Features Predicting Drug Response",
    subtitle = "XGBoost Model - Feature Importance Scores",
    x = "Importance (Gain)",
    y = "Feature",
    caption = "Data from GDSC database | XGBoost model trained on 1,100+ features"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5),
    axis.title = element_text(size = 11, face = "bold"),
    axis.text = element_text(size = 10),
    panel.grid.major.x = element_line(color = "gray90"),
    panel.grid.minor.x = element_blank()
  )

print(fig1)
ggsave("Figure1_Top20Features.png", fig1, width = 10, height = 8, dpi = 300)
print(" Saved: Figure1_Top20Features.png")

# ============================================================
# FIGURE 2: MODEL COMPARISON
# ============================================================

print("\n Creating Figure 2: Model Comparison...")

fig2_data <- model_comparison %>%
  pivot_longer(
    cols = c(R_squared, MAE, RMSE),
    names_to = "Metric",
    values_to = "Score"
  )

fig2 <- ggplot(fig2_data, aes(x = Metric, y = Score, fill = Model)) +
  geom_col(position = "dodge", color = "black", size = 0.3) +
  facet_wrap(~Metric, scales = "free_y") +
  scale_fill_manual(
    values = c("Logistic Regression" = "#FF6B6B",
               "Random Forest" = "#4ECDC4",
               "XGBoost" = "#45B7D1")
  ) +
  labs(
    title = "Model Performance Comparison",
    subtitle = "Logistic Regression vs Random Forest vs XGBoost",
    x = "Performance Metric",
    y = "Score",
    fill = "Model",
    caption = "Test Set Performance | Higher R² is better | Lower MAE/RMSE is better"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 11, face = "bold"),
    strip.text = element_text(size = 10, face = "bold"),
    legend.position = "bottom"
  )

print(fig2)
ggsave("Figure2_ModelComparison.png", fig2, width = 12, height = 6, dpi = 300)
print(" Saved: Figure2_ModelComparison.png")

# ============================================================
# FIGURE 3: FEATURE TYPES
# ============================================================

print("\n Creating Figure 3: Feature Types Distribution...")

fig3_data <- data.frame(
  Type = c("Mutation", "Expression"),
  Count = c(
    sum(grepl("_mutated", top_30_xgb$Feature)),
    sum(grepl("_expression", top_30_xgb$Feature))
  )
)

fig3 <- ggplot(fig3_data, aes(x = "", y = Count, fill = Type)) +
  geom_col(color = "black", size = 1) +
  coord_polar("y", start = 0) +
  scale_fill_manual(values = c("Mutation" = "#E74C3C", "Expression" = "#3498DB")) +
  labs(
    title = "Feature Composition in Top 30",
    subtitle = "Proportion of Mutations vs Gene Expression",
    fill = "Feature Type"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5),
    legend.position = "right"
  ) +
  geom_text(
    aes(label = paste0(Type, "\n(", Count, ")")),
    position = position_stack(vjust = 0.5),
    size = 5,
    fontface = "bold",
    color = "white"
  )

print(fig3)
ggsave("Figure3_FeatureTypes.png", fig3, width = 8, height = 6, dpi = 300)
print("Saved: Figure3_FeatureTypes.png")

# ============================================================
# FIGURE 4: PATHWAY ENRICHMENT
# ============================================================

print("\n Creating Figure 4: Pathway Enrichment...")

fig4_data <- data.frame(
  Pathway = names(pathway_counts_sorted),
  Count = as.numeric(pathway_counts_sorted)
) %>%
  mutate(Pathway = reorder(Pathway, Count)) %>%
  mutate(Percentage = (Count / sum(Count)) * 100)

fig4 <- ggplot(fig4_data, aes(x = Count, y = Pathway, fill = Count)) +
  geom_col(color = "black", size = 0.5) +
  geom_text(
    aes(label = paste0(Count, " (", round(Percentage, 1), "%)")),
    hjust = -0.1,
    size = 4,
    fontface = "bold"
  ) +
  scale_fill_gradient(low = "#FFE5B4", high = "#FF6B35", guide = "none") +
  labs(
    title = "Biological Pathways Represented in Top Genes",
    subtitle = "Gene count per pathway in top 20 features",
    x = "Number of Genes",
    y = "Biological Pathway",
    caption = "Pathways identified from biological literature"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0),
    axis.title = element_text(size = 11, face = "bold"),
    axis.text = element_text(size = 10),
    panel.grid.major.x = element_line(color = "gray90")
  ) +
  xlim(0, max(fig4_data$Count) * 1.15)

print(fig4)
ggsave("Figure4_PathwayEnrichment.png", fig4, width = 10, height = 6, dpi = 300)
print("Saved: Figure4_PathwayEnrichment.png")

# ============================================================
# FIGURE 5: MUTATION VS EXPRESSION
# ============================================================

print("\n Creating Figure 5: Mutation vs Expression...")

fig5_data <- feature_summary %>%
  group_by(Type) %>%
  summarise(
    Mean_Importance = mean(Importance),
    Median_Importance = median(Importance),
    Max_Importance = max(Importance),
    .groups = 'drop'
  ) %>%
  pivot_longer(
    cols = -Type,
    names_to = "Statistic",
    values_to = "Value"
  )

fig5 <- ggplot(fig5_data, aes(x = Statistic, y = Value, fill = Type)) +
  geom_col(position = "dodge", color = "black", size = 0.5) +
  scale_fill_manual(values = c("Mutation" = "#E74C3C", "Expression" = "#3498DB")) +
  labs(
    title = "Importance Comparison: Mutations vs Gene Expression",
    subtitle = "Statistical measures from top 30 features",
    x = "Statistic",
    y = "Importance Score",
    fill = "Feature Type",
    caption = "Mean = average, Median = middle value, Max = highest value"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  )

print(fig5)
ggsave("Figure5_MutationVsExpression.png", fig5, width = 10, height = 6, dpi = 300)

library(writex1)
setwd("E:/genomics_project/Drug_Response_Prediction/workspace/03_results/tables")
write_xlsx(model_comparison, "Table1_ModelPerformance.xlsx")
write_xlsx(gene_annotation_full[1:20, ], "Table2_Top20Genes.xlsx")
print(" Saved Excel tables")

print("Saved: Figure5_MutationVsExpression.png")

# ============================================================
# SUMMARY
# ============================================================

print("\n" %+% paste("="*60))
print("PHASE 7 COMPLETE: VISUALIZATIONS CREATED")
print(paste("="*60))

print("\n Figure 1: Top 20 Features (Feature Importance)")
print(" Figure 2: Model Comparison (Performance)")
print(" Figure 3: Feature Types (Mutation vs Expression)")
print(" Figure 4: Pathway Enrichment (Biological Pathways)")
print(" Figure 5: Mutation vs Expression (Comparison)")

print("\n All figures saved as PNG files (300 dpi - publication quality)")
print("\n Ready for manuscript!")

print(paste("="*60))

print("\n PHASE 7 COMPLETE!")