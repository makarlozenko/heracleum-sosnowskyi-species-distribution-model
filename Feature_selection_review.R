# Diagnostic ablation on training/validation data only. No new test-set selection.
library(randomForest)
library(pROC)
source("Modeling_setup.R")
training <- data[data$sample == "train", ]
training$land_cover_clc <- factor(training$land_cover_clc)
set.seed(42)
validation <- unlist(lapply(split(seq_len(nrow(training)), training$y), function(rows) {
  sample(rows, floor(length(rows)*.2))
}))
fitting <- setdiff(seq_len(nrow(training)), validation)

# The original 64 -> 15 -> 13 steps can be checked independently.
feature_sets <- list(
  selected_13 = selected_features,
  before_correlation_15 = predictors,
  with_CORINE_16 = c(predictors, "land_cover_clc"),
  all_64 = readLines("data/processed/predictor_columns.txt"))
rho <- cor(training[predictors], method = "spearman")
pairs <- which(abs(rho) > .8 & upper.tri(rho), arr.ind = TRUE)
print(data.frame(first = rownames(rho)[pairs[,1]], second = colnames(rho)[pairs[,2]],
                 correlation = rho[pairs]), row.names = FALSE)

# Fixed parameters isolate feature-set changes for this one RF configuration.
# This is a diagnostic, not a search for a universally optimal feature set.
ablation <- do.call(rbind, lapply(names(feature_sets), function(name) {
  features <- feature_sets[[name]]
  y <- factor(training$y[fitting], levels = c(0,1))
  set.seed(42)
  model <- randomForest(training[fitting, features], y, ntree = 200, mtry = 3,
    nodesize = 20, maxnodes = 150, sampsize = rep(min(table(y)), 2))
  p <- predict(model, training[validation, features], type = "prob")[, "1"]
  data.frame(Set = name, Predictors = length(features), Validation_AUC = as.numeric(auc(
    roc(training$y[validation], p, levels = c(0,1), direction = "<", quiet = TRUE))))
}))
print(ablation, row.names = FALSE, digits = 5)
cat("Validation only; same rows and fixed parameters; test labels were not used.\n")
