# Random Forest on 64 and 13 predictors, with a multi-parameter grid search.
# The fixed Lithuania test rectangle and the classification threshold stay unchanged.
library(randomForest)
library(pROC)
library(ggplot2)
source("Modeling_setup.R")
source("Model_evaluation.R")

all_features <- readLines("data/processed/predictor_columns.txt")
data$land_cover_clc <- factor(data$land_cover_clc)
train <- data[data$sample == "train", ]
test <- data[data$sample == "test", ]
stopifnot(length(all_features) == 64, length(selected_features) == 13)
dir.create("plots", showWarnings = FALSE)

# One fixed 80/20 stratified split INSIDE train, shared by both searches.
# The geographic test area is never used to select parameters.
set.seed(42)
validation_rows <- unlist(lapply(split(seq_len(nrow(train)), train$y), function(rows) {
  sample(rows, floor(length(rows)*0.2))
}))
fitting_rows <- setdiff(seq_len(nrow(train)), validation_rows)
stopifnot(!length(intersect(train$cell_id, test$cell_id)))

fit_forest <- function(rows, features, parameters) {
  y <- factor(train$y[rows], levels = c(0,1), labels = c("background", "presence"))
  n <- min(table(y))
  set.seed(42)
  randomForest(x = train[rows, features], y = y,
    ntree = parameters$ntree, mtry = parameters$mtry,
    nodesize = parameters$nodesize, maxnodes = parameters$maxnodes,
    sampsize = c(n, n), importance = FALSE)
}

run_forest <- function(features, name, file_prefix) {
  # Full Cartesian grid: 2 x 2 x 2 x 2 = 16 combinations per feature set.
  grid <- expand.grid(
    mtry = c(floor(sqrt(length(features))), 2*floor(sqrt(length(features)))),
    nodesize = c(5, 20), maxnodes = c(50, 150), ntree = c(200, 500))
  grid$validation_auc <- NA_real_
  for (i in seq_len(nrow(grid))) {
    message(name, ": grid ", i, "/", nrow(grid))
    model <- fit_forest(fitting_rows, features, grid[i, ])
    p <- predict(model, train[validation_rows, features], type = "prob")[, "presence"]
    grid$validation_auc[i] <- as.numeric(auc(roc(train$y[validation_rows], p,
      levels = c(0,1), direction = "<", quiet = TRUE)))
  }
  # AUC ties favour fewer trees, fewer leaves and larger terminal nodes.
  grid <- grid[order(-grid$validation_auc, grid$ntree, grid$maxnodes, -grid$nodesize, grid$mtry), ]
  best <- grid[1, ]
  cat("\nBest validation parameters:", name, "\n")
  print(best, row.names = FALSE)

  # Refit the selected configuration on ALL train, then test once at threshold 0.5.
  model <- fit_forest(seq_len(nrow(train)), features, best)
  p <- predict(model, test[features], type = "prob")[, "presence"]
  scores <- evaluate_model(test$y, p, paste("Random Forest:", name), file_prefix, test)
  list(model = model, scores = scores, grid = grid, best = best, probability = p,
       train_cell_ids = train$cell_id, test_cell_ids = test$cell_id,
       fitting_cell_ids = train$cell_id[fitting_rows], validation_cell_ids = train$cell_id[validation_rows])
}

rf_64 <- run_forest(all_features, "64 features", "05_random_forest_64")
rf_13 <- run_forest(selected_features, "13 features", "06_random_forest_13")
rf_results <- rbind(rf_64$scores, rf_13$scores)
print(rf_results, row.names = FALSE, digits = 4)
cat("\nGrid selection: validation AUC only. Final classification threshold: 0.5.\n")
# Models, complete search grids and results remain in R; no extra files are exported.
