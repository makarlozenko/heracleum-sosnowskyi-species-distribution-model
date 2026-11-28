# MaxEnt presence-background models on 64 and 13 predictors.
# Install once if needed: install.packages("maxnet").
.libPaths(c(".R-library", .libPaths()))
library(maxnet)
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

# Exactly the same fixed fitting/validation rows as in Random_forest.R.
set.seed(42)
validation_rows <- unlist(lapply(split(seq_len(nrow(train)), train$y), function(rows) {
  sample(rows, floor(length(rows)*0.2))
}))
fitting_rows <- setdiff(seq_len(nrow(train)), validation_rows)
stopifnot(!length(intersect(train$cell_id, test$cell_id)))

fit_maxent <- function(rows, features, parameters) {
  x <- train[rows, features]
  y <- train$y[rows]

  # Include presence environments in background, as MaxEnt normally does.
  # Do this explicitly to avoid maxnet 0.1.4's slow row-by-row comparisons.
  background <- x[y == 0, , drop = FALSE]
  presence <- x[y == 1, , drop = FALSE]
  duplicate <- duplicated(rbind(background, presence))
  additions <- presence[!tail(duplicate, nrow(presence)), , drop = FALSE]
  x <- rbind(x, additions)
  y <- c(y, rep(0, nrow(additions)))

  formula <- maxnet.formula(y, x, classes = parameters$classes)
  maxnet(y, x, f = formula, regmult = parameters$regmult,
         addsamplestobackground = FALSE, maxit = 1000000)
}

run_maxent <- function(features, name, file_prefix) {
  # l = linear; lq = linear + quadratic; lqh also includes hinge features.
  grid <- expand.grid(classes = c("l", "lq", "lqh"), regmult = c(1, 2, 4),
                      stringsAsFactors = FALSE)
  grid$validation_auc <- NA_real_
  grid$error <- NA_character_
  for (i in seq_len(nrow(grid))) {
    message(name, ": grid ", i, "/", nrow(grid), " (", grid$classes[i], ", ", grid$regmult[i], ")")
    tryCatch({
      model <- fit_maxent(fitting_rows, features, grid[i, ])
      p <- as.numeric(predict(model, train[validation_rows, features], type = "logistic", clamp = TRUE))
      stopifnot(all(is.finite(p)))
      grid$validation_auc[i] <- as.numeric(auc(roc(train$y[validation_rows], p,
        levels = c(0,1), direction = "<", quiet = TRUE)))
    }, error = function(e) {
      grid$error[i] <<- conditionMessage(e)
      message("Candidate failed: ", conditionMessage(e))
    })
    gc(verbose = FALSE)
  }
  stopifnot(any(is.finite(grid$validation_auc)))
  # Ties favour simpler feature classes and stronger regularisation.
  grid <- grid[order(-grid$validation_auc, match(grid$classes, c("l", "lq", "lqh")),
                     -grid$regmult, na.last = TRUE), ]
  best <- grid[1, ]
  cat("\nBest validation parameters:", name, "\n")
  print(best, row.names = FALSE)
  if (any(!is.na(grid$error))) print(grid[!is.na(grid$error), ], row.names = FALSE)

  # Refit on all train, then evaluate the unchanged test area at threshold 0.5.
  model <- fit_maxent(seq_len(nrow(train)), features, best)
  p <- as.numeric(predict(model, test[features], type = "logistic", clamp = TRUE))
  scores <- evaluate_model(test$y, p, paste("MaxEnt:", name), file_prefix, test)
  list(model = model, scores = scores, grid = grid, best = best, probability = p,
       train_cell_ids = train$cell_id, test_cell_ids = test$cell_id,
       fitting_cell_ids = train$cell_id[fitting_rows], validation_cell_ids = train$cell_id[validation_rows])
}

maxent_64 <- run_maxent(all_features, "64 features", "07_maxent_64")
maxent_13 <- run_maxent(selected_features, "13 features", "08_maxent_13")
maxent_results <- rbind(maxent_64$scores, maxent_13$scores)
print(maxent_results, row.names = FALSE, digits = 4)
cat("\nMaxEnt logistic output; fixed threshold 0.5. Scores are not calibrated occurrence probabilities.\n")
# Search grids, models and results remain in R; only ROC and error maps are saved.
