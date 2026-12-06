# ONE FILE FOR ALL MODEL TRAINING.
# Run from the project directory: source("Final_analysis.R").
# FALSE: reuse our saved predictions and redraw figures (quick).
# TRUE: repeat all training and parameter searches, then redraw figures.
train_models <- FALSE

.libPaths(c(".R-library", .libPaths()))
library(pROC)
library(ggplot2)
library(randomForest)
library(maxnet)
library(xgboost)

# 1. DATA, THREE PREDICTOR SETS AND ONE SHARED SPLIT
# Read the same OLD dataset and define the three predictor sets for every model.
csv_file <- "data/processed/model_table.csv"
stopifnot(unname(tools::md5sum(csv_file)) == "27b6b6a6b8e6f98f0eddcd292797d6f8")
data <- read.csv(csv_file)
# One fixed test rectangle in LKS-94 coordinates (metres).
# Change these four bounds here to use another area for every model.
test_extent <- c(xmin = 450000, xmax = 550000, ymin = 6050000, ymax = 6150000)

assign_sample <- function(data) {
  inside <- data$x_m >= test_extent["xmin"] & data$x_m < test_extent["xmax"] &
    data$y_m >= test_extent["ymin"] & data$y_m < test_extent["ymax"]
  ifelse(inside, "test", "train")
}
data$sample <- assign_sample(data)
all_features <- readLines("data/processed/predictor_columns.txt")

# Historical manual selection, kept unchanged for comparison.
selected_features <- c(
  "bio1_temp_mean_c", "bio4_temp_sd_x100", "bio8_temp_wettest_quarter_c",
  "bio12_precip_annual_mm", "bio13_precip_wettest_month_mm", "bio15_precip_cv_pct",
  "lc_fraction_artificial", "lc_fraction_agriculture", "lc_fraction_wetland", "lc_fraction_water",
  "distance_road_m", "distance_waterway_m", "distance_settlement_m")

# Our correlation/MI selection, previously calculated on TRAINING rows only.
# Final shared predictor list for the pinned OLD 11,256-row dataset.
# Recomputed from scratch by Variable_selection.R with |Spearman rho| >= 0.7.
# Five semantic blocks; complete-linkage groups; highest empirical MI per group.
# Correlations, bin boundaries and MI use only the 9,248 training rows.
# MI uses 10 equal-width bins; CORINE is categorical. Test rows are excluded.
# This is cluster-based reduction, not a guarantee of pairwise decorrelation.
final_features <- c(
  "bio13_precip_wettest_month_mm",
  "bio15_precip_cv_pct",
  "elevation_m",
  "tavg_07",
  "tavg_09",
  "tmin_01",
  "tmin_04",
  "tmin_06",
  "tmin_12",
  "tmax_04",
  "tmax_05",
  "tmax_08",
  "tmax_09",
  "tmax_10",
  "tmax_11",
  "prec_04",
  "prec_05",
  "prec_06",
  "prec_09",
  "prec_11",
  "land_cover_clc",
  "lc_fraction_artificial",
  "lc_fraction_forest_seminatural",
  "lc_fraction_wetland",
  "lc_fraction_water",
  "distance_road_m",
  "distance_waterway_m",
  "distance_settlement_m"
)
stopifnot(nrow(data) == 11256, length(all_features) == 64,
          length(selected_features) == 13, length(final_features) == 28,
          all(c(selected_features, final_features) %in% all_features))
feature_lists <- list(`64` = all_features, `13` = selected_features, `28` = final_features)
setup <- list(data = data, selected_features = selected_features,
              final_features = final_features, test_extent = test_extent)

# Same fixed stratified 80/20 split inside train for parameters and thresholds.
train <- data[data$sample == "train", ]
test <- data[data$sample == "test", ]
set.seed(42)
validation_rows <- integer(0)
for (class_value in c(0, 1)) {
  class_rows <- which(train$y == class_value)
  chosen_rows <- sample(class_rows, floor(length(class_rows)*0.2))
  validation_rows <- c(validation_rows, chosen_rows)
}
fitting_rows <- setdiff(seq_len(nrow(train)), validation_rows)
stopifnot(nrow(train) == 9248, nrow(test) == 2008,
          !any(train$cell_id %in% test$cell_id))

# All tree models use the same categorical vocabulary learned from train.
train$land_cover_clc <- factor(train$land_cover_clc)
test$land_cover_clc <- factor(test$land_cover_clc, levels = levels(train$land_cover_clc))

# 2. SHARED METRICS AND VALIDATION-ONLY THRESHOLD SELECTION
# Shared evaluation: every model uses exactly the same metrics and threshold rule.
model_scores <- function(y, probability, threshold) {
  positive <- probability >= threshold
  tp <- sum(positive & y == 1)
  fp <- sum(positive & y == 0)
  fn <- sum(!positive & y == 1)
  tn <- sum(!positive & y == 0)
  order_rows <- order(probability, decreasing = TRUE)
  ends <- c(which(diff(probability[order_rows]) != 0), length(y))
  found <- cumsum(y[order_rows])[ends]
  recall_curve <- found/sum(y)
  precision_curve <- found/ends
  data.frame(Threshold = threshold,
    ROC_AUC = as.numeric(pROC::auc(pROC::roc(y, probability, levels = c(0,1), direction = "<", quiet = TRUE))),
    AP = sum(diff(c(0, recall_curve))*precision_curve),
    Precision = if (tp+fp > 0) tp/(tp+fp) else NA_real_,
    Recall = tp/(tp+fn), Specificity = tn/(tn+fp),
    F1 = 2*tp/(2*tp+fp+fn), TSS = tp/(tp+fn)+tn/(tn+fp)-1,
    TP = tp, FP = fp, FN = fn, TN = tn)
}

# Choose a cutoff using VALIDATION labels only. The test sample is not an argument.
choose_threshold <- function(y, probability) {
  candidates <- sort(unique(c(0, 0.5, 1, probability)))
  grid <- data.frame(Threshold = candidates, TSS = NA_real_)
  for (i in seq_along(candidates)) {
    positive <- probability >= candidates[i]
    grid$TSS[i] <- mean(positive[y == 1])+mean(!positive[y == 0])-1
  }
  # For equal TSS, prefer the cutoff closest to 0.5, then the smaller cutoff.
  best <- order(-grid$TSS, abs(grid$Threshold-0.5), grid$Threshold)[1]
  list(threshold = grid$Threshold[best], curve = grid)
}

evaluate_model <- function(y, p, name, file_prefix, test_data, features,
                           validation_y, validation_p, tuning = NULL) {
  stopifnot(all(is.finite(p)), all(p >= 0 & p <= 1),
            all(is.finite(validation_p)), all(validation_p >= 0 & validation_p <= 1))
  choice <- choose_threshold(validation_y, validation_p)
  fixed <- model_scores(y, p, 0.5)
  tuned <- model_scores(y, p, choice$threshold)
  fixed$Model <- name
  tuned$Model <- name
  fixed$Policy <- "Fixed 0.5"
  tuned$Policy <- "Validation TSS"
  both <- rbind(fixed, tuned)
  cache_file <- "data/processed/model_results.rds"
  cache <- if (file.exists(cache_file)) readRDS(cache_file) else list()
  cache[[file_prefix]] <- list(scores = fixed, threshold_scores = both,
    y = y, probability = p, cell_id = test_data$cell_id, threshold = 0.5,
    selected_threshold = choice$threshold, validation_y = validation_y,
    validation_probability = validation_p, threshold_curve = choice$curve,
    fitting_cell_ids = train$cell_id[fitting_rows], validation_cell_ids = train$cell_id[validation_rows],
    train_cell_ids = train$cell_id, test_extent = test_extent, features = features,
    tuning = tuning, data_md5 = unname(tools::md5sum("data/processed/model_table.csv")))
  saveRDS(cache, cache_file)
  print(both[c("Model", "Policy", "Threshold", "ROC_AUC", "AP", "Precision", "Recall", "Specificity", "F1", "TSS")], row.names = FALSE, digits = 4)
  fixed
}

# 3. ORDINARY LOGISTIC REGRESSION
# Scale on fitting rows for validation, then on all train for final prediction.
fit_logistic <- function(training, testing, features) {
  # Logistic uses CORINE class 211 as reference; other models keep their own order.
  if ("land_cover_clc" %in% features) {
    training$land_cover_clc <- relevel(training$land_cover_clc, ref = "211")
    testing$land_cover_clc <- factor(testing$land_cover_clc, levels = levels(training$land_cover_clc))
  }
  numeric_features <- features[vapply(training[features], is.numeric, logical(1))]
  for (v in numeric_features) {
    center <- mean(training[[v]])
    spread <- sd(training[[v]])
    if (spread == 0) spread <- 1
    training[[v]] <- (training[[v]]-center)/spread
    testing[[v]] <- (testing[[v]]-center)/spread
  }
  # Explicit matrices keep the same CORINE categories in both samples.
  # Rare categories missing in fitting have zero contribution, like redundant columns.
  formula <- reformulate(features)
  x <- model.matrix(formula, training)
  new_x <- model.matrix(formula, testing)
  stopifnot(identical(colnames(x), colnames(new_x)))
  model <- glm.fit(x, training$y, family = binomial(), control = glm.control(maxit = 100))
  stopifnot(model$converged)
  beta <- model$coefficients
  beta[is.na(beta)] <- 0
  list(model = model, probability = plogis(drop(new_x %*% beta)))
}

if (train_models) {
  logistic_models <- list()
  prefixes <- c(`64` = "03_logistic_64", `13` = "04_logistic_13", `28` = "11_logistic_28")
  for (set in names(feature_lists)) {
    features <- feature_lists[[set]]
    validation_fit <- fit_logistic(train[fitting_rows, ], train[validation_rows, ], features)
    final_fit <- fit_logistic(train, test, features)
    scores <- evaluate_model(test$y, final_fit$probability,
      paste0("Logistic: ", set, " features"), prefixes[[set]], test, features,
      validation_y = train$y[validation_rows], validation_p = validation_fit$probability)
    logistic_models[[set]] <- final_fit$model
  }
}

# 4. RANDOM FOREST: 16 PARAMETER COMBINATIONS PER FEATURE SET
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
  grid$Candidate <- seq_len(nrow(grid))
  grid$validation_auc <- NA_real_
  validation_predictions <- list()
  for (i in seq_len(nrow(grid))) {
    message(name, ": grid ", i, "/", nrow(grid))
    model <- fit_forest(fitting_rows, features, grid[i, ])
    p <- predict(model, train[validation_rows, features], type = "prob")[, "presence"]
    validation_predictions[[i]] <- p
    grid$validation_auc[i] <- as.numeric(auc(roc(train$y[validation_rows], p,
      levels = c(0,1), direction = "<", quiet = TRUE)))
  }
  # AUC ties favour fewer trees, fewer leaves and larger terminal nodes.
  grid <- grid[order(-grid$validation_auc, grid$ntree, grid$maxnodes, -grid$nodesize, grid$mtry), ]
  best <- grid[1, ]
  cat("\nBest validation parameters:", name, "\n")
  print(best, row.names = FALSE)

  # Refit on all train; evaluate both thresholds using the same test scores.
  model <- fit_forest(seq_len(nrow(train)), features, best)
  p <- predict(model, test[features], type = "prob")[, "presence"]
  scores <- evaluate_model(test$y, p, paste("Random Forest:", name), file_prefix, test, features = features,
    validation_y = train$y[validation_rows], validation_p = validation_predictions[[best$Candidate]],
    tuning = list(grid = grid, best = best))
  list(model = model, scores = scores, grid = grid, best = best, probability = p,
       train_cell_ids = train$cell_id, test_cell_ids = test$cell_id,
       fitting_cell_ids = train$cell_id[fitting_rows], validation_cell_ids = train$cell_id[validation_rows])
}

if (train_models) {
  rf_models <- list()
  prefixes <- c(`64` = "05_random_forest_64", `13` = "06_random_forest_13", `28` = "12_random_forest_28")
  for (set in names(feature_lists)) {
    rf_models[[set]] <- run_forest(feature_lists[[set]], paste(set, "features"), prefixes[[set]])
  }
}

# 5. MAXENT: 32 PARAMETER COMBINATIONS PER FEATURE SET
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

  # Keep the usual feature names, so maxnet can predict correctly.
  hinge <- function(x) {
    basis <- maxnet::hinge(x, nknots = parameters$knots)
    # The full-range hinge occurs twice. Keep one identical column.
    basis[, !duplicated(colnames(basis)), drop = FALSE]
  }
  formula <- maxnet.formula(y, x, classes = parameters$classes)
  environment(formula) <- environment()
  maxnet(y, x, f = formula, regmult = parameters$regmult,
         addsamplestobackground = FALSE, maxit = 1000000)
}

run_maxent <- function(features, name, file_prefix) {
  # L linear, Q quadratic, H hinge, P pairwise products.
  grid <- expand.grid(classes = c("l", "lq", "h", "lqh", "lqph"),
                      regmult = c(0.5, 1, 2, 4), knots = c(10, 50), stringsAsFactors = FALSE)
  # L/LQ have no hinge: do not fit identical models twice.
  grid <- grid[grepl("h", grid$classes) | grid$knots == 50, ]
  rownames(grid) <- NULL
  grid$Candidate <- seq_len(nrow(grid))
  grid$validation_auc <- NA_real_
  grid$error <- NA_character_
  validation_predictions <- list()

  # Checkpoint completed candidates, so an interrupted run can resume.
  search_file <- "data/processed/maxent_search.rds"
  searches <- if (file.exists(search_file)) readRDS(search_file) else list()
  settings <- list(features = features, grid = grid, fitting_ids = train$cell_id[fitting_rows],
    data_md5 = unname(tools::md5sum("data/processed/model_table.csv")),
    fit_code = paste(deparse(body(fit_maxent)), collapse = "\n"))
  saved <- searches[[name]]
  if (!is.null(saved) && identical(saved$settings, settings)) {
    grid <- saved$grid
    validation_predictions <- saved$validation_predictions
  }
  for (i in seq_len(nrow(grid))) {
    if (is.finite(grid$validation_auc[i]) || !is.na(grid$error[i])) next
    message(name, ": MaxEnt grid ", i, "/", nrow(grid), " (", grid$classes[i],
            ", penalty ", grid$regmult[i], ", knots ", grid$knots[i], ")")
    tryCatch({
      model <- fit_maxent(fitting_rows, features, grid[i, ])
      p <- as.numeric(predict(model, train[validation_rows, features], type = "logistic", clamp = TRUE))
      stopifnot(all(is.finite(p)))
      validation_predictions[[i]] <- p
      grid$validation_auc[i] <- as.numeric(auc(roc(train$y[validation_rows], p,
        levels = c(0,1), direction = "<", quiet = TRUE)))
    }, error = function(e) {
      grid$error[i] <<- conditionMessage(e)
      message("Candidate failed: ", conditionMessage(e))
    })
    searches[[name]] <- list(settings = settings, grid = grid,
                             validation_predictions = validation_predictions)
    saveRDS(searches, search_file)
    gc(verbose = FALSE)
  }
  stopifnot(any(is.finite(grid$validation_auc)))
  # Ties favour simpler feature classes and stronger regularisation.
  grid <- grid[order(-grid$validation_auc, match(grid$classes, c("l", "lq", "h", "lqh", "lqph")),
                     -grid$regmult, grid$knots, na.last = TRUE), ]
  best <- grid[1, ]
  cat("\nBest validation parameters:", name, "\n")
  print(best, row.names = FALSE)
  if (any(!is.na(grid$error))) print(grid[!is.na(grid$error), ], row.names = FALSE)

  # Refit on all train; evaluate both thresholds using the same test scores.
  model <- fit_maxent(seq_len(nrow(train)), features, best)
  p <- as.numeric(predict(model, test[features], type = "logistic", clamp = TRUE))
  scores <- evaluate_model(test$y, p, paste("MaxEnt:", name), file_prefix, test, features = features,
    validation_y = train$y[validation_rows], validation_p = validation_predictions[[best$Candidate]],
    tuning = list(grid = grid, best = best))
  list(model = model, scores = scores, grid = grid, best = best, probability = p,
       train_cell_ids = train$cell_id, test_cell_ids = test$cell_id,
       fitting_cell_ids = train$cell_id[fitting_rows], validation_cell_ids = train$cell_id[validation_rows])
}

if (train_models) {
  maxent_models <- list()
  prefixes <- c(`64` = "07_maxent_64", `13` = "08_maxent_13", `28` = "13_maxent_28")
  for (set in names(feature_lists)) {
    maxent_models[[set]] <- run_maxent(feature_lists[[set]], paste(set, "features"), prefixes[[set]])
  }
}

# 6. RUTA'S XGBOOST: ORIGINAL GRID AND FITTING FUNCTION
# Copied from Ruta's commit d7a0d2d; the separate source is no longer needed.
# Same grid, balanced sampling, learning rate and early stopping as her model.
# Our installed xgboost 1.7 uses 'watchlist'; set.seed controls R sampling.
parameter_grid <- expand.grid(
  max_depth = c(2, 4), min_child_weight = c(1, 5), gamma = c(0, 1),
  subsample = c(0.7, 0.9), colsample_bytree = 0.8)

fit_xgboost <- function(x, y, parameters, nrounds, validation = NULL) {
  set.seed(42)
  positive <- which(y == 1)
  background <- sample(which(y == 0), length(positive))
  fitting_rows <- c(positive, background)
  train_matrix <- xgboost::xgb.DMatrix(
    x[fitting_rows, , drop = FALSE], label = y[fitting_rows])
  evaluation <- list()
  if (!is.null(validation)) {
    evaluation$validation <- xgboost::xgb.DMatrix(validation$x, label = validation$y)
  }
  xgboost::xgb.train(
    params = c(list(objective = "binary:logistic", eval_metric = "auc",
                    eta = 0.05, nthread = 2), as.list(parameters)),
    data = train_matrix, nrounds = nrounds, watchlist = evaluation,
    early_stopping_rounds = if (is.null(validation)) NULL else 30, verbose = 0)
}
stopifnot(nrow(parameter_grid) == 16)

if (train_models) {
  xgb_models <- list()
  prefixes <- c(`64` = "14_xgboost_64", `13` = "15_xgboost_13", `28` = "16_xgboost_28")
  for (set in names(feature_lists)) {
    features <- feature_lists[[set]]
    # Trees do not need scaling. CORINE is expanded into dummy columns.
    x_train <- model.matrix(~ . - 1, train[features])
    x_test <- model.matrix(~ . - 1, test[features])
    stopifnot(identical(colnames(x_train), colnames(x_test)),
              all(is.finite(x_train)), all(is.finite(x_test)))
    x_fitting <- x_train[fitting_rows, , drop = FALSE]
    validation <- list(x = x_train[validation_rows, , drop = FALSE],
                       y = train$y[validation_rows])
    search <- parameter_grid
    search$Candidate <- seq_len(nrow(search))
    search$validation_auc <- NA_real_
    search$nrounds <- NA_integer_
    validation_predictions <- list()
    evaluation_logs <- list()

    for (i in seq_len(nrow(search))) {
      message("XGBoost ", set, " features: grid ", i, "/", nrow(search))
      parameters <- search[i, names(parameter_grid), drop = FALSE]
      model <- fit_xgboost(x_fitting, train$y[fitting_rows], parameters,
                           nrounds = 1500, validation = validation)
      log <- model$evaluation_log
      if (is.null(log)) log <- attr(model, "evaluation_log")
      stopifnot(!is.null(log), "validation_auc" %in% names(log))
      best_round <- which.max(log$validation_auc)
      # Predict with the best iteration, not the extra patience iterations.
      p <- as.numeric(predict(model, validation$x,
                              iterationrange = c(1, best_round+1)))
      measured_auc <- as.numeric(auc(roc(validation$y, p,
        levels = c(0,1), direction = "<", quiet = TRUE)))
      stopifnot(length(p) == length(validation_rows), all(is.finite(p)),
                abs(measured_auc-log$validation_auc[best_round]) < 1e-6)
      search$validation_auc[i] <- log$validation_auc[best_round]
      search$nrounds[i] <- best_round
      validation_predictions[[i]] <- p
      evaluation_logs[[i]] <- log
    }

    # Same tie rule as Ruta: shallower trees, larger child weight, larger gamma.
    search <- search[order(-search$validation_auc, search$max_depth,
                           -search$min_child_weight, -search$gamma), ]
    best <- search[1, ]
    cat("\nBest validation parameters: XGBoost", set, "features\n")
    print(best, row.names = FALSE)

    # 3. Refit Ruta's model on all train at the selected number of rounds.
    # Her fitting function keeps every presence and samples equal background counts.
    parameters <- best[names(parameter_grid)]
    model <- fit_xgboost(x_train, train$y, parameters, nrounds = best$nrounds)
    p <- as.numeric(predict(model, x_test))
    scores <- evaluate_model(test$y, p, paste0("XGBoost: ", set, " features"),
      prefixes[[set]], test, features,
      validation_y = validation$y,
      validation_p = validation_predictions[[best$Candidate]],
      tuning = list(grid = search, best = best, evaluation_logs = evaluation_logs,
        eta = 0.05, max_rounds = 1500, patience = 30, nthread = 2,
        ruta_commit = "d7a0d2dc98b21d16fc8f0d1549e9042f867000f1",
        ruta_source_md5 = "57d373f17568149e6780925a19105e03",
        xgboost_version = as.character(packageVersion("xgboost")),
        encoded_columns = colnames(x_train)))
    xgb_models[[set]] <- list(model = model, scores = scores, best = best, grid = search)
  }
}

# 7. COMMON COMPARISONS AND SEPARATE FIGURES FOR EACH OBSERVED WINNER
if (!file.exists("data/processed/model_results.rds")) {
  stop("No saved results. Set train_models <- TRUE at the top and run again.")
}
# 8. ALL GENERAL AND INDIVIDUAL REPORT FIGURES
# Figures are saved directly to plots/. No HTML reports are generated.
keys <- c("03_logistic_64", "04_logistic_13", "11_logistic_28",
          "05_random_forest_64", "06_random_forest_13", "12_random_forest_28",
          "07_maxent_64", "08_maxent_13", "13_maxent_28",
          "14_xgboost_64", "15_xgboost_13", "16_xgboost_28")
cache <- readRDS("data/processed/model_results.rds")[keys]
signature <- unname(tools::md5sum("data/processed/model_table.csv"))
comparison <- NULL
for (entry in cache) {
  stopifnot(!is.null(entry$threshold_scores), nrow(entry$threshold_scores) == 2,
    identical(entry$data_md5, signature), identical(entry$test_extent, test_extent),
    identical(entry$cell_id, cache[[1]]$cell_id), identical(entry$y, cache[[1]]$y),
    identical(entry$validation_cell_ids, cache[[1]]$validation_cell_ids),
    identical(entry$features, feature_lists[[as.character(length(entry$features))]]))
  comparison <- rbind(comparison, entry$threshold_scores)
}
rownames(comparison) <- NULL
model_order <- unique(comparison$Model)
comparison$Algorithm <- sub(":.*", "", comparison$Model)
comparison$Features <- sub(".*: ", "", comparison$Model)
fixed <- comparison[comparison$Policy == "Fixed 0.5", ]
tuned <- comparison[comparison$Policy == "Validation TSS", ]
print(comparison[c("Model","Policy","Threshold","ROC_AUC","AP","Recall","F1","TSS")], row.names = FALSE, digits = 4)
dir.create("plots", showWarnings = FALSE)
blue <- "#6DCDF4"
purple <- "#78003F"
theme_set(theme_minimal(base_size = 12) + theme(text = element_text(colour = "#253333"),
  plot.title = element_text(face = "bold", hjust = .5), panel.grid.minor = element_blank(),
  legend.position = "bottom"))

# Shared overview of the same training cells and geographic test rectangle.
extent_km <- test_extent/1000
split_plot <- ggplot(data,aes(x_m/1000,y_m/1000)) +
  geom_point(colour = "#C8CFCE",size = .3) +
  geom_point(data = test,colour = purple,size = .4) +
  annotate("rect",xmin = extent_km["xmin"],xmax = extent_km["xmax"],
    ymin = extent_km["ymin"],ymax = extent_km["ymax"],fill = NA,colour = "#253333") +
  coord_equal() + labs(title = "Training sample and test area",
    x = "Easting (km, LKS-94)",y = "Northing (km, LKS-94)")
ggsave("plots/02_train_test_area.png",split_plot,width = 8,height = 7,dpi = 300,bg = "white")

# One plotting recipe: same model order, colours, labels and axes for both policies.
draw_scores <- function(rows, metrics, title, filename, columns, height) {
  values <- NULL
  for (metric in metrics) {
    winner <- rows[[metric]] == max(rows[[metric]], na.rm = TRUE)
    values <- rbind(values, data.frame(Model = rows$Model, Metric = metric,
      Score = rows[[metric]], Winner = winner))
  }
  values$Model <- factor(values$Model, levels = rev(model_order))
  values$Metric <- factor(values$Metric, levels = metrics,
    labels = c(ROC_AUC = "ROC-AUC", AP = "Average precision", Precision = "Precision",
      Recall = "Recall", Specificity = "Specificity", F1 = "F1", TSS = "TSS")[metrics])
  chart <- ggplot(values, aes(Score, Model)) +
    geom_segment(aes(x = 0, xend = Score, yend = Model), colour = "#B7BDBD") +
    geom_point(aes(colour = Winner), size = 2.8) +
    geom_text(aes(label = paste0(sprintf("%.3f", Score), ifelse(Winner," *",""))), hjust = -.2, size = 3.4) +
    scale_colour_manual(values = c("FALSE" = blue, "TRUE" = purple),
      labels = c("Other models", "Highest observed score *"), name = NULL) +
    scale_x_continuous(limits = c(-0.15,1.18), breaks = seq(0,1,.2)) +
    facet_wrap(~Metric, ncol = columns) + labs(title = title, x = "Test score", y = NULL)
  ggsave(file.path("plots",filename), chart, width = 13, height = height, dpi = 300, bg = "white")
}
# Ranking metrics appear once: changing the threshold cannot change AUC or AP.
draw_scores(fixed, c("ROC_AUC","AP"), "Model comparison: ranking",
            "03_final_ranking.png", 2, 8)
draw_scores(fixed, c("Precision","Recall","Specificity","F1","TSS"),
            "Model comparison: fixed threshold 0.5", "04_final_fixed_threshold.png", 2, 16)
draw_scores(tuned, c("Precision","Recall","Specificity","F1","TSS"),
            "Model comparison: validation-selected thresholds", "05_final_tuned_threshold.png", 2, 16)

# The price of threshold tuning: paired points for every model and metric.
effect <- NULL
for (metric in c("Recall","Precision","Specificity","F1","TSS")) {
  effect <- rbind(effect, data.frame(Model = fixed$Model, Metric = metric,
    Before = fixed[[metric]], After = tuned[[metric]], Delta = tuned[[metric]]-fixed[[metric]]))
}
effect$Model <- factor(effect$Model, levels = rev(model_order))
effect$Metric <- factor(effect$Metric, levels = c("Recall","Precision","Specificity","F1","TSS"))
chart <- ggplot(effect, aes(y = Model)) +
  geom_segment(aes(x = Before, xend = After, yend = Model), colour = "#B7BDBD") +
  geom_point(aes(x = Before, colour = "Fixed 0.5"), size = 2.5) +
  geom_point(aes(x = After, colour = "Validation TSS"), size = 2.5) +
  geom_text(aes(x = pmax(Before,After), label = sprintf("%+.3f",Delta)), hjust = -.2, size = 3.2) +
  scale_colour_manual(values = c("Fixed 0.5" = blue, "Validation TSS" = purple), name = NULL) +
  scale_x_continuous(limits = c(-.15,1.25), breaks = seq(0,1,.2)) +
  facet_wrap(~Metric, ncol = 2) + labs(title = "Threshold tuning: gains and costs", x = "Test score", y = NULL)
ggsave("plots/06_final_threshold_cost.png", chart, width = 13, height = 16, dpi = 300, bg = "white")

# ROC/PR curves without classification-threshold markers.
curves <- NULL
for (entry in cache) {
  algorithm <- sub(":.*", "", entry$scores$Model)
  features <- sub(".*: ", "", entry$scores$Model)
  r <- roc(entry$y, entry$probability, levels = c(0,1), direction = "<", quiet = TRUE)
  order_rows <- order(entry$probability, decreasing = TRUE)
  ends <- c(which(diff(entry$probability[order_rows]) != 0), length(order_rows))
  tp <- cumsum(entry$y[order_rows])[ends]
  curves <- rbind(curves,
    data.frame(Algorithm = algorithm, Features = features, Curve = "ROC", X = rev(1-r$specificities), Y = rev(r$sensitivities)),
    data.frame(Algorithm = algorithm, Features = features, Curve = "Precision-recall", X = c(0,tp/sum(entry$y)), Y = c(1,tp/ends)))
}
curves$Curve <- factor(curves$Curve, levels = c("ROC","Precision-recall"))
feature_colours <- c("64 features" = "#3086A3", "13 features" = "#A4AFAF", "28 features" = purple)
curves$Algorithm <- factor(curves$Algorithm, levels = c("Logistic","Random Forest","MaxEnt","XGBoost"))
curves$Features <- factor(curves$Features, levels = names(feature_colours))
curves$Winner <- FALSE
for (algorithm in levels(curves$Algorithm)) {
  rows <- fixed[fixed$Algorithm == algorithm, ]
  best_auc <- rows$Features[rows$ROC_AUC == max(rows$ROC_AUC)]
  best_ap <- rows$Features[rows$AP == max(rows$AP)]
  curves$Winner[curves$Algorithm == algorithm & curves$Curve == "ROC" & curves$Features %in% best_auc] <- TRUE
  curves$Winner[curves$Algorithm == algorithm & curves$Curve == "Precision-recall" & curves$Features %in% best_ap] <- TRUE
}
chart <- ggplot(curves, aes(X,Y,colour = Features)) +
  geom_path(data = curves[curves$Curve == "ROC", ], aes(linewidth = Winner)) +
  geom_step(data = curves[curves$Curve == "Precision-recall", ], aes(linewidth = Winner), direction = "vh") +
  scale_linewidth_manual(values = c("FALSE"=.6,"TRUE"=1.1),guide="none") +
  scale_colour_manual(values = feature_colours) +
  coord_cartesian(xlim = c(0,1), ylim = c(0,1)) + facet_grid(Curve~Algorithm) +
  labs(title = "ROC and precision-recall curves", x = "False positive rate / Recall",
       y = "Sensitivity / Precision", colour = NULL)
ggsave("plots/07_final_curves.png", chart, width = 16, height = 8, dpi = 300, bg = "white")

# Identical six-panel test maps for every algorithm: three sets x two thresholds.
raw <- read.csv("data/processed/model_table.csv")
test_data <- raw[match(cache[[1]]$cell_id, raw$cell_id), ]
map_files <- c("Logistic"="08_final_logistic_test.png", "Random Forest"="09_final_forest_test.png", "MaxEnt"="10_final_maxent_test.png", "XGBoost"="12_final_xgboost_test.png")
for (algorithm in names(map_files)) {
  maps <- NULL
  for (entry in cache) {
    if (sub(":.*", "", entry$scores$Model) != algorithm) next
    for (i in 1:2) {
      row <- entry$threshold_scores[i, ]
      positive <- entry$probability >= row$Threshold
      outcome <- ifelse(entry$y == 1, ifelse(positive,"TP: presence found","FN: presence missed"),
        ifelse(positive,"FP: background flagged","TN: background correct"))
      panel <- paste0(sub(".*: ","",row$Model), " | ", row$Policy,
        "\nt = ",sprintf("%.3f",row$Threshold), " | TP ",row$TP," | FP ",row$FP)
      maps <- rbind(maps, data.frame(test_data[c("x_m","y_m")], Outcome = outcome, Panel = panel))
    }
  }
  maps$Panel <- factor(maps$Panel, levels = unique(maps$Panel))
  chart <- ggplot(maps, aes(x_m/1000,y_m/1000,colour = Outcome)) +
    geom_point(shape = 15, size = .6) + facet_wrap(~Panel, ncol = 2) +
    scale_colour_manual(values = c("TP: presence found"=purple,"FN: presence missed"="#E69F00",
      "FP: background flagged"="#CC503E","TN: background correct"=blue)) +
    coord_equal(xlim = test_extent[c("xmin","xmax")]/1000, ylim = test_extent[c("ymin","ymax")]/1000) +
    labs(title = paste0(algorithm, ": test predictions"), x = "Easting (km, LKS-94)",
      y = "Northing (km, LKS-94)", colour = NULL) +
    guides(colour = guide_legend(nrow = 2, override.aes = list(size = 3)))
  ggsave(file.path("plots",map_files[[algorithm]]), chart, width = 11, height = 13, dpi = 300, bg = "white")
}
threshold_curves <- NULL
for (entry in cache) {
  grid <- entry$threshold_curve
  grid$Model <- entry$scores$Model
  grid$Selected <- entry$selected_threshold
  threshold_curves <- rbind(threshold_curves, grid)
}
threshold_curves$Model <- factor(threshold_curves$Model, levels = model_order)
selected <- unique(threshold_curves[c("Model","Selected")])
chart <- ggplot(threshold_curves, aes(Threshold,TSS)) + geom_line(colour = purple) +
  geom_vline(aes(xintercept = .5, colour = "Fixed 0.5"), linetype = 2) +
  geom_vline(data = selected, aes(xintercept = Selected, colour = "Validation TSS"), linetype = 3) +
  scale_colour_manual(values = c("Fixed 0.5"="#A4AFAF", "Validation TSS"="#3086A3"),name=NULL) +
  facet_wrap(~Model,ncol = 3) + labs(title = "Threshold selection on validation data", y = "Validation TSS")
ggsave("plots/11_final_validation_thresholds.png", chart, width = 12, height = 12, dpi = 300, bg = "white")

# Separate examples requested for the best OBSERVED TEST AUC of each algorithm.
# This selects which existing results to display; no model or cutoff is retuned.
best_examples <- NULL
slugs <- c("Logistic"="logistic", "Random Forest"="forest", "MaxEnt"="maxent", "XGBoost"="xgboost")
for (algorithm in names(slugs)) {
  candidates <- fixed[fixed$Algorithm == algorithm, ]
  winner <- candidates[which.max(candidates$ROC_AUC), ]
  entry <- cache[[match(winner$Model, model_order)]]
  val_auc <- as.numeric(auc(roc(entry$validation_y, entry$validation_probability,
    levels = c(0,1), direction = "<", quiet = TRUE)))
  best_examples <- rbind(best_examples, data.frame(Model = winner$Model,
    Validation_AUC = val_auc, Test_AUC = winner$ROC_AUC, AP = winner$AP))

  # Two ranking panels for this one fitted model: curves and AUC/AP labels only.
  one_curve <- curves[curves$Algorithm == algorithm & curves$Features == winner$Features, ]
  labels <- data.frame(Curve = factor(c("ROC","Precision-recall"), levels = levels(curves$Curve)),
    Label = c(sprintf("AUC = %.3f",winner$ROC_AUC),sprintf("AP = %.3f",winner$AP)))
  chart <- ggplot(one_curve,aes(X,Y)) +
    geom_path(data = one_curve[one_curve$Curve == "ROC", ],colour = purple,linewidth = 1) +
    geom_step(data = one_curve[one_curve$Curve == "Precision-recall", ],direction = "vh",colour = purple,linewidth = 1) +
    geom_text(data = labels,aes(label = Label),x = .05,y = .96,hjust = 0,vjust = 1,
      inherit.aes = FALSE,fontface = "bold",size = 4.2) +
    facet_wrap(~Curve,ncol = 2) + coord_equal(xlim = c(0,1),ylim = c(0,1)) +
    labs(title = winner$Model,x = "False positive rate / Recall",y = "Sensitivity / Precision")
  curve_file <- paste0("13_best_",slugs[[algorithm]],"_01_curves.png")
  ggsave(file.path("plots",curve_file),chart,width = 10,height = 6,dpi = 300,bg = "white")

  # Observed labels, fixed-cutoff predictions, and tuned-cutoff predictions.
  observed <- test_data[c("x_m","y_m")]
  observed$Class <- factor(entry$y,levels = c(0,1),labels = c("Background","Presence"))
  observed_plot <- ggplot(observed,aes(x_m/1000,y_m/1000,colour = Class)) +
    geom_point(shape = 15,size = .8) +
    scale_colour_manual(values = c("Background"=blue,"Presence"=purple)) +
    coord_equal(xlim = test_extent[c("xmin","xmax")]/1000,ylim = test_extent[c("ymin","ymax")]/1000) +
    labs(title = "Observed test sample",x = "Easting (km, LKS-94)",y = "Northing (km, LKS-94)",colour = NULL) +
    guides(colour = guide_legend(nrow = 2,override.aes = list(size = 3)))
  panels <- list(observed_plot)
  for (i in 1:2) {
    row <- entry$threshold_scores[i, ]
    positive <- entry$probability >= row$Threshold
    outcome <- ifelse(entry$y == 1,ifelse(positive,"TP: presence found","FN: presence missed"),
      ifelse(positive,"FP: background flagged","TN: background correct"))
    map <- data.frame(test_data[c("x_m","y_m")],Outcome = outcome)
    panel_title <- paste0(if (i == 1) "Fixed: t = " else "Tuned: t = ",sprintf("%.3f",row$Threshold))
    panels[[i+1]] <- ggplot(map,aes(x_m/1000,y_m/1000,colour = Outcome)) +
      geom_point(shape = 15,size = .8) +
      scale_colour_manual(values = c("TP: presence found"=purple,"FN: presence missed"="#E69F00",
        "FP: background flagged"="#CC503E","TN: background correct"=blue)) +
      coord_equal(xlim = test_extent[c("xmin","xmax")]/1000,ylim = test_extent[c("ymin","ymax")]/1000) +
      labs(title = panel_title,x = "Easting (km, LKS-94)",y = "Northing (km, LKS-94)",colour = NULL) +
      guides(colour = guide_legend(nrow = 2,override.aes = list(size = 3)))
  }
  map_file <- paste0("13_best_",slugs[[algorithm]],"_02_test.png")
  for (i in 1:3) panels[[i]] <- panels[[i]] + theme(legend.text = element_text(size = 9))
  map_plot <- patchwork::wrap_plots(panels,nrow = 1) +
    patchwork::plot_annotation(title = winner$Model,
      theme = theme(plot.title = element_text(face = "bold",hjust = .5,colour = "#253333")))
  ggsave(file.path("plots",map_file),map_plot,width = 14,height = 6.5,dpi = 300,bg = "white")
}
print(best_examples,row.names = FALSE,digits = 4)

# 9. NATIVE IMPORTANCE FOR THE DISPLAYED RANDOM FOREST AND XGBOOST
# RF: native Gini decrease. XGBoost: native split Gain, summed over CORINE classes.
# These explain the displayed choices; they are not a new selection step.
# Different importance methods have different scales. Correlated variables may
# share importance; Gini/Gain can favour variables with many possible splits.
for (algorithm in c("Random Forest", "XGBoost")) {
  winner <- best_examples$Model[startsWith(best_examples$Model, paste0(algorithm, ":"))]
  index <- match(winner, model_order)
  entry <- cache[[index]]
  features <- entry$features
  parameters <- entry$tuning$best
  settings <- list(version = 1, algorithm = algorithm, features = features,
    parameters = parameters, data_md5 = signature,
    seed = 42,
    fitting_code = paste(deparse(body(switch(algorithm,
      "Random Forest" = fit_forest, "XGBoost" = fit_xgboost))), collapse = "\n"))

  # Store only small importance tables in the existing results cache.
  # Changing data, parameters or the fitting code forces recalculation.
  if (!identical(entry$importance$settings, settings)) {
    message("Calculating importance: ", winner)
    importance <- data.frame(Feature = features, Importance = 0)
    if (algorithm == "Random Forest") {
      model <- fit_forest(seq_len(nrow(train)), features, parameters)
      p <- predict(model, test[features], type = "prob")[, "presence"]
      stopifnot(max(abs(p-entry$probability)) < 1e-10)
      native <- randomForest::importance(model, type = 2)
      importance$Importance <- native[features, "MeanDecreaseGini"]
      method <- "Mean decrease in Gini impurity (training trees)"
    }
    if (algorithm == "XGBoost") {
      x_train <- model.matrix(~ . - 1, train[features])
      model <- fit_xgboost(x_train, train$y, parameters[names(parameter_grid)],
                           nrounds = parameters$nrounds)
      p <- as.numeric(predict(model, model.matrix(~ . - 1, test[features])))
      stopifnot(max(abs(p-entry$probability)) < 1e-10)
      native <- xgboost::xgb.importance(model = model)
      # All dummy columns describe ONE land-cover variable, not separate inputs.
      native$Feature[startsWith(native$Feature, "land_cover_clc")] <- "land_cover_clc"
      native <- aggregate(Gain ~ Feature, data = native, FUN = sum)
      positions <- match(importance$Feature, native$Feature)
      importance$Importance <- ifelse(is.na(positions), 0, 100*native$Gain[positions])
      stopifnot(abs(sum(importance$Importance)-100) < 1e-6)
      method <- "Share of total split Gain (%)"
    }
    stopifnot(all(is.finite(importance$Importance)))
    entry$importance <- list(settings = settings, method = method, values = importance)
    cache[[index]] <- entry
    saved_results <- readRDS("data/processed/model_results.rds")
    saved_results[[keys[index]]]$importance <- entry$importance
    saveRDS(saved_results, "data/processed/model_results.rds")
  }

  # Show the top 12, preserving the complete table in the existing RDS cache.
  importance <- entry$importance$values
  importance <- head(importance[order(-importance$Importance), ], 12)
  importance$Label <- gsub("_", " ", importance$Feature, fixed = TRUE)
  importance$Label <- factor(importance$Label, levels = rev(importance$Label))
  chart <- ggplot(importance, aes(Label, Importance)) +
    geom_hline(yintercept = 0, colour = "#AAAAAA") +
    geom_col(fill = purple, width = .7) +
    coord_flip() + labs(title = paste(winner, "- important predictors"),
                        x = NULL, y = entry$importance$method)
  ggsave(paste0("plots/14_importance_", slugs[[algorithm]], ".png"), chart,
         width = 10, height = 7, dpi = 300, bg = "white")
  cat("\n", winner, "\n", entry$importance$method, "\n")
  print(importance[c("Feature", "Importance")], row.names = FALSE, digits = 4)
}

# 10. FINAL SURVEY MAPS: ONE SEPARATE MAXENT REFIT ON THE WHOLE OLD SAMPLE
# Nothing below changes the experiments, splits, cutoffs or model_results.rds.
# This model is for mapping only. Its old test cells now join training, so the
# earlier test metrics do NOT independently evaluate this all-data refit.
local({
  map_training <- read.csv("data/processed/model_table.csv")
  map_features <- readLines("data/processed/predictor_columns.txt")
  map_csv_md5 <- unname(tools::md5sum("data/processed/model_table.csv"))
  stopifnot(map_csv_md5 == "27b6b6a6b8e6f98f0eddcd292797d6f8",
            nrow(map_training) == 11256, length(map_features) == 64)
  map_reference <- readRDS("data/processed/model_results.rds")[["07_maxent_64"]]
  map_parameters <- map_reference$tuning$best
  stopifnot(identical(map_features, map_reference$features))

  # Compact copy of the EXISTING national grid: coordinates and inputs, no labels.
  # Never download fresh observations or append rows to the old model table.
  map_grid_file <- "data/processed/prediction_grid.rds"
  map_grid <- readRDS(map_grid_file)
  map_match <- match(map_training$cell_id, map_grid$cell_id)
  stopifnot(!anyDuplicated(map_grid$cell_id), !anyNA(map_match),
    all(map_training$x_m == map_grid$x_m[map_match]),
    all(map_training$y_m == map_grid$y_m[map_match]),
    isTRUE(all.equal(map_training[map_features], map_grid[map_match, map_features],
                     check.attributes = FALSE)))
  map_training$land_cover_clc <- factor(map_training$land_cover_clc)
  map_grid$land_cover_clc <- factor(map_grid$land_cover_clc,
                                    levels = levels(map_training$land_cover_clc))
  map_used <- map_grid$cell_id %in% map_training$cell_id
  # Missing inputs and unseen CORINE categories cannot receive a valid score.
  map_usable <- complete.cases(map_grid[map_features])
  map_rows <- which(map_usable)
  map_new_rows <- which(!map_used & map_usable)

  # A separate LOCAL cache avoids repeating this refit on every plot redraw.
  # It is ignored by Git and never replaces the experimental results cache.
  map_cache_file <- "data/processed/lithuania_suitability.rds"
  map_settings <- list(version = 2, data_md5 = map_csv_md5,
    grid_md5 = unname(tools::md5sum(map_grid_file)), features = map_features,
    parameters = map_parameters, maxnet_version = as.character(packageVersion("maxnet")))
  map_saved <- if (file.exists(map_cache_file)) readRDS(map_cache_file) else NULL
  if (!identical(map_saved$settings, map_settings)) {
    message("Survey map: refitting MaxEnt on all 11,256 old sample cells.")
    map_x <- map_training[map_features]
    map_y <- map_training$y
    # Same presence/background handling and hinge correction as fit_maxent().
    map_background <- map_x[map_y == 0, , drop = FALSE]
    map_presence <- map_x[map_y == 1, , drop = FALSE]
    map_duplicate <- duplicated(rbind(map_background, map_presence))
    map_additions <- map_presence[!tail(map_duplicate, nrow(map_presence)), , drop = FALSE]
    map_x <- rbind(map_x, map_additions)
    map_y <- c(map_y, rep(0, nrow(map_additions)))
    hinge <- function(x) {
      basis <- maxnet::hinge(x, nknots = map_parameters$knots)
      basis[, !duplicated(colnames(basis)), drop = FALSE]
    }
    map_formula <- maxnet::maxnet.formula(map_y, map_x, classes = map_parameters$classes)
    environment(map_formula) <- environment()
    map_model <- maxnet::maxnet(map_y, map_x, f = map_formula,
      regmult = map_parameters$regmult, addsamplestobackground = FALSE, maxit = 1000000)

    # Small batches keep national-grid prediction within a modest memory budget.
    map_score <- rep(NA_real_, nrow(map_grid))
    for (first in seq(1, length(map_rows), by = 2000)) {
      rows <- map_rows[first:min(first+1999, length(map_rows))]
      map_score[rows] <- as.numeric(predict(map_model, map_grid[rows, map_features],
                                           type = "logistic", clamp = TRUE))
    }
    stopifnot(all(is.finite(map_score[map_rows])),
              all(map_score[map_rows] >= 0 & map_score[map_rows] <= 1))
    map_saved <- list(settings = map_settings, cell_id = map_grid$cell_id,
      training_cell_ids = map_training$cell_id, score = map_score)
    saveRDS(map_saved, map_cache_file)
  }
  stopifnot(identical(map_saved$cell_id, map_grid$cell_id),
    identical(map_saved$training_cell_ids, map_training$cell_id),
    length(map_saved$score) == nrow(map_grid),
    all(is.finite(map_saved$score[map_rows])),
    all(is.na(map_saved$score[-map_rows])))
  map_grid$Suitability <- map_saved$score
  map_full <- map_grid[map_rows, c("x_m", "y_m", "Suitability")]
  map_new <- map_grid[map_new_rows, c("x_m", "y_m", "Suitability")]
  map_known <- map_grid[map_used, c("x_m", "y_m")]
  map_missing <- map_grid[!map_usable, c("x_m", "y_m")]

  # FIRST WIDE FIGURE: complete suitability beside the masked, unused-cell map.
  # Both panels use the SAME score scale and SAME all-data model.
  map_panels <- c("All usable cells", "Outside model sample")
  map_continuous <- rbind(
    transform(map_full, Panel = map_panels[1]),
    transform(map_new, Panel = map_panels[2]))
  map_missing_both <- rbind(
    transform(map_missing, Panel = map_panels[1]),
    transform(map_missing, Panel = map_panels[2]))
  map_known$Panel <- map_panels[2]
  map_continuous$Panel <- factor(map_continuous$Panel, levels = map_panels)
  map_missing_both$Panel <- factor(map_missing_both$Panel, levels = map_panels)
  map_known$Panel <- factor(map_known$Panel, levels = map_panels)
  map_theme <- theme_minimal(base_size = 12) +
    theme(text = element_text(colour = "#253333"),
      plot.title = element_text(face = "bold", hjust = .5),
      strip.text = element_text(face = "bold", size = 12),
      panel.grid = element_blank(), legend.position = "bottom", legend.box = "vertical")
  map_chart <- ggplot() +
    geom_tile(data = map_missing_both,
      aes(x_m/1000, y_m/1000, colour = "No prediction"),
      fill = "#F2F2F2", width = 1, height = 1, linewidth = .01) +
    geom_tile(data = map_continuous, aes(x_m/1000, y_m/1000, fill = Suitability),
              width = 1, height = 1) +
    geom_tile(data = map_known,
      aes(x_m/1000, y_m/1000, colour = "Model sample"),
      fill = "#9DA7A7", width = 1, height = 1, linewidth = .01) +
    scale_fill_gradientn(colours = c("#6DCDF4", "#F4F0EC", "#78003F"),
      limits = c(0,1), name = "Relative suitability",
      guide = guide_colourbar(order = 1, barwidth = grid::unit(6, "cm"))) +
    scale_colour_manual(name = NULL,
      values = c("Model sample" = "#9DA7A7", "No prediction" = "#F2F2F2"),
      breaks = c("Model sample", "No prediction"),
      guide = guide_legend(order = 2, nrow = 1,
        override.aes = list(fill = c("#9DA7A7", "#F2F2F2"), colour = "#777777"))) +
    facet_wrap(~Panel, nrow = 1) + coord_equal(expand = FALSE) +
    labs(title = "MaxEnt suitability across Lithuania",
         x = "Easting (km, LKS-94)", y = "Northing (km, LKS-94)") + map_theme
  # Preserve the original tiles, colours and masks; change only typography/export.
  # Larger text is designed for two maps across one page's text width.
  map_chart <- map_chart + theme(
    plot.title = element_text(size = 15),
    strip.text = element_text(size = 12),
    axis.title = element_text(size = 11), axis.text = element_text(size = 10),
    legend.title = element_text(size = 11), legend.text = element_text(size = 10))
  ggsave("plots/15_lithuania_survey_priorities.png", map_chart,
         width = 9, height = 5.3, dpi = 600, bg = "white")
  ggsave("plots/15_lithuania_survey_priorities.pdf", map_chart,
         device = grDevices::cairo_pdf, width = 9, height = 5.3, bg = "white")

  # SECOND WIDE FIGURE: two cutoffs applied to the SAME unused-cell scores.
  # Reuse the old validation-selected cutoff; never retune it on all-data labels.
  map_cutoffs <- c(0.5, map_reference$selected_threshold)
  map_labels <- c("Stricter: t = 0.500",
    paste0("More sensitive: t = ", sprintf("%.3f", map_cutoffs[2])))
  map_binary <- NULL
  map_counts <- NULL
  for (i in 1:2) {
    flagged <- map_grid$Suitability >= map_cutoffs[i]
    status <- ifelse(!map_usable, "No prediction",
      ifelse(map_used, "Model sample", ifelse(flagged, "Flagged for survey", "Below cutoff")))
    map_binary <- rbind(map_binary, data.frame(
      map_grid[c("x_m", "y_m")], Status = status, Panel = map_labels[i]))
    map_counts <- rbind(map_counts, data.frame(Cutoff = map_cutoffs[i],
      Flagged = sum(flagged[map_new_rows]), Eligible = length(map_new_rows)))
  }
  map_binary$Panel <- factor(map_binary$Panel, levels = map_labels)
  map_colours <- c("Flagged for survey" = "#78003F", "Below cutoff" = "#6DCDF4",
                   "Model sample" = "#9DA7A7", "No prediction" = "#F2F2F2")
  map_binary$Status <- factor(map_binary$Status, levels = names(map_colours))
  map_threshold_chart <- ggplot(map_binary, aes(x_m/1000, y_m/1000, fill = Status)) +
    geom_tile(width = 1, height = 1) +
    scale_fill_manual(values = map_colours, name = NULL, drop = FALSE) +
    facet_wrap(~Panel, nrow = 1) + coord_equal(expand = FALSE) +
    labs(title = "Survey priorities at two classification cutoffs",
         x = "Easting (km, LKS-94)", y = "Northing (km, LKS-94)") + map_theme
  ggsave("plots/16_lithuania_threshold_comparison.png", map_threshold_chart,
         width = 16, height = 8, dpi = 300, bg = "white")
  cat("\nSurvey maps: model sample =", sum(map_used),
      "; unused scored cells =", length(map_new_rows),
      "; no prediction =", sum(!map_usable), "\n")
  print(map_counts, row.names = FALSE, digits = 4)
})
