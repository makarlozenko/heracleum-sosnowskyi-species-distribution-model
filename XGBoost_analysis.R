library(xgboost)
library(pROC)
library(ggplot2)

source("Modeling_setup.R")
source("Model_evaluation.R")

all_features <- readLines("data/processed/predictor_columns.txt")
data$land_cover_clc <- factor(data$land_cover_clc)
train <- data[data$sample == "train", ]
test <- data[data$sample == "test", ]
stopifnot(length(all_features) == 64, length(selected_features) == 13)
stopifnot(!length(intersect(train$cell_id, test$cell_id)))

# Share the same stratified fitting/validation rows as Random_forest.R and Maxent.R.
set.seed(42)
validation_rows <- unlist(lapply(split(seq_len(nrow(train)), train$y), function(rows) {
  sample(rows, floor(length(rows) * 0.2))
}))
fitting_rows <- setdiff(seq_len(nrow(train)), validation_rows)

# encode the categorical CORINE predictor as dummy columns.
make_matrix <- function(rows, features) {
  as.matrix(stats::model.matrix(~ . - 1, data = train[rows, features, drop = FALSE]))
}

# Tune a compact 16-setting grid on validation AUC only.
parameter_grid <- expand.grid(
  max_depth = c(2, 4),
  min_child_weight = c(1, 5),
  gamma = c(0, 1),
  subsample = c(0.7, 0.9),
  colsample_bytree = 0.8
)

fit_xgboost <- function(x, y, parameters, nrounds, validation = NULL) {
  set.seed(42)
  positive <- which(y == 1)
  background <- which(y == 0)
  background <- sample(background, length(positive))
  fitting_rows <- c(positive, background)

  train_matrix <- xgboost::xgb.DMatrix(
    x[fitting_rows, , drop = FALSE],
    label = y[fitting_rows]
  )
  evaluation <- list()
  if (!is.null(validation)) {
    evaluation$validation <- xgboost::xgb.DMatrix(
      validation$x,
      label = validation$y
    )
  }

  model <- xgboost::xgb.train(
    params = c(
      list(
        objective = "binary:logistic",
        eval_metric = "auc",
        eta = 0.05,
        seed = 42
      ),
      as.list(parameters)
    ),
    data = train_matrix,
    nrounds = nrounds,
    evals = evaluation,
    early_stopping_rounds = if (is.null(validation)) NULL else 30,
    verbose = 0
  )
  model
}

run_xgboost <- function(features, name, file_prefix) {
  x_train <- make_matrix(seq_len(nrow(train)), features)
  x_test <- as.matrix(stats::model.matrix(
    ~ . - 1,
    data = test[features]
  ))
  # Keep the same encoded columns when a test fold lacks a CORINE class.
  missing_columns <- setdiff(colnames(x_train), colnames(x_test))
  if (length(missing_columns)) {
    x_test <- cbind(
      x_test,
      matrix(0, nrow(x_test), length(missing_columns),
             dimnames = list(NULL, missing_columns))
    )
  }
  x_test <- x_test[, colnames(x_train), drop = FALSE]

  x_validation <- x_train[validation_rows, , drop = FALSE]
  y_train <- as.integer(train$y == 1)
  validation <- list(
    x = x_validation,
    y = y_train[validation_rows]
  )

  search <- parameter_grid
  search$validation_auc <- NA_real_
  search$nrounds <- NA_integer_
  for (i in seq_len(nrow(search))) {
    message(name, ": validation fit ", i, "/", nrow(search))
    parameters <- search[i, names(parameter_grid), drop = FALSE]
    model <- fit_xgboost(
      x = x_train[fitting_rows, , drop = FALSE],
      y = y_train[fitting_rows],
      parameters = parameters,
      nrounds = 1500,
      validation = validation
    )
    evaluation_log <- attr(model, "evaluation_log")
    best_round <- which.max(evaluation_log$validation_auc)
    search$validation_auc[i] <- evaluation_log$validation_auc[best_round]
    search$nrounds[i] <- best_round
  }

  # Break AUC ties in favour of shallower, more regularized trees.
  search <- search[order(
    -search$validation_auc,
    search$max_depth,
    -search$min_child_weight,
    -search$gamma
  ), ]
  best <- search[1, ]
  cat("\nBest validation parameters:", name, "\n")
  print(best, row.names = FALSE)

  # Refit on all training cells, then assess the fixed geographic test area once.
  model <- fit_xgboost(
    x = x_train,
    y = y_train,
    parameters = best[names(parameter_grid)],
    nrounds = best$nrounds
  )
  probability <- predict(model, x_test)
  scores <- evaluate_model(
    test$y,
    probability,
    paste("XGBoost:", name),
    file_prefix,
    test
  )

  list(
    model = model,
    scores = scores,
    grid = search,
    best = best,
    probability = probability,
    features = features,
    train_cell_ids = train$cell_id,
    test_cell_ids = test$cell_id,
    fitting_cell_ids = train$cell_id[fitting_rows],
    validation_cell_ids = train$cell_id[validation_rows]
  )
}

xgb_64 <- run_xgboost(all_features, "64 features", "09_xgboost_64")
xgb_13 <- run_xgboost(selected_features, "13 features", "10_xgboost_13")
xgb_results <- rbind(xgb_64$scores, xgb_13$scores)
print(xgb_results, row.names = FALSE, digits = 4)
cat("\nParameter selection: validation AUC only. Test threshold: 0.5.\n")

# Explain the selected 13-feature model with XGBoost's split-gain importance.
importance <- xgboost::xgb.importance(model = xgb_13$model)
importance_plot <- ggplot(
  importance,
  aes(x = reorder(Feature, Gain), y = Gain)
) +
  geom_col(fill = "#78003F", width = 0.7) +
  coord_flip() +
  labs(
    title = "XGBoost variable importance (13 features)",
    x = NULL,
    y = "Relative gain"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid.major.y = element_blank()
  )
ggsave("plots/11_xgboost_13_importance.png", importance_plot,
       width = 8, height = 6, dpi = 300, bg = "white")

# Reuse the full-grid prediction workflow when available, otherwise build the grid in memory.
build_prediction_grid <- function() {
  library(sf)
  library(terra)
  library(foreign)

  crs_m <- 3346
  boundary <- st_transform(st_read("data/gadm41_LTU_0.json", quiet = TRUE), crs_m)
  template <- rast(ext(vect(boundary)), resolution = 1000, crs = paste0("EPSG:", crs_m))
  xy <- xyFromCell(template, seq_len(ncell(template)))
  centres <- st_as_sf(
    data.frame(cell_id = seq_len(nrow(xy)), x_m = xy[, 1], y_m = xy[, 2]),
    coords = c("x_m", "y_m"), crs = crs_m, remove = FALSE
  )
  centres <- centres[lengths(st_intersects(centres, boundary)) > 0, ]
  at_centres <- function(r) terra::extract(r, project(vect(centres), crs(r)), ID = FALSE)

  grid <- st_drop_geometry(centres)
  bioclim <- rast("data/LTU_wc2.1_30s_bio.tif")[[c(1, 4, 8, 12, 13, 15)]]
  names(bioclim) <- c(
    "bio1_temp_mean_c", "bio4_temp_sd_x100", "bio8_temp_wettest_quarter_c",
    "bio12_precip_annual_mm", "bio13_precip_wettest_month_mm", "bio15_precip_cv_pct"
  )
  grid <- cbind(grid, at_centres(bioclim))

  land_cover <- rast("data/U2018_CLC2018_V2020_20u1_LT.tif")
  land_legend <- read.dbf("data/U2018_CLC2018_V2020_20u1_LT.tif.vat.dbf", as.is = TRUE)
  land_cover <- ifel(land_cover >= 1 & land_cover <= 44, land_cover, NA)
  levels(land_cover) <- NULL
  coltab(land_cover) <- NULL
  groups <- classify(
    land_cover,
    cbind(land_legend$Value, as.integer(as.character(land_legend$CODE_18)) %/% 100)
  )
  group_names <- c("artificial", "agriculture", "forest_seminatural", "wetland", "water")
  for (i in seq_along(group_names)) {
    grid[[paste0("lc_fraction_", group_names[i])]] <-
      values(project(groups == i, template, method = "average"))[grid$cell_id, 1]
  }

  osm <- normalizePath("data/lithuania.gpkg", winslash = "/", mustWork = TRUE)
  if (.Platform$OS.type == "windows" && startsWith(osm, "\\\\wsl")) {
    local_osm <- tempfile(fileext = ".gpkg")
    if (!file.copy(osm, local_osm)) stop("Could not copy the OSM GeoPackage to a local temporary file.")
    on.exit(unlink(local_osm), add = TRUE)
    osm <- local_osm
  }
  read_osm <- function(query) st_transform(st_read(osm, query = query, quiet = TRUE), crs_m)
  roads <- read_osm(paste0(
    "SELECT fclass, geom FROM gis_osm_roads_free WHERE fclass NOT IN ",
    "('bridleway','cycleway','footway','path','pedestrian','steps')"
  ))
  waterways <- read_osm("SELECT fclass, geom FROM gis_osm_waterways_free")
  settlements <- read_osm(paste0(
    "SELECT fclass, geom FROM gis_osm_places_free WHERE fclass IN ",
    "('national_capital','city','town','village','hamlet','farm')"
  ))
  distance_to <- function(features) {
    nearest <- st_nearest_feature(centres, features)
    as.numeric(st_distance(centres, features[nearest, ], by_element = TRUE))
  }
  grid$distance_road_m <- distance_to(roads)
  grid$distance_waterway_m <- distance_to(waterways)
  grid$distance_settlement_m <- distance_to(settlements)
  grid[complete.cases(grid[selected_features]), , drop = FALSE]
}

grid_file <- "data/processed/grid_predictors.csv"
if (file.exists(grid_file)) {
  grid <- read.csv(grid_file)
  grid <- grid[grid$predictors_complete, ]
} else {
  message("grid_predictors.csv not found; building the grid from raw layers.")
  grid <- build_prediction_grid()
}
grid$suitability <- predict(
  xgb_13$model,
  as.matrix(grid[selected_features])
)
suitability_map <- ggplot(
  grid,
  aes(x = x_m / 1000, y = y_m / 1000, fill = suitability)
) +
  geom_tile() +
  scale_fill_viridis_c(name = "Habitat\nsuitability", limits = c(0, 1)) +
  coord_equal() +
  labs(
    title = expression(
      "Habitat suitability prediction of " ~ italic("Heracleum sosnowskyi") ~
        " using XGBoost"
    ),
    x = "Easting (km, LKS-94)",
    y = "Northing (km, LKS-94)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid = element_blank()
  )
ggsave("plots/12_xgboost_suitability_map.png", suitability_map,
       width = 8, height = 6, dpi = 300, bg = "white")
