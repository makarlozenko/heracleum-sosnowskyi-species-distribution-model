#install.packages("randomForest")
library(randomForest)
library(caret)
library(pROC)
library(ggplot2)


setup <-readRDS(file.path("data", "processed", "model_setup.rds"))
data <- setup$data
features <- setup$selected_features
data$y <- factor(data$y, levels = c(0,1), labels = c("background", "presence"))

### Spatial cross validation
train_rows <- lapply(1:5, function(k) which(data$fold != k))
fctrl <- trainControl(index = train_rows, classProbs = TRUE, summaryFunction = twoClassSummary, savePredictions = "final")

### Model training
n <- min(sapply(train_rows, function(r) sum(data$y[r] == "presence")))
tunegrid <- expand.grid(.mtry = c(2, 3, 5, 7))      ### mtry = how many predictors each tree compares at every split
set.seed(42)
RandomForestFit <- train(x = data[features],
                         y = data$y,
                         method = "rf",
                         metric = "ROC",
                         tuneGrid = tunegrid,
                         ntree = 1000,
                         sampsize = c(n, n),
                         trControl = fctrl)
RandomForestFit

### Predictions of the test folds
cv_pred <- RandomForestFit$pred
cm <- confusionMatrix(data = cv_pred$pred, reference = cv_pred$obs, positive = "presence")
cm
tss <- cm$byClass["Sensitivity"] + cm$byClass["Specificity"] - 1
tss

### ROC curve and AUC
rocCurve <- roc(response = cv_pred$obs, predictor = cv_pred$presence, levels = c("background", "presence"))
auc(rocCurve)
ci(rocCurve)
plot(rocCurve, legacy.axes = TRUE)

### AUC for each spatial fold
RandomForestFit$resample
mean(RandomForestFit$resample$ROC)
sd(RandomForestFit$resample$ROC)

### Random folds for compaison with spatial cross validation
train_rows_random <- lapply(1:5, function(k) which(data$fold_random != k))
fctrl_random <- trainControl(index = train_rows_random, classProbs = TRUE, summaryFunction = twoClassSummary)

set.seed(42)
RandomForestRandom <- train(x = data[features],
                         y = data$y,
                         method = "rf",
                         metric = "ROC",
                         tuneGrid = expand.grid(.mtry = RandomForestFit$bestTune$mtry),
                         ntree = 1000,
                         sampsize = c(n, n),
                         trControl = fctrl_random)

RandomForestRandom$resample
mean(RandomForestRandom$resample$ROC)
sd(RandomForestRandom$resample$ROC)

### Final model on all data
n_all <- sum(data$y == "presence")
set.seed(42)
rf_final <- randomForest(y ~ ., data = data[c("y", features)],
                         ntree = 1000, sampsize = c(n_all, n_all), importance = TRUE,
                         mtry = RandomForestFit$bestTune$mtry)  
imp <- importance(rf_final, type = 1)
round(sort(imp[, 1], decreasing = TRUE), 1)


### Variable importance diagram
labels <- c(lc_fraction_artificial = "Artificial surfaces",
            bio1_temp_mean_c = "Annual mean temperature",
            bio15_precip_cv_pct = "Precipitation seasonality",
            lc_fraction_agriculture = "Agricultural areas",
            bio13_precip_wettest_month_mm = "Precipitation of wettest month",
            bio4_temp_sd_x100 = "Temperature seasonality",
            bio12_precip_annual_mm = "Annual precipitation",
            bio8_temp_wettest_quarter_c = "Mean temp. of wettest quarter",
            distance_settlement_m = "Distance to settlements",
            lc_fraction_water = "Water bodies",
            distance_road_m = "Distance to roads",
            distance_waterway_m = "Distance to waterways",
            lc_fraction_wetland = "Wetlands")

imp <- sort(imp)
y <- seq_along(imp)

par(mar = c(3.2, 12, 0.5, 2), mgp = c(2, 0.6, 0), tcl = -.2, family = "sans", las = 1,
    fg = "#253333", col.axis = "#253333", col.lab = "#253333",
    ps = 9, oma = c(0, 0, 2.2, 0))
plot(imp, y, type = "n", xlim = c(0, 90), ylim = c(.5, length(imp) + .5), yaxt = "n",
     xlab = "Mean decrease in accuracy", ylab = "", bty = "n", cex.axis = .9, cex.lab = .95)
abline(v = seq(0, 80, 20), col = "#ECECEC", lwd = .6)
segments(0, y, imp, y, col = "#B7BDBD", lwd = 1.2)
points(imp, y, pch = 19, col = "#78003F", cex = .85)
axis(2, at = y, labels = labels[names(imp)], tick = FALSE, cex.axis = .85)
text(imp, y, labels = sprintf("%.1f", imp), pos = 4, offset = .55, cex = .75, col = "#333333")
mtext("Random Forest variable importance", side = 3, outer = TRUE, line = .6, font = 2, cex = 1.1)


### Suitability map
grid <- read.csv(file.path("data", "processed", "grid_predictors.csv"))
grid <- grid[grid$predictors_complete, ]
grid$suitability <- predict(rf_final, grid[features], type = "prob")[, "presence"]
dir.create("plot", showWarnings = FALSE)

suitability_map <-ggplot(grid, aes(x = x_m / 1000, y = y_m / 1000, fill = suitability)) +
  geom_tile() +
  scale_fill_viridis_c(name = "Habitat\nsuitability", limits = c(0, 1)) +
  coord_equal() +
  labs(title = expression("Habitat suitability prediction of"~italic("Heracleum sosnowskyi")~"using Random Forest"),
       x = "Easting (km, LKS-94)", y = "Northing (km, LKS-94)") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        panel.grid = element_blank())
suitability_map
ggsave(file.path("plot", "rf_suitability_map.png"), suitability_map,
       width = 8, height = 6, dpi = 300, bg = "white")


