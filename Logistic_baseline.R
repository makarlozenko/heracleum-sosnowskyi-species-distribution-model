# Two ordinary logistic regressions: all 64 predictors and the selected 13.
# Run from the project root: source("Logistic_baseline.R").
library(ggplot2)
library(pROC)
source("Modeling_setup.R")
source("Model_evaluation.R")

all_features <- readLines("data/processed/predictor_columns.txt")
stopifnot(length(all_features) == 64, length(selected_features) == 13)
data$land_cover_clc <- relevel(factor(data$land_cover_clc), ref = "211")
train <- data[data$sample == "train", ]
test <- data[data$sample == "test", ]
threshold <- 0.5
out <- "plots"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
blue <- "#6DCDF4"
purple <- "#78003F"

theme_set(theme_minimal(base_size = 12) + theme(
  text = element_text(colour = "#253333"),
  plot.title = element_text(face = "bold", hjust = .5),
  panel.grid.minor = element_blank(), legend.position = "bottom"))
save_plot <- function(name, plot, width = 8, height = 6) {
  ggsave(file.path(out, paste0(name, ".png")), plot,
         width = width, height = height, dpi = 300, bg = "white")
}
# Exact redundant columns have NA coefficients. Their contribution is zero.
# This gives the same predictions as predict.glm for the fixed test sample.
predict_score <- function(model, newdata) {
  x <- model.matrix(delete.response(terms(model)), newdata,
                    contrasts.arg = model$contrasts, xlev = model$xlevels)
  beta <- coef(model)
  beta[is.na(beta)] <- 0
  plogis(drop(x %*% beta))
}

# One common picture of the fixed split; no alternative splits are tried.
extent <- test_extent / 1000
split_plot <- ggplot(data, aes(x_m/1000, y_m/1000)) +
  geom_point(colour = "#C8CFCE", size = .3) +
  geom_point(data = test, colour = purple, size = .4) +
  annotate("rect", xmin = extent["xmin"], xmax = extent["xmax"],
           ymin = extent["ymin"], ymax = extent["ymax"], fill = NA, colour = "#253333") +
  coord_equal() + labs(title = "Training sample and test area",
    x = "Easting (km, LKS-94)", y = "Northing (km, LKS-94)")
save_plot("02_train_test_area", split_plot, 8, 7)

run_logistic <- function(features, name) {
  file_prefix <- if (length(features) == 64) "03_logistic_64" else "04_logistic_13"
  training <- train[c("y", features)]
  testing <- test[c("y", features)]

  # Scale numeric predictors using training data only.
  numeric_features <- features[vapply(training[features], is.numeric, logical(1))]
  for (v in numeric_features) {
    center <- mean(training[[v]])
    spread <- sd(training[[v]])
    if (spread == 0) spread <- 1
    training[[v]] <- (training[[v]] - center)/spread
    testing[[v]] <- (testing[[v]] - center)/spread
  }
  model <- glm(reformulate(features, response = "y"), data = training,
               family = binomial(), control = glm.control(maxit = 100))
  stopifnot(model$converged)
  p <- predict_score(model, testing)
  scores <- evaluate_model(testing$y, p, paste("Logistic regression:", name), file_prefix, test)

  # Keep results in R for inspection, without creating extra files.
  list(model = model, scores = scores, probability = p)
}

logistic_64 <- run_logistic(all_features, "64 features")
logistic_13 <- run_logistic(selected_features, "13 features")
results <- rbind(logistic_64$scores, logistic_13$scores)
print(results, row.names = FALSE, digits = 4)
cat("\nFixed threshold: 0.5. Training cells:", nrow(train), "| Test cells:", nrow(test), "\n")
