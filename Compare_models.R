# Compare eight model variants using their exact held-out predictions.
# First run: rebuild the cache. Later runs only redraw the comparison figures.
library(ggplot2)
library(pROC)
cache_file <- "data/processed/model_results.rds"
keys <- c("03_logistic_64", "04_logistic_13", "05_random_forest_64",
          "06_random_forest_13", "07_maxent_64", "08_maxent_13",
          "09_xgboost_64", "10_xgboost_13")
source("Train_test_split.R")
signature <- unname(tools::md5sum("data/processed/model_table.csv"))
cache <- if (file.exists(cache_file)) readRDS(cache_file) else list()
current <- function(key) {
  entry <- cache[[key]]
  !is.null(entry) && identical(entry$data_md5, signature) &&
    identical(entry$test_extent, test_extent) && identical(entry$threshold, 0.5)
}
if (!all(vapply(keys[1:2], current, logical(1)))) source("Logistic_baseline.R")
if (!all(vapply(keys[3:4], current, logical(1)))) source("Random_forest.R")
if (!all(vapply(keys[5:6], current, logical(1)))) source("Maxent.R")
if (!all(vapply(keys[7:8], current, logical(1)))) source("XGBoost_analysis.R")
cache <- readRDS(cache_file)[keys]
stopifnot(all(vapply(cache, function(z) identical(z$cell_id, cache[[1]]$cell_id) &&
  identical(z$y, cache[[1]]$y) && identical(z$data_md5, signature), logical(1))))
comparison <- do.call(rbind, lapply(cache, function(z) z$scores))
rownames(comparison) <- NULL
comparison$Model <- sub("Logistic regression:", "Logistic:", comparison$Model)
print(comparison, row.names = FALSE, digits = 4)

theme_set(theme_minimal(base_size = 12) + theme(
  text = element_text(colour = "#253333"), plot.title = element_text(face = "bold", hjust = .5),
  panel.grid.minor = element_blank(), legend.position = "bottom"))

# Purple and a star identify every tied winner; these are observed scores, not significance tests.
metric_plot <- function(metrics, title, file, columns, height) {
  long <- do.call(rbind, lapply(metrics, function(metric) {
    values <- comparison[[metric]]
    data.frame(Model = comparison$Model, Metric = metric, Value = values,
               Winner = abs(values - max(values, na.rm = TRUE)) < 1e-12)
  }))
  long$Model <- factor(long$Model, levels = rev(comparison$Model))
  long$Metric <- factor(long$Metric, levels = metrics,
    labels = c(ROC_AUC = "ROC-AUC", AP = "Average precision", Precision = "Precision",
               Recall = "Recall", Specificity = "Specificity", F1 = "F1", TSS = "TSS")[metrics])
  long$label <- paste0(sprintf("%.3f", long$Value), ifelse(long$Winner, " *", ""))
  chart <- ggplot(long, aes(Value, Model)) +
    geom_segment(aes(x = 0, xend = Value, yend = Model), colour = "#B7BDBD") +
    geom_point(aes(colour = Winner), size = 3) +
    geom_text(aes(label = label), hjust = -.2, size = 3.5) +
    scale_colour_manual(values = c("FALSE" = "#6DCDF4", "TRUE" = "#78003F"),
                        labels = c("Other models", "Highest score *"), name = NULL) +
    scale_x_continuous(breaks = seq(-1, 1, .2), expand = expansion(mult = c(.03, .25))) +
    expand_limits(x = 0) + facet_wrap(~Metric, ncol = columns, scales = "free_x") +
    labs(title = title, x = "Test score", y = NULL)
  ggsave(file.path("plots", file), chart, width = 13, height = height, dpi = 300, bg = "white")
}
metric_plot(c("ROC_AUC", "AP"), "Model comparison: ranking", "09_comparison_01_ranking.png", 2, 5)
metric_plot(c("Precision", "Recall", "Specificity", "F1", "TSS"),
            "Model comparison: threshold 0.5", "09_comparison_02_classification.png", 2, 12)

best <- comparison$Model[which.max(comparison$ROC_AUC)]
roc_data <- do.call(rbind, lapply(seq_along(cache), function(i) {
  curve <- roc(cache[[i]]$y, cache[[i]]$probability, levels = c(0,1), direction = "<", quiet = TRUE)
  data.frame(Model = comparison$Model[i], FPR = rev(1-curve$specificities), TPR = rev(curve$sensitivities))
}))
roc_data$Winner <- roc_data$Model == best
colours <- setNames(
  c("#657B78", "#9B9B9B", "#3086A3", "#64A793",
    "#A598B5", "#BE8A62", "#2B8CBE", "#41AB5D"),
  comparison$Model
)
colours[best] <- "#78003F"
chart <- ggplot(roc_data, aes(FPR, TPR, colour = Model, linetype = Model)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "#BBBBBB") +
  geom_path(aes(linewidth = Winner)) + scale_linewidth_manual(values = c("FALSE" = .7, "TRUE" = 1.3), guide = "none") +
  scale_colour_manual(values = colours, labels = function(z) paste0(z, ifelse(z == best, " *", ""))) +
  scale_linetype_discrete(labels = function(z) paste0(z, ifelse(z == best, " *", ""))) +
  coord_equal() + labs(title = "ROC comparison", x = "False positive rate", y = "Sensitivity", colour = NULL, linetype = NULL)
ggsave("plots/09_comparison_03_roc.png", chart, width = 9, height = 8, dpi = 300, bg = "white")
