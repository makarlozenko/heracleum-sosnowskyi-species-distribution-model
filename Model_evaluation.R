# Identical test metrics and plots for logistic regression, Random Forest and MaxEnt.
evaluate_model <- function(y, p, name, file_prefix, test_data) {
  predicted <- p >= 0.5
  stopifnot(all(is.finite(p)), all(p >= 0 & p <= 1))
  o <- order(p, decreasing = TRUE)
  ends <- c(which(diff(p[o]) != 0), length(p))
  tp <- cumsum(y[o])[ends]
  recall <- tp/sum(y)
  precision <- tp/ends
  sensitivity <- mean(predicted[y == 1])
  specificity <- mean(!predicted[y == 0])
  roc_curve <- pROC::roc(y, p, levels = c(0,1), direction = "<", quiet = TRUE)
  scores <- data.frame(Model = name, ROC_AUC = as.numeric(pROC::auc(roc_curve)),
    AP = sum(diff(c(0, recall))*precision),
    Precision = if (sum(predicted)) mean(y[predicted]) else NA_real_,
    Recall = sensitivity, Specificity = specificity,
    F1 = 2*sum(predicted & y == 1)/(sum(predicted)+sum(y)),
    TSS = sensitivity + specificity - 1)

  # One internal cache makes comparison plots reproducible without retraining.
  cache_file <- "data/processed/model_results.rds"
  cache <- if (file.exists(cache_file)) readRDS(cache_file) else list()
  cache[[file_prefix]] <- list(scores = scores, y = y, probability = p,
    cell_id = test_data$cell_id, threshold = 0.5, test_extent = test_extent,
    data_md5 = unname(tools::md5sum("data/processed/model_table.csv")))
  saveRDS(cache, cache_file)

  theme_set(theme_minimal(base_size = 12) + theme(
    text = element_text(colour = "#253333"),
    plot.title = element_text(face = "bold", hjust = .5),
    panel.grid.minor = element_blank(), legend.position = "bottom"))
  roc_data <- data.frame(fpr = c(0, (ends-tp)/sum(y == 0)), tpr = c(0, recall))
  roc_plot <- ggplot(roc_data, aes(fpr, tpr)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "#999999") +
    geom_path(colour = "#78003F", linewidth = 1) + coord_equal() +
    labs(title = name, x = "False positive rate", y = "Sensitivity")
  ggsave(file.path("plots", paste0(file_prefix, "_01_roc.png")), roc_plot,
         width = 6, height = 6, dpi = 300, bg = "white")

  outcome <- ifelse(y == 1, ifelse(predicted, "TP: presence found", "FN: presence missed"),
                    ifelse(predicted, "FP: background flagged", "TN: background correct"))
  map_data <- data.frame(test_data[c("x_m", "y_m")], outcome)
  extent <- test_extent/1000
  error_plot <- ggplot(map_data, aes(x_m/1000, y_m/1000, colour = outcome)) +
    geom_point(size = 1.1, shape = 15) +
    scale_colour_manual(values = c("TP: presence found" = "#78003F", "FN: presence missed" = "#E69F00",
      "FP: background flagged" = "#CC503E", "TN: background correct" = "#6DCDF4")) +
    coord_equal(xlim = extent[c("xmin", "xmax")], ylim = extent[c("ymin", "ymax")]) +
    labs(title = paste("Test predictions:", name),
      x = "Easting (km, LKS-94)", y = "Northing (km, LKS-94)", colour = NULL) +
    guides(colour = guide_legend(nrow = 2, override.aes = list(size = 3)))
  ggsave(file.path("plots", paste0(file_prefix, "_02_test_errors.png")), error_plot,
         width = 8, height = 7, dpi = 300, bg = "white")
  scores
}
