# Select variables WITHIN meaningful environmental blocks.
# Use only training rows of the pinned OLD CSV.
# No model is trained and no existing model feature list is overwritten.
# Install once if needed: install.packages("infotheo")
library(infotheo)

# 1. Read the old data and all 64 original predictors.
csv_file <- "data/processed/model_table.csv"
stopifnot(unname(tools::md5sum(csv_file)) == "27b6b6a6b8e6f98f0eddcd292797d6f8")
data <- read.csv(csv_file)
variables <- readLines("data/processed/predictor_columns.txt")
stopifnot(nrow(data) == 11256, length(variables) == 64)

# Remove the fixed geographic test sample BEFORE any correlation or MI calculation.
# Same fixed geographic test bounds as in Final_analysis.R.
# One fixed test rectangle in LKS-94 coordinates (metres).
# Keep these bounds identical to Final_analysis.R.
test_extent <- c(xmin = 450000, xmax = 550000, ymin = 6050000, ymax = 6150000)

assign_sample <- function(data) {
  inside <- data$x_m >= test_extent["xmin"] & data$x_m < test_extent["xmax"] &
    data$y_m >= test_extent["ymin"] & data$y_m < test_extent["ymax"]
  ifelse(inside, "test", "train")
}
sample <- assign_sample(data)
training_cell_ids <- data$cell_id[sample == "train"]
test_cell_ids <- data$cell_id[sample == "test"]
data <- data[sample == "train", ]
stopifnot(nrow(data) == 9248, length(test_cell_ids) == 2008,
          !any(data$cell_id %in% test_cell_ids))

# 2. First divide variables by MEANING, without using the target y.
# Temperature and precipitation are separate; height and distances stay separate.
blocks <- rep(NA_character_, length(variables))
blocks[grepl("^(tavg_|tmin_|tmax_|bio1_|bio4_|bio8_)", variables)] <- "Temperature"
blocks[grepl("^(prec_|bio12_|bio13_|bio15_)", variables)] <- "Precipitation"
blocks[variables == "elevation_m"] <- "Elevation"
blocks[grepl("^(land_cover_clc|lc_fraction_)", variables)] <- "Land cover"
blocks[grepl("^distance_", variables)] <- "Distances"
stopifnot(!anyNA(blocks))

selection <- data.frame(Block = blocks, Variable = variables,
                        Group = NA_integer_, MI = NA_real_, Selected = FALSE)

# 3. Correlation groups are created ONLY inside each meaningful block.
# A group can have any size. We do not force four variables into it.
# Complete linkage ensures every pair in a numeric group has |Spearman rho| >= 0.7.
# This is the final threshold chosen for this project.
correlation_threshold <- 0.7
group_number <- 0
for (block in c("Temperature", "Precipitation", "Elevation", "Land cover", "Distances")) {
  block_variables <- variables[blocks == block]

  # CORINE is categorical: its numeric class codes have no meaningful order.
  # Keep it as its own group instead of correlating the codes with other columns.
  if ("land_cover_clc" %in% block_variables) {
    group_number <- group_number + 1
    selection$Group[selection$Variable == "land_cover_clc"] <- group_number
    block_variables <- setdiff(block_variables, "land_cover_clc")
  }

  if (length(block_variables) == 1) {
    group_number <- group_number + 1
    selection$Group[selection$Variable == block_variables] <- group_number
  }
  if (length(block_variables) > 1) {
    correlations <- abs(cor(data[block_variables], method = "spearman"))
    distance <- as.dist(1 - correlations)
    tree <- hclust(distance, method = "complete")
    local_groups <- cutree(tree, h = 1 - correlation_threshold)

    for (local_group in sort(unique(local_groups))) {
      group_number <- group_number + 1
      members <- block_variables[local_groups == local_group]
      selection$Group[selection$Variable %in% members] <- group_number
    }
  }
}

# 4. Estimate MI between each original predictor and y on TRAINING rows only.
# Numeric predictors use 10 equal-width bins; CORINE keeps its categories.
# The estimated MI ranking can depend on this binning choice.
for (i in seq_along(variables)) {
  variable <- variables[i]
  if (variable == "land_cover_clc") {
    bins <- as.integer(factor(data[[variable]]))
  } else {
    bins <- as.integer(cut(data[[variable]], breaks = 10, include.lowest = TRUE))
  }
  selection$MI[i] <- mutinformation(bins, data$y, method = "emp")
}

# 5. Keep the highest-MI variable from each correlation group.
# A singleton is kept automatically. MI ties keep the first variable.
for (group in sort(unique(selection$Group))) {
  rows <- which(selection$Group == group)
  winner <- rows[which.max(selection$MI[rows])]
  selection$Selected[winner] <- TRUE
}
selected_features_semantic <- selection$Variable[selection$Selected]
final_features <- selected_features_semantic
groups <- split(selection$Variable, selection$Group)

# 6. Check and show the result. No spreadsheets or reports are created.
stopifnot(!anyNA(selection$Group), length(unique(selection$Variable)) == 64,
          length(selected_features_semantic) == length(groups))
print(selection[order(selection$Group), ], row.names = FALSE, digits = 4)
cat("\nOriginal predictors by block:\n")
print(table(selection$Block))
cat("\nSelected predictors by block:\n")
print(table(selection$Block[selection$Selected]))
cat("\nSelected variables:\n")
print(selected_features_semantic)

# 7. Draw the selection scheme from these actual groups and MI winners.
dir.create("plots", showWarnings = FALSE)
png("plots/10_feature_selection.png", width = 2700, height = 2100, res = 300)
par(mar = c(0, 0, 0, 0), family = "sans", fg = "#253333")
plot.new()
plot.window(xlim = c(0, 100), ylim = c(0, 100), xaxs = "i", yaxs = "i")
text(50, 96, "Feature selection on the training sample", font = 2, cex = 1.5)

rect(28, 84, 72, 91, col = "#F1F4F4", border = NA)
text(50, 87.5, "Old dataset: 11,256 cells / 64 predictors", cex = 1.05)
arrows(40, 84, 33, 79, length = 0.08, col = "#253333")
arrows(62, 84, 81, 79, length = 0.08, col = "#253333")
rect(8, 70, 61, 79, col = "#6DCDF4", border = NA)
text(34.5, 76, paste(format(nrow(data), big.mark = ","), "training cells"), font = 2)
text(34.5, 72.5, "Correlations, MI and bin boundaries learned here", cex = 0.9)
rect(68, 70, 96, 79, col = "#F1F4F4", border = "#A4AFAF")
text(82, 76, paste(format(length(test_cell_ids), big.mark = ","), "test cells"), font = 2)
text(82, 72.5, "Excluded from feature selection", cex = 0.85)
arrows(34.5, 70, 34.5, 65, length = 0.08)
text(50, 62, "1. Divide predictors by ecological meaning", font = 2, cex = 1.12)

block_order <- c("Temperature", "Precipitation", "Elevation", "Land cover", "Distances")
centres <- seq(11, 89, length.out = 5)
for (i in seq_along(block_order)) {
  block <- block_order[i]
  rows <- selection$Block == block
  before <- sum(rows)
  after <- sum(rows & selection$Selected)
  rect(centres[i] - 9, 48, centres[i] + 9, 58, col = "#E2F5FD", border = NA)
  text(centres[i], 55, block, font = 2, cex = 0.88)
  text(centres[i], 51, paste(before, if (before == 1) "predictor" else "predictors"), cex = 0.9)
  segments(centres[i], 48, centres[i], 47.5)
  arrows(centres[i], 44.5, centres[i], 43, length = 0.06)
  rect(centres[i] - 9, 34, centres[i] + 9, 43, col = "#F4E7EE", border = NA)
  text(centres[i], 38.5, paste(after, if (after == 1) "group" else "groups"), font = 2, cex = 0.98)
}
text(50, 46, "2. Within each block: complete linkage / |Spearman rho| >= 0.7", cex = 0.9)
text(50, 30, "3. Keep the highest-MI predictor from each group", font = 2, cex = 1.12)
text(50, 26, "MI with presence/background; 10 equal-width bins; CORINE kept categorical", cex = 0.9)
arrows(50, 23, 50, 20, length = 0.08)
rect(28, 11, 72, 20, col = "#78003F", border = NA)
text(50, 16, paste(length(final_features), "final predictors"), col = "white", font = 2, cex = 1.3)
text(50, 12.5, "One original variable per group", col = "white", cex = 0.9)
text(50, 6, "CORINE is a separate group. Between-group correlations can remain.", cex = 0.85)
dev.off()
