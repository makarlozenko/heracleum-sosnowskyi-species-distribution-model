# One fixed test rectangle in LKS-94 coordinates (metres).
# Change these four bounds here to use another area for every model.
test_extent <- c(xmin = 450000, xmax = 550000, ymin = 6050000, ymax = 6150000)

assign_sample <- function(data) {
  inside <- data$x_m >= test_extent["xmin"] & data$x_m < test_extent["xmax"] &
    data$y_m >= test_extent["ymin"] & data$y_m < test_extent["ymax"]
  ifelse(inside, "test", "train")
}
