
data <- read.csv(file.path("data", "processed", "model_table.csv"))
table(data$y)
# Monthly variables are excluded (they duplicate the bioclim variables)
# land_cover_clc is also excluded (categorical, represented by the lc_fraction_* columns).
predictors <- c("bio1_temp_mean_c", "bio4_temp_sd_x100", "bio8_temp_wettest_quarter_c",
                     "bio12_precip_annual_mm", "bio13_precip_wettest_month_mm", "bio15_precip_cv_pct",
                     "elevation_m","lc_fraction_artificial", "lc_fraction_agriculture", "lc_fraction_forest_seminatural",
                     "lc_fraction_wetland", "lc_fraction_water", "distance_road_m", "distance_waterway_m", "distance_settlement_m")

# Check correlations
correlations <- round(cor(data[predictors], method = "spearman"), 2)
correlations

# Remove one variable from each highly correlated pair  (> 0.8, following Koldasbayeva et al. 2022 and Valavi et al. 2022)
selected_features <- setdiff(predictors, c("elevation_m", "lc_fraction_forest_seminatural"))
selected_features

set.seed(42)
blocks <- data.frame(block_id = unique(data$block_id))
blocks$fold <- sample(rep(1:5, length.out = nrow(blocks)))
data <- merge(data, blocks, by = "block_id")
table(data$fold, data$y)   

set.seed(42)
data$fold_random <- sample(rep(1:5, length.out = nrow(data)))

saveRDS(list(data = data, selected_features = selected_features),
        file.path("data", "processed", "model_setup.rds"))







