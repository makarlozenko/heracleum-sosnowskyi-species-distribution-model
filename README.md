# Heracleum sosnowskyi in Lithuania

R scripts for preparing spatial data and exploring the environmental conditions associated with recorded Sosnowsky's hogweed presence in Lithuania.

## Files

- `Data_installation.R` downloads occurrence records and environmental datasets into `data/`.
- `Filtering_and_plotting.R` builds the 1 km modelling table at `data/processed/model_table.csv`. Optional source-map generation is disabled by default (`make_maps <- FALSE`).
- `Data_analysis.R` produces the eight EDA figures in `plots/`, with filenames starting `01_data_`. Re-running it replaces these 300 dpi PNG files.
- `Train_test_split.R` defines one fixed 100 x 100 km test rectangle in central Lithuania (LKS-94: x=450000..550000, y=6050000..6150000). Sampled cells inside it are the test sample; all others form the training sample. Change its bounds here for every model.
- `Modeling_setup.R` keeps all table columns, selects 13 predictors for Random Forest (removes elevation and forest fraction from 15 candidates), assigns the shared train/test sample and keeps the shared `setup` list in R.
- `Logistic_baseline.R` fits logistic regression on 64 and on 13 predictors, using the fixed test sample and threshold 0.5. It prints metrics in R and writes five PNGs directly to `plots/`: the shared `02_train_test_area` map, two `03_logistic_64_` figures and two `04_logistic_13_` figures (ROC and test errors). Results remain in R as `logistic_64`, `logistic_13` and `results`; no extra tables or text reports are exported.
- `Random_forest.R` runs Random Forest on 64 and 13 predictors. Each searches 16 combinations of `mtry`, `nodesize`, `maxnodes` and `ntree` on one fixed 80/20 fitting/validation split inside the training sample. The best validation AUC selects the configuration; it is then refitted on all training cells and evaluated on the unchanged geographic test area at threshold 0.5. It adds ROC and error maps under `05_random_forest_64_` and `06_random_forest_13_`. Search grids, models and scores remain in R as `rf_64`, `rf_13` and `rf_results`; no spreadsheets or reports are exported.
- `Maxent.R` fits MaxEnt presence-background models using `maxnet` on 64 and 13 predictors. It searches nine combinations of feature classes and regularisation on exactly the same fitting/validation rows as Random Forest, refits the winner on all train and evaluates the fixed test area at threshold 0.5. Only ROC and error maps are saved; results stay in R as `maxent_64`, `maxent_13` and `maxent_results`.
- `Model_evaluation.R` provides identical test metrics, ROC styling and error-map colours for logistic regression, Random Forest and MaxEnt, without subtitles or feature-importance charts.
- `Compare_models.R` creates three comparison figures for all six model variants: ROC-AUC/AP, threshold-based metrics and overlaid ROC curves. Purple and an asterisk mark the highest observed score in each panel. It uses one internal `data/processed/model_results.rds` cache of exact test predictions, populated by the shared evaluation code; missing/stale-data results are recomputed. Rerun a model after changing its code to refresh its cached results.
- `Feature_selection_review.R` audits the original feature reduction with a four-set RF ablation on the fixed validation sample only. It prints diagnostics in R and does not change the selected features or generate files.
- `hogweed.Rproj` opens the project in RStudio.

## View the figures

Open [Plots.html](Plots.html) for a visual gallery of all 24 current figures. Click an image to open its full resolution. All PNGs are in one folder, `plots/`:

| Filename prefix | Contents |
|---|---|
| `01_data_` | Eight data-analysis charts |
| `02_train_test_area` | One shared train/test map |
| `03_logistic_64_` | ROC and test errors: 64 predictors |
| `04_logistic_13_` | ROC and test errors: 13 predictors |
| `05_random_forest_64_` | ROC and test errors: Random Forest, 64 predictors |
| `06_random_forest_13_` | ROC and test errors: Random Forest, 13 predictors |
| `07_maxent_64_` | ROC and test errors: MaxEnt, 64 predictors |
| `08_maxent_13_` | ROC and test errors: MaxEnt, 13 predictors |
| `09_comparison_` | Ranking metrics, threshold metrics and all six ROC curves; winners highlighted |

The current workflow uses one training sample and one fixed geographic test sample and threshold 0.5, with no cross-validation and no Brier score. Compare test ROC-AUC, average precision, precision, sensitivity, specificity, F1 and TSS. The threshold stays at 0.5. Random Forest and MaxEnt parameters are selected using validation data inside train, never the geographic test sample. Use the same feature set when isolating the effect of algorithm choice.

The repository includes the modelling table, predictor list, exact held-out prediction cache (`data/processed/model_results.rds`), all 24 current PNG figures and `Plots.html`. Raw geospatial downloads and the project-local R package library are excluded.


## Random Forest grid

The same validation rows are used for every candidate and both feature sets (stratified by class, seed 42). This is one fixed validation split, not cross-validation. All candidates keep balanced class sampling per tree, matching the previous Random Forest setup.

| Parameter | 64 predictors | 13 predictors |
|---|---|---|
| `mtry` | 8, 16 | 3, 6 |
| `nodesize` | 5, 20 | 5, 20 |
| `maxnodes` | 50, 150 | 50, 150 |
| `ntree` | 200, 500 | 200, 500 |

The full Cartesian product gives 16 configurations per model. After selection, one final forest per feature set is trained on all 9,329 training cells and tested on the same 1,991 cells as the baseline. In R, inspect `rf_64$grid`, `rf_13$grid`, `rf_64$best` and `rf_13$best` for the search results. Run `source("Logistic_baseline.R")` and then `source("Random_forest.R")` to inspect all four models together.

## MaxEnt grid

The implementation is `maxnet` 0.1.4, a MaxEnt presence-background model fitted with `glmnet`, without Java. It uses the same fixed 80/20 stratified fitting/validation rows (seed 42) as Random Forest. The two tuned hyperparameters are:

| Parameter | Values |
|---|---|
| Feature classes | `l` (linear), `lq` (linear + quadratic), `lqh` (linear + quadratic + hinge) |
| Regularisation multiplier | 1, 2, 4 |

All nine combinations are tested for each feature set. Validation ROC-AUC selects the best; ties favour simpler classes and stronger regularisation. Failed candidates, if any, are printed and recorded in the in-memory search grid. The winner is refitted on all train before testing.

Presence environments are also included in the training background, following the MaxEnt convention. This is done explicitly with duplicate detection to avoid the slow row-by-row implementation in maxnet 0.1.4. No validation or test environments are added to fitting data. CORINE remains categorical. Prediction uses `type="logistic"` and training-range clamping; the requested classification threshold is 0.5. MaxEnt logistic scores are not calibrated national occurrence probabilities, and the common numeric threshold does not imply identical probability calibration between algorithms.

Run `source("Maxent.R")`. Install `maxnet` once if needed; this workspace also supports its project-local installation in `.R-library/` (ignored by Git). Inspect `maxent_64$grid`, `maxent_13$grid`, `maxent_64$best` and `maxent_13$best` in R. See the [official maxnet reference](https://cran.r-project.org/web/packages/maxnet/refman/maxnet.html) for feature classes, regularisation, output scales and clamping.

## Review of the original 13 predictors

The original selection was a manual 64 -> 15 -> 13 reduction, not a predictive search. First, all 48 monthly climate columns and the centre-cell CORINE class were excluded as redundant. Then elevation was removed in favour of annual temperature, and forest fraction in favour of agriculture. The initial commit instead removed agriculture; commit `425a303` switched that choice to forest, without a validation comparison in the selection code.

On the current training sample, Spearman correlations are -0.8404 for temperature/elevation and -0.8446 for agriculture/forest. Strong correlation is not exact redundancy. Monthly patterns contain information not fully represented by the six retained bioclimatic summaries; a centre-cell CORINE class and within-cell cover fractions also describe different quantities. The original script printed correlations on the whole table before splitting; future data-driven selection must learn its rules from fitting data only.

`Feature_selection_review.R` keeps one RF configuration fixed (200 trees, mtry=3, nodesize=20, maxnodes=150, balanced tree sampling) and uses the same fitting/validation rows as tuning:

| Feature set | Validation ROC-AUC |
|---|---|
| Current 13 | 0.85879 |
| Original 15 before the correlation exclusions | 0.86591 |
| Those 15 plus CORINE (16) | 0.86370 |
| All 64, adding the 48 monthly columns | 0.89698 |

This diagnostic suggests that the bulk deletion of monthly climate columns loses useful information for this forest configuration. It does not prove a best subset, statistical significance or the best configuration for every set, and it does not use test outcomes to select new features.

A better next step is model-specific selection within the existing fitting/validation partition, without forcing a count of 13: retain all 64 as a reference; for logistic regression test elastic-net regularisation; for Random Forest compare feature-group removals on validation; for MaxEnt tune its built-in regularisation and feature classes. Remove a group only when the validation trade-off justifies it. Correlation screening, if used, must be fitted on fitting data and does not replace predictive validation. Keep the geographic test sample out of selection; after repeated inspection of this test area, later improvements are exploratory rather than a new untouched final evaluation.

Highest plotted scores identify observed winners, not statistically significant superiority. Precision, recall and specificity can favour different models. No Brier or accuracy ranking is used.

## Data version

The results are based on data downloaded on **25 November 2026**. Several sources always serve their latest version, so downloading again later gives different data:

| Data | Source | Version used |
|---|---|---|
| Invasive species registry (VSTT) | data.gov.lt / geoportal.lt | Live registry, state on 2026-11-25 |
| Corine Land Cover | data.gov.lt / geoportal.lt | CLC2018, V2020_20u1 |
| OpenStreetMap | Geofabrik | Extract of 2026-11-24 |
| GBIF occurrences | api.gbif.org | Live search, 180 records on 2026-11-25 (taxon key 3642949) |
| WorldClim | geodata.ucdavis.edu | 2.1, 30 arc-seconds |
| Elevation | geodata.ucdavis.edu | `LTU_elv_msk` |
| Country boundary | GADM | 4.1 |

To reproduce these results, reuse the existing downloaded files in `data/` (or `data/processed/model_table.csv`) and do not download again. `Data_installation.R` skips files that already exist.

To repeat the analysis with current data, delete the downloaded files in `data/` and run all scripts from the start. Update the date and versions above.

## Run

Open `hogweed.Rproj` in RStudio and install the required packages once:

```r
install.packages(c("sf", "terra", "ggplot2", "patchwork", "scales", "curl",
                   "jsonlite", "DBI", "RSQLite", "foreign", "pROC", "randomForest", "maxnet"))
```

Run the scripts in this order from the project folder:

```r
source("Data_installation.R")
source("Filtering_and_plotting.R")
source("Data_analysis.R")
source("Modeling_setup.R")
source("Logistic_baseline.R")
source("Random_forest.R")
source("Maxent.R")
source("Compare_models.R")
```

The download step requires internet access and retrieves large geospatial datasets (see Data version above). `data/processed/model_table.csv` is included in the repository, so you can skip the first two scripts and run only `Data_analysis.R` and `Modeling_setup.R`. Running `Data_installation.R` on a fresh copy downloads current data, and `Filtering_and_plotting.R` then overwrites `model_table.csv` with a different table.

The analysis compares recorded presence with sampled background cells. Background cells are not confirmed absences; the 3:1 sampling ratio does not estimate species prevalence.
