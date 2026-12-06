# Heracleum sosnowskyi species distribution in Lithuania

An R project comparing logistic regression, Random Forest, MaxEnt and XGBoost on environmental predictors of Sosnowsky's hogweed presence in Lithuania.

The current experiment uses the **historical 11,256-cell dataset**, three predictor sets (**64, 13 and 28 variables**), one fixed geographic test area and two classification policies: **0.5** and a **validation-selected cutoff**. There are **12 fitted model variants and 24 test evaluations**.

## Start here

| What you need | Where to open it |
|---|---|
| Run the final models or redraw their figures | [Final_analysis.R](Final_analysis.R) |
| Understand the correlation/MI selection | [Variable_selection.R](Variable_selection.R) |
| Explore the original data | [Data_analysis.R](Data_analysis.R) |
| Compare all models by AUC and AP | [Model ranking](plots/03_final_ranking.png) |
| See the cost of changing the cutoff | [Threshold trade-offs](plots/06_final_threshold_cost.png) |
| Inspect the strongest observed MaxEnt result | [ROC/PR](plots/13_best_maxent_01_curves.png) and [test maps](plots/13_best_maxent_02_test.png) |
| Compare full and masked suitability maps | [Continuous Lithuania maps](plots/15_lithuania_survey_priorities.png) |
| Compare strict and sensitive survey priorities | [Two classification cutoffs](plots/16_lithuania_threshold_comparison.png) |
| See all figures | [plots/](plots/) |
| Read the exact saved numbers and predictions | [data/processed/model_results.rds](data/processed/model_results.rds) |

## Repository structure

```text
.
├── hogweed.Rproj                    Open this project in RStudio
├── Data_installation.R              Download original source datasets
├── Filtering_and_plotting.R         Build modelling data from source files
├── Data_analysis.R                  Exploratory data analysis: 8 figures
├── Variable_selection.R             Correlation/MI selection and its diagram
├── Final_analysis.R                 All 4 algorithms, searches and model figures
├── README.md                        This guide
├── .gitignore                       Exclude downloads, libraries and temp files
├── .gitattributes                   Preserve the historical CSV byte-for-byte
├── data/
│   └── processed/
│       ├── model_table.csv          Pinned historical modelling data; tracked
│       ├── predictor_columns.txt    Names of the 64 model inputs; tracked
│       ├── model_results.rds        Predictions, metrics and searches; tracked
│       ├── prediction_grid.rds      Compact national-grid inputs; tracked
│       ├── maxent_search.rds        Optional local search checkpoint; ignored
│       └── lithuania_suitability.rds Optional local map-score cache; ignored
└── plots/                           33 PNGs in the current figure set
```

Only **five R scripts** remain. The old standalone model scripts, HTML gallery, Python verification script and generated report folder have been removed. Ruta's XGBoost grid and fitting logic are included in `Final_analysis.R`, with attribution to commit `d7a0d2d` and compatibility adjustments for the installed XGBoost API. No separate Ruta source file is needed.

Additional preparation outputs may exist locally in `data/processed/`: `grid_predictors.csv`, `cell_occurrence_links.csv`, `land_cover_legend.csv` and `occurrences.gpkg`. They are ignored by Git. The original `grid_predictors.csv` is not required for the final map: its coordinates and 64 predictors have been compacted into the tracked `prediction_grid.rds` (about 3.2 MB), without occurrence labels. No new observations are added to the model sample. Downloaded source files under `data/`, `.R-library/`, `.Rproj.user/` and R session history are also local only.

## Running the project

### Use the existing data and saved results

Open `hogweed.Rproj` in RStudio, or set the working directory to the repository root. Start a fresh R session, then run:

```r
# Use project-local packages too, if present.
.libPaths(c(".R-library", .libPaths()))

source("Data_analysis.R")       # Redraw exploratory figures
source("Variable_selection.R")  # Recompute the 28-variable selection and diagram
source("Final_analysis.R")      # Reuse cached model results and redraw figures
```

The scripts can also be run independently. `Final_analysis.R` contains its own data setup, predictor lists, split, training functions, metrics and plotting code; it does not source any removed helper script.

At the top of `Final_analysis.R`:

```r
train_models <- FALSE
```

- **FALSE:** load `model_results.rds` and redraw the model figures. Native importance tables are also reused if present. If an importance table is missing or incompatible, only its selected tree model is refitted. The final survey-map block uses a separate local cache; its first run fits one all-data MaxEnt model and can take several minutes. Later runs reuse its scores.
- **TRUE:** repeat model fitting and hyperparameter searches for all three predictor sets, select cutoffs on validation, save results and redraw figures. This can take substantially longer, especially for MaxEnt. The optional local `maxent_search.rds` checkpoint reuses compatible completed searches.

The core analysis packages are `ggplot2`, `patchwork`, `pROC`, `randomForest`, `maxnet`, `xgboost` and `infotheo`. The current workflow was run with **R 4.2.3**, **maxnet 0.1.4** and **XGBoost 1.7.10.1**. The XGBoost code uses that API's `watchlist` and `iterationrange` arguments; a newer major package version may require adaptation. Installed libraries are not bundled in the repository.

### Source-data preparation

`Data_installation.R` downloads source datasets and skips files already present. Sources include GADM boundaries, WorldClim 2.1 climate, elevation, Lithuanian invasive-species records, GBIF occurrences, CORINE land cover and Geofabrik/OpenStreetMap data.

`Filtering_and_plotting.R` documents preparation of the 1 km modelling grid, labels, environmental predictors and distance variables. Its additional dependencies include `sf`, `terra`, `DBI`, `RSQLite`, `foreign`, `curl` and `jsonlite`, as used by the preparation/download scripts.

**Do not run preparation to refresh this experiment.** `Filtering_and_plotting.R` deliberately stops if the pinned `model_table.csv` exists. The team decided to retain the old rows. Downloading current source data and rebuilding a table would constitute a different experiment. The paper uses INVA occurrences only. GBIF downloads remain archived in the preparation code for traceability, but are not used in modelling labels, fitting, evaluation or the paper's occurrence map.

## Data and split

The modelling table is pinned to MD5 **`27b6b6a6b8e6f98f0eddcd292797d6f8`**. The analysis scripts verify it before proceeding; `.gitattributes` prevents Git line-ending conversion from changing this file.

| Sample | Cells | Presence | Background |
|---|---:|---:|---:|
| Full historical table | 11,256 | 2,814 | 8,442 |
| Geographic train | 9,248 | 2,032 | 7,216 |
| Geographic test | 2,008 | 782 | 1,226 |
| Fitting subset inside train | 7,399 | 1,626 | 5,773 |
| Validation subset inside train | 1,849 | 406 | 1,443 |

- `y = 1` denotes presence; `y = 0` denotes sampled background, **not confirmed absence**.
- `cell_id` identifies a grid cell. `x_m` and `y_m` are LKS-94 / EPSG:3346 coordinates in metres.
- The fixed test rectangle is **450,000 ≤ x < 550,000** and **6,050,000 ≤ y < 6,150,000**.
- The remaining cells form train. One fixed stratified 80/20 split inside train, with seed 42, supplies fitting and validation rows.
- The current model workflow uses **one validation holdout, not five-fold cross-validation**. The outer test is geographic; the inner validation split is stratified random.
- Only columns listed in `predictor_columns.txt` are model inputs. Coordinates, labels, `block_id` and other preparation metadata are excluded.

![Fixed geographic training and test samples](plots/02_train_test_area.png)

## The three predictor sets

| Set | Meaning | Definition |
|---|---|---|
| 64 | All original environmental predictors | `data/processed/predictor_columns.txt` |
| 13 | Historical manual selection, retained for comparison | `selected_features` in `Final_analysis.R` |
| 28 | Correlation/MI reduction within semantic blocks | Calculated in `Variable_selection.R`; frozen as `final_features` in `Final_analysis.R` |

The 64 inputs cover temperature, precipitation, elevation, land cover and distances to roads, waterways and settlements. CORINE is treated as a categorical predictor. Dummy/basis expansion inside a model does not change the reported number of original variables.

The 28-variable procedure is:

1. Exclude all geographic test cells, leaving 9,248 training cells.
2. Separate variables into five meaningful blocks: temperature, precipitation, elevation, land cover and distances.
3. Within each block, cluster numerical predictors using distance `1 - abs(Spearman correlation)`, complete linkage and a correlation threshold of **0.7**. Group sizes are not forced to be equal. CORINE forms its own categorical group.
4. Calculate empirical mutual information with `y`; numerical variables use **10 equal-width bins**, while CORINE uses its categories.
5. Keep the highest-MI variable from each group. This leaves **28 predictors**: 12 temperature, 7 precipitation, 1 elevation, 5 land-cover and 3 distance variables.

![Training-only variable-selection workflow](plots/10_feature_selection.png)

The selector prints its groups, MI values and winners to the R console. It does not create extra CSV reports or automatically overwrite the frozen list in `Final_analysis.R`.

Complete linkage controls correlations inside each numeric group, not every retained pair across all groups. The final set is not guaranteed to be globally decorrelated. Selection uses the **whole geographic training sample**, including the later internal validation rows, so validation AUC for the 28-variable pipeline is not fully independent of feature selection. Geographic test cells are excluded from selection.

## Model fitting and hyperparameter searches

All model variants use the same old CSV, outer test area and inner fitting/validation rows. Candidate hyperparameters are ranked by **validation ROC AUC**. The chosen configuration is then refitted on all 9,248 geographic training cells before predicting the test area.

| Algorithm | Parameters searched | Fixed settings / handling |
|---|---|---|
| Logistic regression | No hyperparameter search | Unregularised binomial GLM; numeric inputs scaled using the relevant training rows; CORINE reference class 211 |
| Random Forest | `mtry`: √p rounded down or twice that; `nodesize`: 5/20; `maxnodes`: 50/150; `ntree`: 200/500 | 16 combinations per set; balanced class sampling within each tree; seed 42 |
| MaxEnt (`maxnet`) | Feature classes: L/LQ/H/LQH/LQPH; `regmult`: 0.5/1/2/4; hinge knots: 10/50 | 32 distinct combinations per set; redundant non-hinge combinations skipped; logistic output with clamping |
| XGBoost | `max_depth`: 2/4; `min_child_weight`: 1/5; `gamma`: 0/1; `subsample`: 0.7/0.9 | 16 combinations per set; `colsample_bytree = 0.8`, `eta = 0.05`, up to 1,500 rounds, validation early stopping after 30 rounds, 2 threads, seed 42 |

For RF, `mtry` is 8/16 for 64 variables, 3/6 for 13 and 5/10 for 28. XGBoost keeps all presences and samples the same number of background rows for fitting; its best iteration is selected on validation and used for the final refit. MaxEnt feature classes mean linear (L), quadratic (Q), hinge (H) and pairwise products (P). The code removes a duplicated full-range hinge column to keep `maxnet` prediction consistent.

### Classification cutoffs and evaluation

Every fitted model produces **one test score vector**, evaluated using two cutoffs:

- **Fixed 0.5.** The same default cutoff for all models.
- **Validation TSS.** Search the unique validation scores plus 0, 0.5 and 1; maximise `TSS = recall + specificity - 1`. Ties favour the cutoff closest to 0.5, then the smaller cutoff. Apply that value to the unchanged test scores.

The reported metrics are ROC AUC, average precision (AP), precision, recall, specificity, F1, TSS and TP/FP/FN/TN counts. Accuracy is not a primary measure: class imbalance can make background-heavy predictions look successful while missing presences. Background labels also limit the ecological interpretation of false positives and specificity.

ROC AUC and AP measure ranking and therefore **do not change when the cutoff changes**. AP here is step-weighted average precision, not trapezoidal PR area. Precision, recall, specificity, F1 and TSS do depend on the cutoff. The ROC/PR figures now show curves without threshold markers or auxiliary reference lines; individual figures retain AUC/AP labels.

## Current saved results

These values come from the committed `model_results.rds`, rounded to three decimals. The cutoff is optimised for **validation TSS**, not test F1.

| Model | Validation AUC | Test AUC | Test AP | F1, 0.5 | F1, tuned | Tuned cutoff |
|---|---:|---:|---:|---:|---:|---:|
| Logistic: 64 features | 0.824 | 0.600 | 0.496 | 0.172 | 0.401 | 0.256 |
| Logistic: 13 features | 0.758 | 0.445 | 0.366 | 0.093 | 0.251 | 0.271 |
| Logistic: 28 features | 0.803 | 0.576 | 0.471 | 0.093 | 0.266 | 0.268 |
| Random Forest: 64 features | 0.892 | 0.617 | 0.501 | 0.309 | 0.427 | 0.380 |
| Random Forest: 13 features | 0.854 | 0.593 | 0.487 | 0.419 | 0.430 | 0.475 |
| Random Forest: 28 features | 0.877 | 0.600 | 0.504 | 0.314 | 0.388 | 0.410 |
| MaxEnt: 64 features | 0.864 | **0.695** | **0.619** | 0.513 | **0.592** | 0.293 |
| MaxEnt: 13 features | 0.797 | 0.622 | 0.517 | 0.325 | 0.468 | 0.406 |
| MaxEnt: 28 features | 0.840 | 0.663 | 0.565 | 0.353 | 0.554 | 0.351 |
| XGBoost: 64 features | 0.889 | 0.655 | 0.527 | 0.497 | 0.497 | 0.501 |
| XGBoost: 13 features | 0.844 | 0.623 | 0.474 | 0.440 | 0.479 | 0.452 |
| XGBoost: 28 features | 0.872 | 0.666 | 0.558 | 0.517 | 0.534 | 0.466 |

![Test ROC AUC and AP comparison](plots/03_final_ranking.png)

MaxEnt with all 64 variables has the strongest observed test AUC/AP. Reducing the inputs did not improve test AUC for logistic regression, RF or MaxEnt. XGBoost is an exception: 28 variables have higher observed test AUC than 64, although 64 has higher validation AUC. The sizeable validation-to-geographic-test gaps indicate limited transfer to this held-out area.

The individual `13_best_` figures display the variant with the **highest observed test AUC within each algorithm**, as explicitly chosen for the retrospective comparison: Logistic 64, RF 64, MaxEnt 64 and XGBoost 28. This is a display choice informed by test results, not an independently validated model-selection procedure. Hyperparameters and cutoffs themselves remain validation-selected.

![Selected MaxEnt ROC and precision-recall curves](plots/13_best_maxent_01_curves.png)

For MaxEnt 64, lowering the cutoff from 0.5 to about 0.293 increases test recall **0.444 → 0.843** and F1 **0.513 → 0.592**, but precision drops **0.608 → 0.456** and background false positives increase **224 → 786**. Test TSS also falls **0.261 → 0.202** despite optimisation on validation. A lower cutoff therefore has a measurable cost; improvement on validation does not guarantee improvement in every test metric.

![Observed MaxEnt test sample and predictions at both cutoffs](plots/13_best_maxent_02_test.png)

Map colours distinguish observed background/presence and prediction outcomes. TP means presence found, FN presence missed, FP background flagged and TN background classified as background. MaxEnt's logistic output is used as a model score here; it is not established as a calibrated occurrence probability.

## Figure directory: what each file shows

All **33 current PNGs** are in one [plots/](plots/) folder. The continuous national map also has a [vector PDF for the article](plots/15_lithuania_survey_priorities.pdf), with labels sized for two panels across the text width. No HTML gallery or separate report folders are required.

| File or pattern | Contents | Generated by |
|---|---|---|
| `00_inva_occurrences.png` | INVA presence-polygon representatives used in the paper; no GBIF overlay | Optional occurrence-map block in `Filtering_and_plotting.R` |
| `01_data_01_climate.png` | Climate/elevation boxplots by label | `Data_analysis.R` |
| `01_data_02_climate_distributions.png` | Climate distribution overlap | `Data_analysis.R` |
| `01_data_03_distances.png` | Road, waterway and settlement distances | `Data_analysis.R` |
| `01_data_04_land_cover.png` | Land-cover fractions | `Data_analysis.R` |
| `01_data_05_group_differences.png` | Standardised presence/background differences | `Data_analysis.R` |
| `01_data_06_monthly_differences.png` | Monthly climate differences | `Data_analysis.R` |
| `01_data_07_correlations.png` | Predictor correlations | `Data_analysis.R` |
| `01_data_08_sample_counts.png` | Label counts | `Data_analysis.R` |
| `02_train_test_area.png` | Geographic train/test split | `Final_analysis.R` |
| `03_final_ranking.png` | Test AUC/AP ranking, with winners highlighted | `Final_analysis.R` |
| `04_final_fixed_threshold.png` | Test classification metrics at 0.5 | `Final_analysis.R` |
| `05_final_tuned_threshold.png` | Test classification metrics at validation-selected cutoffs | `Final_analysis.R` |
| `06_final_threshold_cost.png` | Metric gains/losses after cutoff optimisation | `Final_analysis.R` |
| `07_final_curves.png` | ROC/PR curves for all four algorithms and three input sets | `Final_analysis.R` |
| `08_final_logistic_test.png` | Logistic test outcomes: three sets × two cutoffs | `Final_analysis.R` |
| `09_final_forest_test.png` | RF test outcomes: three sets × two cutoffs | `Final_analysis.R` |
| `10_feature_selection.png` | Correlation/MI selection diagram | `Variable_selection.R` |
| `10_final_maxent_test.png` | MaxEnt test outcomes: three sets × two cutoffs | `Final_analysis.R` |
| `11_final_validation_thresholds.png` | Validation TSS versus classification cutoff | `Final_analysis.R` |
| `12_final_xgboost_test.png` | XGBoost test outcomes: three sets × two cutoffs | `Final_analysis.R` |
| `13_best_{logistic,forest,maxent,xgboost}_01_curves.png` | Four individual ROC/PR figures with AUC/AP | `Final_analysis.R` |
| `13_best_{logistic,forest,maxent,xgboost}_02_test.png` | Four individual observed/fixed/tuned test maps | `Final_analysis.R` |
| `14_importance_forest.png` | Top 12 predictors: native RF Gini importance | `Final_analysis.R` |
| `14_importance_xgboost.png` | Top 12 predictors: native XGBoost Gain | `Final_analysis.R` |
| `15_lithuania_survey_priorities.png` | Full continuous suitability beside the map with model-sample cells masked | Final block of `Final_analysis.R` |
| `16_lithuania_threshold_comparison.png` | Strict (0.5) and more sensitive (validation-selected) classification of unused cells | Final block of `Final_analysis.R` |

### Native feature importance only

Importance is calculated only for the selected **RF 64** and **XGBoost 28** models, using `randomForest::importance(type = 2)` and `xgboost::xgb.importance()`. For XGBoost, CORINE dummy-column Gain is summed back into the original land-cover variable. There is **no importance code or figure for logistic regression or MaxEnt**.

![Selected XGBoost native Gain importance](plots/14_importance_xgboost.png)

Gini and Gain have different scales; do not compare their numbers across algorithms. Correlated predictors can share importance, and split-based measures can favour variables with more possible splits. These charts describe the fitted models, not causal environmental effects. Changing the classification cutoff does not change native importance.

Method references: [randomForest importance](https://search.r-project.org/CRAN/refmans/randomForest/html/importance.html), [XGBoost importance](https://xgboost.readthedocs.io/en/latest/r_docs/R-package/docs/reference/xgb.importance.html).

## Accessing the saved numbers

```r
results <- readRDS("data/processed/model_results.rds")
names(results)  # Twelve model variants

# MaxEnt with all 64 original variables:
maxent <- results[["07_maxent_64"]]
maxent$threshold_scores       # Both cutoffs and all test metrics
maxent$tuning$best            # Selected hyperparameters
maxent$features               # Exact original input-variable names
maxent$cell_id                # Test-cell IDs, aligned with the next vector
maxent$probability            # Saved test scores
maxent$validation_probability # Scores used for parameter/cutoff selection

# Full native importance tables, not just the plotted top 12:
results[["05_random_forest_64"]]$importance$values
results[["16_xgboost_28"]]$importance$values
```

The results cache also retains searched parameter grids, split IDs, cutoffs, validation labels and dataset identity checks. It stores evaluation results rather than deployment-ready fitted model objects. No extra Excel or text result reports are generated. If the dataset, split or predictor list no longer matches the cache, the final script stops rather than silently mixing experiments.


## Final maps: suitability and field-survey priorities

The **last, isolated block** of `Final_analysis.R` creates **two separate wide figures**, each containing two maps side by side. There is no 2 × 2 layout. The earlier experiments, `model_results.rds`, split definitions, variable selection and the 30 earlier figures remain unchanged.

Both figures use **one MaxEnt model with all 64 predictors**, refitted on **all 11,256 cells of the unchanged historical model sample**, including the previous train, validation and test cells. The selected settings remain LQPH feature classes, `regmult = 0.5` and 50 hinge knots. There is no new parameter search. The earlier test metrics describe the earlier experimental model, **not an independent evaluation of this all-data mapping model**.

The tracked `data/processed/prediction_grid.rds` contains 65,014 national grid cells with coordinates and the original 64 environmental inputs; it contains no occurrence labels. The mapping block verifies that all model-cell coordinates and input values agree with the historical CSV. Predictions are calculated in batches of 2,000 cells using logistic output with clamping.

### 1. Continuous suitability: full and masked maps

The first figure compares the same continuous scores on the same 0–1 colour scale:

- **Left — all usable cells:** predictions for 64,522 cells, including all 11,256 cells used to fit this mapping model. It shows the full spatial surface, not an independent accuracy check.
- **Right — outside the model sample:** predictions for 53,266 previously unused cells; the 11,256 model-sample cells are masked in grey. This view focuses attention on predictions beyond the fitting sample.
- **Both panels:** 492 cells are pale grey and unscored: 477 have missing inputs, and 15 have CORINE classes absent from the model sample (333 and 521). No arbitrary replacement category is used.

There is **no classification cutoff** in this first figure. Burgundy represents higher relative suitability. It does not establish current infestation, predict the timing of future spread or provide calibrated occurrence probabilities. “Outside the model sample” also does not necessarily mean never surveyed or lacking known records.

![Continuous MaxEnt suitability: full national surface and predictions outside the model sample](plots/15_lithuania_survey_priorities.png)

### 2. Survey priorities: stricter and more sensitive cutoffs

The second figure applies **two classification cutoffs to the same unused-cell score vector**, rather than fitting two different models:

- **Left — stricter:** a cell is flagged when its score is at least **0.5**.
- **Right — more sensitive:** a cell is flagged at the **previously validation-selected cutoff, approximately 0.293**. The exact saved cutoff is used, not the rounded display value.
- **Burgundy:** flagged for survey; **blue:** below the cutoff; **grey:** used model-sample cells; **pale grey:** no prediction. Used cells stay grey in both panels.

| Cutoff | Flagged unused cells | Share of 53,266 eligible cells |
|---|---:|---:|
| 0.5 | 4,859 | 9.12% |
| Approximately 0.293 | 18,970 | 35.61% |

The more sensitive setting adds **14,111 candidate cells**. These counts describe the map coverage, not measured prediction accuracy.

The lower cutoff highlights more candidate locations and therefore increases the field-survey workload. Extra flagged cells are not proven infestations or measured false positives: no independent outcome labels are available for this map comparison. The cutoff is transferred from the earlier validation experiment; it is **not reoptimised on all-data training labels**, and its earlier precision/recall values cannot be treated as measured performance of this all-data refit.

The separate `data/processed/lithuania_suitability.rds` cache stores full-grid scores and provenance locally and is ignored by Git. Version 2 includes predictions at used cells for the full-surface panel. Its compatibility checks cover the historical CSV, national grid, predictor list, selected parameters and MaxEnt version. If absent or incompatible, only this mapping model is refitted; both figures then reuse its scores. Both PNGs are committed for viewing without running R.

![Unused-cell survey priorities at strict and more sensitive classification cutoffs](plots/16_lithuania_threshold_comparison.png)
