# Heracleum sosnowskyi in Lithuania

R scripts for preparing spatial data and exploring the environmental conditions associated with recorded Sosnowsky's hogweed presence in Lithuania.

## Files

- `Data_installation.R` downloads occurrence records and environmental datasets into `data/`.
- `Filtering_and_plotting.R` builds the 1 km modelling table at `data/processed/model_table.csv` and saves maps to `maps/`.
- `Data_analysis.R` produces the eight final analysis figures in `plot/` as 300 dpi PNG files. Re-running it replaces these files.
- `Modeling_setup.R` prepares the modelling data and saves it to `data/processed/model_setup.rds`:
  - selects 13 predictors: 15 candidates are chosen by ecological meaning (monthly climate variables duplicate the bioclim variables; `land_cover_clc` is represented by the `lc_fraction_*` columns), then one variable is removed from each pair with Spearman |rho| > 0.8: `elevation_m` (keeps annual mean temperature, rho = -0.84) and `lc_fraction_agriculture` (keeps forest fraction, rho = -0.84);
  - assigns 5 spatial cross-validation folds by 20 × 20 km block (`fold`), so models are tested on areas they were not trained on;
  - assigns 5 random folds (`fold_random`) for comparison, which usually overestimate performance because neighbouring cells are similar.

  All model scripts load `model_setup.rds`, so every model uses the same predictors and folds. The file is not in the repository; run `Modeling_setup.R` to create it (the result is the same each time, `set.seed(42)`).
- `hogweed.Rproj` opens the project in RStudio.

Downloaded data and generated outputs are not included in the repository, except `data/processed/model_table.csv` and `data/processed/predictor_columns.txt`.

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
                   "jsonlite", "DBI", "RSQLite", "foreign"))
```

Run the scripts in this order from the project folder:

```r
source("Data_installation.R")
source("Filtering_and_plotting.R")
source("Data_analysis.R")
source("Modeling_setup.R")
```

The download step requires internet access and retrieves large geospatial datasets (see Data version above). `data/processed/model_table.csv` is included in the repository, so you can skip the first two scripts and run only `Data_analysis.R` and `Modeling_setup.R`. Running `Data_installation.R` on a fresh copy downloads current data, and `Filtering_and_plotting.R` then overwrites `model_table.csv` with a different table.

The analysis compares recorded presence with sampled background cells. Background cells are not confirmed absences; the 3:1 sampling ratio does not estimate species prevalence.
