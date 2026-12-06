# Childhood anaemia prediction in the Nigeria Demographic and Health Surveys

This repository reproduces the comparison of ridge logistic regression and a probability random forest trained in the Nigeria 2018 Demographic and Health Survey (DHS) and evaluated in the 2024 survey. The main specification is in `original/`. The prespecified primary performance measure was the paired difference in Brier scores. The two rounds use a common legacy haemoglobin endpoint for de facto children aged 6–59 months with valid measurements in selected households.

The analysis in `sensitivity/` is a post-hoc amendment undertaken after inspecting the 2024 outcomes. It removes breastfeeding status and its missingness indicator and uses a checked penalty path for ridge optimisation. The two specifications have distinct interpretation. The sensitivity reads the original cluster folds, fits the development models in 2018 and evaluates their frozen predictions in 2024 without recalibration. Both analyses include a threshold-only sensitivity outcome; the distinct revised haemoglobin classification is available in 2024.

## Required inputs

Obtain authorised access to the four SPSS recodes through [The DHS Program](https://dhsprogram.com/data/available-datasets.cfm). Under an input directory, place each extracted PR (household member) and KR (children’s) file under its corresponding year. A complete directory contains `data/unpacked/2018/NGPR7BSV/NGPR7BFL.SAV`, `data/unpacked/2018/NGKR7BSV/NGKR7BFL.SAV`, `data/unpacked/2024/NGPR8BSV/NGPR8BFL.sav` and `data/unpacked/2024/NGKR8BSV/NGKR8BFL.sav`. The loader accepts upper- and lower-case file extensions. Each year needs exactly one SPSS file of each recode type.

For the state maps, place the [DHS subnational boundary packages](https://spatialdata.dhsprogram.com/boundaries/) under `shape files/` in the input directory. Name the two ZIP files with prefixes `Nigeria 2018 DHS` and `Nigeria 2024 DHS`. Both archives must include the 37 `shstate` units.

## Software and computation

The recorded environment used R 4.6.1, glmnet 5.2, ranger 0.18.0, survey 4.5, data.table 1.18.6.1, haven 2.6.0, Matrix 1.7-6, jsonlite 2.0.0, INLA 26.08.07, ggplot2 4.0.4, sf 1.1-3, spdep 1.4-3, ggrepel 0.9.8, svglite 2.2.2 and ragg 1.5.2. The scripts use tidyselect, a Cairo-capable R graphics build and Python 3 (standard library). Installation instructions for INLA are available from [R-INLA](https://www.r-inla.org/download-install). The random forest uses two threads. The seed used in both runs is 20261203.

From the repository root in a fresh shell, set `DHS_PROJECT_ROOT` to the absolute path of the input directory, or keep the inputs in the checkout itself. The first command is a two-wave descriptive audit. The next two commands perform the analyses. Each needs its own fresh output directory. External testing is enabled explicitly. The sensitivity must follow the original analysis so its saved fold assignment can be reused.

```sh
Rscript original/02_childhood_anaemia.R --mode=audit --output=results/audit
Rscript original/02_childhood_anaemia.R --mode=run --evaluate-2024=true --bootstrap=1000 --spatial=true --output=results/original
Rscript sensitivity/02_childhood_anaemia.R --mode=run --evaluate-2024=true --bootstrap=1000 --spatial=true --fold-source=results/original --output=results/sensitivity
Rscript verification/check_original.R
```

The two main entry scripts and their helper files preserve the original source code and the code snapshot from the completed sensitivity run. Each entry script has its own helpers. The original implementation generates 2018 cluster folds locally; the SHA-256 digest of the original `development_psu_folds.csv` was `b6d5b487d84357044ad965450fb94f3e68f4a169a3375a97756a646198d35f40`. This file can be checked with `shasum -a 256 results/original/development_psu_folds.csv` on macOS. Its absence from this distribution keeps survey cluster identifiers in the authorised analysis environment. The verification script recomputes paired validation contrasts from the saved joint bootstrap draws and checks the 2024 predictions against the saved original model. It also writes the two-wave covariate and linkage audit, constant-prediction Brier benchmarks and stored spatial diagnostics for the original specification.

The output includes cluster-held-out and zone-held-out performance in 2018, temporal validation and outcome-definition sensitivity in 2024, calibration, uncertainty and state maps of prevalence. Bootstrap replicates resample survey clusters within strata and condition on the fitted predictions. For the sensitivity, review `ridge_fit_diagnostics.csv`, the bootstrap success fractions and inference-release columns. Incomplete survey records, survey-derived fold identifiers, model objects and local output tables belong in the authorised working environment.

## Rendering the manuscript figures

The figure scripts read aggregate CSV tables produced by the two analyses. They also work with copies of those tables on a computer without survey microdata or fitted models. The first command writes Figures 1–3 as PDF and PNG files. The second writes the two supplementary map panels with year-specific prevalence and pointwise confidence intervals. The journal supplement also includes a separate title and legend page. The two boundary arguments are paths to the appropriate survey archives, in 2018 and 2024 order. The map script additionally uses the R package cowplot.

```sh
Rscript figures/main_figures.R results/original results/sensitivity results/figures
Rscript figures/state_maps.R results/original "shape files/Nigeria 2018 DHS.zip" "shape files/Nigeria 2024 DHS.zip" results/figures/Supplementary_Map_Panels.pdf
```

For Figures 1–3 the original input directory must contain `cohort_stages_2018.csv`, `cohort_stages_2024.csv`, `external_2024_calibration.csv` and the four evaluation tables `development_cluster_cv.csv`, `development_leave_zone_out.csv`, `external_2024.csv` and `external_2024_threshold_shift.csv`. The sensitivity input directory needs the four evaluation tables. The maps read `standardised_anaemia_2018.csv` and `standardised_anaemia_2024.csv` from the original directory. Boundary archives are supplied separately by authorised users. The map colours share a 30–90% scale across years. Both panels label 36 states and the Federal Capital Territory.
