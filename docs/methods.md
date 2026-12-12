# Design choices, models and code

*Back to the [README](../README.md).*

## Design choices

- **Target:** open-access GTEx gives age in 10-year brackets only → binary young vs old (main),
  3 groups and bracket-midpoint regression (secondary); the mitochondrial age estimate (notebooks 09–14) models all
  brackets 20–79 with an ordinal model.
- **Report:** `report/report.md` is the main report (about 9 pages: questions, data, methods, results, discussion,
  limitations, conclusions); `report/appendix.md` is the detailed write-up of every analysis (notebooks 01–32), cited
  from the main report as "Appendix §4.x".
- **Leakage-safe:** gene filter, pathway z-scores, scaling, PCA and the model sit in one sklearn
  `Pipeline`; CV refits them per fold.
- **Splits:** 20% of donors held out per tissue; model selection by 5-fold `StratifiedGroupKFold`
  grouped by donor; identical folds for every model.
- **Baselines:** majority class and a covariates-only model (sex, death type, RIN, ischemic time).
  The key number is the **gain over covariates** (paired, same folds), plus the same task within ventilator donors,
  without ventilator donors (train on ventilator, test on the rest) and with young/old matched 1:1 within each death type.
- **Robustness:** extended covariates (centre, exonic rate, batch dates, cell-composition marker scores,
  mtDNA transcript share), nested-CV tuning, external validation on living muscle (GSE97084), and
  sample-level permutation nulls for exercise-vs-ageing correlations, donor-level bootstrap CIs, and 5 repeated
  random CV splits for model rankings.
- **Feature sets:** all expressed genes · MitoCarta genes · MitoPathway scores.

## Models (from lectures 2–6)

Classification: majority baseline, logistic regression (L2, L1, elastic net), PCA + logistic,
KNN, SVM (linear, polynomial, RBF), decision tree, bagging, random forest, gradient boosting,
histogram GBM, XGBoost, LightGBM (optional), MLP, stacking (out-of-fold).

Mitochondrial age: ordinal (cumulative-logit) logistic regression over the age brackets, ridge, elastic net,
RBF SVR, histogram gradient boosting; residual age gap; donor bootstrap.

Regression check: OLS, ridge, lasso, elastic net, Huber, median (quantile) regression, PLS, PCR,
spline additive model (GAM-style), Gaussian process, KNN, SVR, tree, bagging, random forest,
gradient boosting, histogram GBM, XGBoost, LightGBM, MLP.

Explanation: permutation importance, coefficient stability across folds, SHAP (exact linear explainer).

Exploration (L4–L5): PCA, t-SNE, K-means, Ward hierarchical, DBSCAN, Isolation Forest.
Statistics (L2–L3): OLS with FDR, mixed-effects (random intercept per donor).

Not used, with reason: polynomial/symbolic/survival/Poisson regression (wrong target type),
MARS (no maintained Python package; spline model covers the idea), CNN/RNN/Transformers/foundation
models (no image or sequence input).

## Code

`src/mitoage/`: `config.py` (paths, tissues), `io.py` (loaders), `labels.py` (targets),
`features.py` (leakage-safe transformers), `modeling.py` (model zoo, pipelines, CV, importance),
`explore.py` (unsupervised), `stats.py` (associations), `motrpac.py` (rat exercise data),
`human_exercise.py` (GSE97084 + MetaMEx loaders, random-effects meta-analysis, permutation nulls),
`robust.py` (batch fields, cell-composition and mtDNA-share covariates),
`scoring.py` (fit / save / apply the GTEx muscle age-group scorer to new data),
`mitoclock.py` (ordinal mitochondrial age model, within-sample normalisation, bias correction, donor bootstrap),
`interventions.py` (MASTERS and nicotinamide riboside loaders),
`cohorts.py` (sarcopenia, bed-rest and Affymetrix array loaders; quantile mapping onto the RNA-seq scale),
`conformal.py` (conformal prediction sets for the ordinal age model), `tool.py` (command-line scoring and
sample-size tool), `deconv.py` (single-nucleus reference,
calibrated cell-type deconvolution).

`scripts/`: `download_data.sh`, `gse97084_deseq2.R` (paired DESeq2), `export_web_data.py` (web page data),
`download_motrpac_standard_da.R` (fallback export), `fit_scorers.py` (refit the saved scorers in `models/`),
`run_all.sh` (tests + all notebooks + web data + number check), `check_numbers.py` (checks that key numbers quoted
in this README, the report and its appendix match `results/tables/`). `tests/`: unit tests (pytest), run on every push by GitHub
Actions (`.github/workflows/tests.yml`).

**Not used:** CALERIE calorie-restriction muscle RNA-seq. The public Dryad release (doi:10.5061/dryad.pzgmsbcxh)
has only per-gene summaries (mean, SD, median, range of counts) for each time point, pooled over the calorie-restriction
and control arms. There are no per-sample values and no split by arm. Per-sample data needs an application to the NIA
Aging Research Biobank, including IRB approval.
