# Mitochondrial ageing signatures (GTEx) vs exercise (MoTrPAC, human training studies)

Final project, KSE · Machine Learning for Bioinformatics.

**Questions**
1. Can mitochondrial gene programmes predict a donor's age group (young 20–39 vs old 60–79)?
2. Which MitoCarta pathways carry the signal, and in which tissues?
3. Do pathway scores and the age signal differ by sex and death type (Hardy scale)?
4. Does endurance training (MoTrPAC, rat) move the same pathways in the opposite direction to ageing?
5. Does the same hold for human training, and does inactivity look like ageing?
6. Are the results robust to batch, cell composition, mitochondrial content, tuning and an external cohort?

## Setup (once)

```bash
cd ~/AnnaProjects/ml-final-proj-mito-ageing
uv sync                      # creates .venv with all dependencies
uv sync --extra boost        # optional: XGBoost + LightGBM (on macOS may need: brew install libomp)
```

Notebook 05 also needs R with Bioconductor `DESeq2` (`BiocManager::install("DESeq2")`).

## Data (once, ~1–1.5 GB)

Run in your own Terminal (needs internet). zsh does not accept `# comments` after commands, so paste commands without them:

```bash
bash scripts/download_data.sh
```

Downloads GTEx v8 open-access annotations + per-tissue gene TPM (7 tissues), MitoCarta3.0
(genes + 149 MitoPathways), MoTrPAC rat endurance-training transcriptomics and two human
skeletal-muscle exercise datasets:

- `data/raw/motrpac/standard_da/TRNSCRPT_<TISSUE>_DA.rda` + `RAT_TO_HUMAN_GENE.rda`: main-paper
  results (GitHub data package `MotrpacRatTraining6moData`), the **primary** exercise comparison.
- `data/raw/motrpac/TRNSCRPT_timeweise_dea.RData` (Zenodo 10.5281/zenodo.8382114): mitochondria-paper
  results **adjusted for mitochondrial content** (covariates `mt_reads` / cardiolipin), used to ask
  whether exercise changes mitochondria beyond their amount.

- `data/raw/human_exercise/gse97084/`: GEO **GSE97084** (Robinson et al. 2017), raw gene counts of vastus lateralis
  biopsies from 52 young (18-30) and older (65-80) adults before/after 12 weeks of HIIT, resistance or combined training.
- `data/raw/human_exercise/metamex/`: **MetaMEx** (Pillon et al. 2020) per-study statistics for aerobic and
  resistance training and inactivity.

Then run the GSE97084 differential expression once (writes `data/processed/gse97084_deseq2.csv`):

```bash
Rscript scripts/gse97084_deseq2.R
```

If the GitHub files fail, `Rscript scripts/download_motrpac_standard_da.R` exports the same tables (needs R).

## Run

```bash
uv run jupyter lab
```

Run the notebooks in order:

| Notebook | What it does |
| --- | --- |
| `01_data_check_and_eda` | Metadata checks, donors per age/sex/death type, confounding, PCA, t-SNE, clustering, Isolation Forest QC |
| `02_age_classification` | Young vs old per tissue: every course model × 3 feature sets, donor-grouped CV, hold-out test, pathway permutation importance; 3-group and age-regression checks |
| `03_sex_and_death_type` | Pathway ~ age + sex + death type + RIN + ischemic time (OLS, FDR); age×sex; age effect within death categories; pooled mixed model |
| `04_motrpac_exercise_vs_ageing` | Rat→human ortholog mapping, pathway median logFC per tissue/sex/week, correlation with GTEx ageing direction, mito-content-adjusted comparison, gene-permutation test |
| `05_human_exercise_vs_ageing` | Human muscle training (GSE97084 own DESeq2 run; MetaMEx random-effects meta-analysis) and inactivity vs GTEx ageing, living-muscle ageing check, rat vs human training agreement. Needs `Rscript scripts/gse97084_deseq2.R` first (R + DESeq2) |
| `06_robustness_batch_composition` | Covariate ladder: + batch (centre, exonic rate, batch dates), + cell-composition marker scores, + mtDNA transcript share. Re-checks pathway associations, prediction gain, ventilator-only prediction and exercise-vs-ageing |
| `07_tuning_and_external_validation` | Nested CV with hyperparameter and threshold tuning; GTEx muscle classifier applied to living muscle (GSE97084); does training change the model's age score |

Tables go to `results/tables/`, figures to `results/figures/`. Each notebook ends with a
**Reading the results** section summarising its findings.

**Web page:** `uv run python scripts/export_web_data.py` writes `web/data.js` from the result tables and refits the
small explorer / guess-the-age models; open `web/index.html` in a browser.

**Runtime:** notebook 02 with all models and all feature sets is the slow one (all-genes
models with ~15k features). For a first pass set `FEATURE_SETS = ["pathways", "mito_genes"]`
or a shorter `MODELS` list in its settings cell.

## Design choices

- **Target:** open-access GTEx gives age in 10-year brackets only → binary young vs old (main),
  3 groups and bracket-midpoint regression (secondary).
- **Leakage-safe:** gene filter, pathway z-scores, scaling, PCA and the model sit in one sklearn
  `Pipeline`; CV refits them per fold.
- **Splits:** 20% of donors held out per tissue; model selection by 5-fold `StratifiedGroupKFold`
  grouped by donor; identical folds for every model.
- **Baselines:** majority class and a covariates-only model (sex, death type, RIN, ischemic time).
  The key number is the **gain over covariates** (paired, same folds), plus the same task within ventilator donors.
- **Robustness:** extended covariates (centre, exonic rate, batch dates, cell-composition marker scores,
  mtDNA transcript share), nested-CV tuning, external validation on living muscle (GSE97084), and
  sample-level permutation nulls for exercise-vs-ageing correlations.
- **Feature sets:** all expressed genes · MitoCarta genes · MitoPathway scores.

## Models (from lectures 2–6)

Classification: majority baseline, logistic regression (L2, L1, elastic net), PCA + logistic,
KNN, SVM (linear, polynomial, RBF), decision tree, bagging, random forest, gradient boosting,
histogram GBM, XGBoost, LightGBM (optional), MLP, stacking (out-of-fold).

Regression check: OLS, ridge, lasso, elastic net, Huber, median (quantile) regression, PLS, PCR,
spline additive model (GAM-style), Gaussian process, KNN, SVR, tree, bagging, random forest,
gradient boosting, histogram GBM, XGBoost, LightGBM, MLP.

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
`robust.py` (batch fields, cell-composition and mtDNA-share covariates).

`scripts/`: `download_data.sh`, `gse97084_deseq2.R` (paired DESeq2), `export_web_data.py` (web page data),
`download_motrpac_standard_da.R` (fallback export).

## Limitations

- Age in 10-year brackets only; post-mortem tissue (the muscle age signal does transfer to living muscle, notebook 07).
- Death type is strongly linked to both age and pathway scores; adjusted for, and checked within ventilator donors.
- Cell-type composition and mitochondrial content change with age; adjusting for them removes most per-pathway
  age effects outside artery and halves the exercise-vs-ageing correlations (signs kept).
- Heart: small young test set, inconclusive; lung and skin age effects depend on ventilator donors.
- Mitochondrial pathways are co-regulated, so single exercise-vs-ageing correlations are not significant against a
  sample-level null; the evidence is the consistent direction across independent datasets (8 of 9).
- Rat vs human, young rats vs ageing humans, gastrocnemius vs vastus lateralis; MoTrPAC n = 5 per sex and time point;
  human training arms n = 7-11.
- All results are associations, not causal effects.
