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
- `data/raw/external/gse164471/`: GEO **GSE164471** (GESTALT, Tumasian et al. 2021), gene counts of vastus lateralis
  from 53 healthy adults aged 22-83 (second external cohort for the muscle scorer, notebook 08).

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
| `08_scorer_and_second_cohort` | Reusable saved muscle scorer (`models/`); reproduces notebook 07; second external cohort GSE164471 (ages 22-83): age-group AUC, correlation with age, by sex |
| `09_mitochondrial_age_estimate` | Age estimate from mitochondrial genes only, all donors 20-79: ordinal logistic vs ridge, elastic net, SVR, boosting (nested CV); death-type check; compression; living muscle; driving pathways |
| `10_mito_age_robustness` | Why the mitochondrial age transfers poorly to GSE164471 (normalisation variants, within-cohort signal, gene-trend agreement, living-trained models); bias correction and mitochondrial age gap; bootstrap CIs |
| `11_tissues_in_step` | Do a donor's tissues share their mitochondrial age gap? Pairwise correlations adjusted for death type, sample quality and technical batch; different-batch check; shared donor-level factor |
| `12_training_and_mito_age` | Does 12 weeks of training lower mitochondrial age (GSE97084, pre/post)? GTEx-trained and living-muscle-trained mitochondrial age models, paired tests per arm and age group |
| `13_sex_differences` | Mitochondrial age in men and women: pooled vs sex-specific models, accuracy by sex, per-gene age trends vs a same-sex split-half ceiling |
| `14_repeated_splits` | Stability of model rankings over 5 random CV splits: mitochondrial age models and young-vs-old classifiers (linear vs random forest / LightGBM) |

Tables go to `results/tables/`, figures to `results/figures/`. Each notebook ends with a
**Reading the results** section summarising its findings.

**Web page:** `uv run python scripts/export_web_data.py` writes `web/data.js` from the result tables and refits the
small explorer / guess-the-age models; open `web/index.html` in a browser.

**Runtime:** notebook 02 with all models and all feature sets is the slow one (all-genes
models with ~15k features). For a first pass set `FEATURE_SETS = ["pathways", "mito_genes"]`
or a shorter `MODELS` list in its settings cell.

## Re-run everything, and tests

```bash
bash scripts/run_all.sh            # unit tests, notebooks 01-14 (+ DESeq2 step), web data; about 3.5 hours
FROM=09 bash scripts/run_all.sh    # resume from a later notebook
uv run pytest -q tests              # unit tests only (seconds, no data needed)
```

The tests use small synthetic data and check that the leakage-safe transformers learn from training samples only,
that splits never put one donor on both sides, the ordinal age model, the bootstrap, the death-type joint test and
the scorer's input handling.

## Using the muscle age-group scorer on new data

`models/` holds GTEx skeletal-muscle classifiers (young 20-39 vs old 60-79) fitted on all GTEx muscle donors
(`uv run python scripts/fit_scorers.py` refits them; needs the GTEx data).

```python
from mitoage import scoring
scorer = scoring.load_scorer("models/gtex_muscle_skeletal_all_genes.joblib")   # or _mito_genes / _pathways
out = scoring.score_samples(tpm, scorer)   # tpm: samples x gene symbols, TPM or log2(TPM+1)
```

External validation on living vastus lateralis (never used in training):

| Scorer | GSE97084, 18-30 vs 65-80 | GSE164471, 20-39 vs 60-79 | GSE164471, ρ with age (22-83) |
| --- | --- | --- | --- |
| all genes | 1.00 | 0.95 (0.87-1.00) | 0.65 |
| MitoCarta genes | 0.98 | 0.82 (0.66-0.96) | 0.41 |
| pathway scores | 0.82 | 0.72 (0.53-0.89) | 0.21 (n.s.) |

Use `score` to rank samples or compare groups within one dataset. Absolute scores and `p_old` shift between labs, so
they are not individual probabilities. The score rises up to about age 60 and then flattens: it separates young from
older adults, it is not an age clock. Validated for skeletal muscle only; it did not detect change after 12 weeks of
training (notebook 07).

## Design choices

- **Target:** open-access GTEx gives age in 10-year brackets only → binary young vs old (main),
  3 groups and bracket-midpoint regression (secondary).
- **Leakage-safe:** gene filter, pathway z-scores, scaling, PCA and the model sit in one sklearn
  `Pipeline`; CV refits them per fold.
- **Splits:** 20% of donors held out per tissue; model selection by 5-fold `StratifiedGroupKFold`
  grouped by donor; identical folds for every model.
- **Baselines:** majority class and a covariates-only model (sex, death type, RIN, ischemic time).
  The key number is the **gain over covariates** (paired, same folds), plus the same task within ventilator donors,
  without ventilator donors (train on ventilator, test on the rest) and with young/old matched 1:1 within each death type.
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
`robust.py` (batch fields, cell-composition and mtDNA-share covariates),
`scoring.py` (fit / save / apply the GTEx muscle age-group scorer to new data),
`mitoclock.py` (ordinal mitochondrial age model, within-sample normalisation, bias correction, donor bootstrap).

`scripts/`: `download_data.sh`, `gse97084_deseq2.R` (paired DESeq2), `export_web_data.py` (web page data),
`download_motrpac_standard_da.R` (fallback export), `fit_scorers.py` (refit the saved scorers in `models/`).

## Limitations

- Age in 10-year brackets only; post-mortem tissue (the muscle age signal does transfer to living muscle, notebook 07).
- Death type is strongly linked to both age and pathway scores; adjusted for, and checked within ventilator donors.
- Cell-type composition and mitochondrial content change with age; adjusting for them removes most per-pathway
  age effects outside artery and halves the exercise-vs-ageing correlations (signs kept).
- Heart: small young test set, inconclusive. Lung's age signal is specific to ventilator donors (a model trained on
  ventilator donors does not transfer to other donors, notebook 06); skin's per-pathway age effects depend on them too,
  though skin prediction transfers. Other tissues transfer well (MitoCarta genes AUC 0.77-0.98).
- Mitochondrial pathways are co-regulated, so single exercise-vs-ageing correlations are not significant against a
  sample-level null; the evidence is the consistent direction across independent datasets (8 of 9).
- Rat vs human, young rats vs ageing humans, gastrocnemius vs vastus lateralis; MoTrPAC n = 5 per sex and time point;
  human training arms n = 7-11.
- All results are associations, not causal effects.
