# Notebooks, re-running and tests

*Back to the [README](../README.md).*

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
| `15_mito_age_adjustment` | Mitochondrial age vs batch, cell composition and mtDNA share (adjustment ladder, gain over extended covariates); is the training effect just more mitochondria (amount-blind models)? |
| `16_interventions_metformin_nr` | Every model on every sample of two more studies: MASTERS (GSE157585, older adults' resistance training ± metformin, plus young adults) and nicotinamide riboside vs placebo (GSE133261); third young-vs-old validation; replication of the training effect; pathway signatures vs ageing |
| `17_pooled_training_living_model` | Living-muscle mitochondrial model across three cohorts (leave-one-cohort-out); both training studies pooled (meta-analysis, effect moderators); metformin vs placebo at pathway level |
| `18_rat_training_vs_sedentary` | MoTrPAC per-animal muscle (gastrocnemius, vastus lateralis): trained vs sedentary control rats scored with the human living-muscle model; dose-response |
| `19_conformal_age_ranges` | Conformal prediction: calibrated age-bracket ranges per person (four methods, nested CV, coverage per bracket); transfer to five living cohorts; recalibration on living data |
| `20_sarcopenia_and_function` | Four sarcopenia cohorts: sarcopenic vs healthy (age-adjusted, meta-analysis), low mass vs low function, strength and walking, leave-one-cohort-out classification, pathway signatures vs ageing |
| `21_bed_rest_inactivity` | 5-day bed rest (young, older; muscle-loss susceptibility) and 35-day bed rest with or without exercise: per-person change in mitochondrial age, pathway signatures |
| `22_fibre_type_and_evidence_map` | Fibre-type score (type I vs type II markers) in every dataset; ageing, training, rats, bed rest and sarcopenia with and without it; pooled training effect fibre-adjusted; evidence map of all contrasts on one standardised scale |
| `23_longterm_training_immobilisation` | Two Affymetrix studies put on the RNA-seq scale (per-sample quantile mapping): years of endurance training in young and older adults (GSE9103) and 48 h / 14 days of leg immobilisation (GSE14901); fibre adjustment; pathway signatures |
| `24_cell_type_deconvolution` | Single-nucleus references (muscle ageing atlas; GSE167186 as a check): seven cell types, calibrated NNLS deconvolution of every bulk dataset, validation on held-out-donor mixtures; every contrast re-tested adjusted for type I share and non-muscle share |
| `25_specification_curve` | Every combination of 8 mitochondrial models, 3 adjustments (none, fibre score, deconvolution) and the training / inactivity studies; joint permutation test; which choices matter |
| `26_alcohol_liver_disease` | Three public human liver cohorts (GSE142530, GSE167308, GSE28619): alcohol-related liver disease vs healthy liver at MitoPathway level, compared with the ageing and exercise signatures; sample-label permutation test, FDR |
| `27_alcohol_mtdna_mr` | Mendelian randomization: alcohol consumption (Evangelou 2019) -> blood mtDNA copy number (Chong 2022). IVW, MR-Egger, weighted median; with and without the ADH region; leave-one-out. Data streamed by `scripts/fetch_mr_data.py` |
| `28_activity_mtdna_mr` | Mendelian randomization: physical activity (accelerometer, Klimentidis 2018; self-reported MVPA and leisure screen time, Wang 2022) -> blood mtDNA copy number (Chong 2022). Three instrument thresholds, IVW, MR-Egger, weighted median, leave-one-out, 17q21 sensitivity. Data streamed by `scripts/fetch_mr_activity.py` |
| `29_scoring_tool` | Validation of the command-line tool (`python -m mitoage.tool`) on raw public files against notebook 21, and sample sizes for trials with mitochondrial age as the endpoint |
| `30_prospective_test` | Pre-registered prospective test of the tool on GSE28422 (resistance training, young and 84-year-old adults): predictions committed before the data were downloaded, then scored as specified |
| `31_screen_public_studies` | The tool, unchanged, on 12 unseen public muscle RNA-seq studies (disuse, drugs and other exposures, training methods, Friedreich's ataxia, frailty): ranking by share of the older − young gap, FDR, a young-vs-older positive control. Loaders and contrasts in `src/mitoage/screen.py` |
| `32_shap_explanations` | SHAP (exact linear explainer) for the GTEx muscle classifier (pathways), the living-muscle model (genes, specific pathways) and the training change in older adults |
| `33_autoencoder` | Autoencoder (scikit-learn MLP, 728 → 256 → 8 → 256 → 728) trained on GTEx muscle without labels: reconstruction vs PCA, young-vs-old AUC from the 8-number code (nested), what the units track, transfer to living muscle and the training change (10-seed ensemble) |
| `34_pool_autoencoder` | The autoencoder trained on 3,257 public muscle RNA-seq samples from 76 GEO studies (GEO's uniform NCBI counts; pool built by `scripts/build_geo_pool.py`, `src/mitoage/geo_pool.py`): compression vs PCA by held-out study, age read-out on GTEx, living cohorts, and the GTEx model against recorded age inside 13 pooled studies |
| `35_living_exact_age` | Ridge regression on exact age, trained on 20 living-muscle studies from the GEO pool plus GSE164471 (21 studies, 431 adults; under-18s excluded) (one profile per person, within-study centred age) and scored leave one study group out on 14 studies; comparison with the GTEx and living classifiers; the final model on GSE97084 and MASTERS. Saved as `models/living_exact_age_ridge.joblib` |
| `36_all_genes_exact_age` | Notebook 35's leave-one-study-out ridge with all expressed genes (GEO counts re-read for the same people), without MitoCarta, and 30 random 728-gene sets; GTEx all-genes classifier as comparator; the all-genes model on GSE97084 and MASTERS. Saved as `models/living_exact_age_ridge_all_genes.joblib` |

Tables go to `results/tables/`, figures to `results/figures/`. Each notebook ends with a
**Reading the results** section summarising its findings.

**Web page:** `uv run python scripts/export_web_data.py` writes `web/data.js` from the result tables and refits the
small explorer / guess-the-age models; open `web/index.html` in a browser.

**Runtime:** notebook 02 with all models and all feature sets is the slow one (all-genes
models with ~15k features). For a first pass set `FEATURE_SETS = ["pathways", "mito_genes"]`
or a shorter `MODELS` list in its settings cell.

## Re-run everything, and tests

```bash
bash scripts/run_all.sh            # unit tests, notebooks 01-32 (+ DESeq2 step), web data, number check; about 3.5 hours
FROM=09 bash scripts/run_all.sh    # resume from a later notebook
uv run pytest -q tests              # unit tests only (seconds, no data needed)
```

The tests use small synthetic data and check that the leakage-safe transformers learn from training samples only,
that splits never put one donor on both sides, the ordinal age model, the bootstrap, the death-type joint test,
the scorer's input handling, the conformal coverage guarantee, the array-to-RNA-seq quantile mapping and the
calibrated deconvolution.
