# Mitochondrial ageing signatures (GTEx) vs exercise (MoTrPAC, human training studies)

Final project, KSE · Machine Learning for Bioinformatics.

**Questions**
1. Can mitochondrial gene programmes predict a donor's age group (young 20–39 vs old 60–79)?
2. Which MitoCarta pathways carry the signal, and in which tissues?
3. Do pathway scores and the age signal differ by sex and death type (Hardy scale)?
4. Does endurance training (MoTrPAC, rat) move the same pathways in the opposite direction to ageing?
5. Does the same hold for human training, and does inactivity look like ageing?
6. Are the results robust to batch, cell composition, mitochondrial content, tuning and an external cohort?
7. Can mitochondrial genes estimate age itself, across all adults? Does that "mitochondrial age" respond to training,
   move together across a person's tissues, or differ between men and women?
8. How precise is one person's mitochondrial age? Does it track sarcopenia and physical function, and does
   inactivity (bed rest) raise it?
9. Do years of training, or two weeks of immobilisation, show the same picture? Do the results survive a proper
   cell-type adjustment with a single-nucleus reference, and do they depend on the analysis choices?

## Key findings

**Age group from mitochondria (notebooks 02, 06, 07, 14).**
- Mitochondrial programmes separate young (20–39) from old (60–79) donors in every tissue: held-out AUC 0.84–0.92
  with pathway scores in five tissues. Heart is inconclusive.
- The signal is not death type. Young donors mostly died on a ventilator, but expression still beats covariates:
  - within ventilator donors only;
  - when trained on ventilator donors and tested on all others;
  - when young and old are matched 1:1 on death type (covariates alone fall to AUC 0.44–0.56; MitoCarta genes reach
    0.70–0.93).
- Lung is the exception: its signal is specific to ventilator donors.
- Simple linear models win, stably across 5 random splits and after nested tuning. Random forest and boosting are
  never better.

**Which pathways (notebooks 03, 06).**
- Death type affects most pathways in muscle, heart, artery and lung.
- After adjusting for cell composition and batch, per-pathway age effects hold firmly only in artery.
- Pooled across tissues (mixed model), 14 of 114 pathways change with age.

**Exercise against ageing (notebooks 04, 05, 06).**
- Rat endurance training and human training move muscle mitochondrial pathways against the ageing direction:
  9 of 10 independent signatures (sign test p = 0.011, notebook 16), while inactivity looks like ageing.
- Each single study is weak against a sample-level null, and the overlap roughly halves after adjusting for
  composition and mitochondrial content.

**Living muscle (notebooks 07, 08).**
- The GTEx muscle classifier works on living biopsies from two independent cohorts: all genes AUC 0.95–1.00,
  MitoCarta genes 0.82–0.98.

**Mitochondrial age (notebooks 09–18).**
- An ordinal model on about 1,000 MitoCarta genes estimates age from 20 to 79 better than guessing:
  - artery 6.7 years error (3.1 better, 95% CI 2.4–3.8);
  - muscle 7.5 (2.2 better);
  - skin 8.0 (1.8 better);
  - not significant in heart.
- It survives death-type and covariate checks, including batch, cell composition and mtDNA share (keeps 62–80% of
  its age slope; MitoCarta genes still add 1.6–2.8 years in artery, muscle and skin, notebook 15). It is compressed
  towards the middle, and the whole transcriptome is 1–1.5 years more accurate.
- It transfers best between living cohorts: living muscle shares a mitochondrial ageing pattern that post-mortem
  GTEx only partly matches.
- **12 weeks of training moved older adults' mitochondrial age 32–37% of the way to young adults'** (two independent
  models, p < 0.001; no untrained control group in that study). The whole-transcriptome classifier did not move. The shift is in
  the *composition* of the mitochondrial programme, not just more mitochondria: models blind to total mitochondrial
  amount still show −23% to −47% (notebook 15). **It replicates** in an independent trial (MASTERS, resistance
  training, placebo arm: −25% to −31%, FDR ≤ 0.002, notebook 16). With metformin the drop is somewhat smaller (not
  significant), and an NAD⁺ precursor (nicotinamide riboside) changes nothing.
- A third living cohort (MASTERS: 21 young vs 36 older adults) confirms the models: mitochondrial age and the MitoCarta
  classifier separate them at AUC 1.00.
- A **living-muscle model trained across cohorts** transfers far better than GTEx: leave-one-cohort-out AUC 0.91–1.00,
  and ρ 0.67 with exact age in GSE164471 (GTEx model 0.41). Saved as `models/living_muscle_mito_combined.joblib`.
- **Pooled across both training studies**, older adults' mitochondrial age fell by 30% of the older−young gap (95% CI
  22–37%, no heterogeneity), more than in young adults and less with HIIT; sex made no difference (notebook 17).
- **Metformin** pushes the mitochondrial programme against the training response and towards the ageing direction
  (ρ −0.68 and +0.67 across pathways, permutation p = 0.04 and 0.003), although no single pathway stands out.
- **Rats with a sedentary control group** (MoTrPAC per-animal data): the human living-muscle model scores trained rats
  as younger than sedentary controls in both leg muscles (vastus lateralis d −0.83, FDR 0.008; 8 weeks d −1.0 to −1.3).
  This is the project's only training study with a randomised sedentary control (notebook 18). The closest human
  evidence: a small randomised bed-rest study, exercise vs none during bed rest (notebook 21), and a non-randomised
  comparison of trained and sedentary older adults (notebook 23).
- A person's tissues share their mitochondrial age gap (ρ about 0.2 after adjusting for death type, sample quality
  and batch; one shared factor carries 37.5% of the variance vs 23% by chance).
- Men and women show the same mitochondrial ageing pattern.

**Precision, clinical value and inactivity (notebooks 19–22).**
- **Calibrated age ranges (conformal prediction).** Within GTEx, calibrated 90% ranges contain the true bracket for
  90–92% of donors, while the model's own probabilities manage only 73–86%. The honest ranges are wide (about 3.5 of
  6 brackets), and they do not transfer to living people: coverage is 18–62%, and recalibrating or training on living
  cohorts does not give a usable individual age. **The estimate ranks people within a cohort; it does not give a
  reliable age for one person.**
- **Sarcopenia and function** (four cohorts, 57 sarcopenic and 115 healthy older people): sarcopenic men look
  clearly older only in Singapore (living model d = 1.06, p < 0.001). Pooled: d = 0.45, p = 0.08. Strength and
  walking point the expected way but are not significant, and a model does no better than age at recognising
  sarcopenia in a new cohort.
- **Bed rest raises mitochondrial age.** 5 days raised older adults' mitochondrial age by 27% of the cohort's
  older−young gap (living model, FDR 0.02). In a controlled 35-day study, bed rest alone raised it and bed rest with exercise lowered it;
  the arms differ by about 8 years on the GTEx models (p = 0.01–0.02, FDR 0.09). This mirrors training, also in the
  amount-blind model.
- **Not fibre type (notebook 22).** Slow (type I) fibres carry more mitochondria than fast ones, and the fibre mix
  shifts with age, training and disuse. Adding a fibre-type score barely changes the ageing separation or the
  training effect: the pooled effect in older adults is −31% of the older−young gap raw and −29% fibre-adjusted.
  Part of the short-term bed-rest effect is the known shift to fast fibres. An **evidence map** puts every study on
  one scale: all training rows point younger, all bed-rest rows without exercise point older.

**Long-term training, immobilisation, cell types and analysis choices (notebooks 23–25).**
- **Years of endurance training** (GSE9103, about 10 people per group, Affymetrix arrays put on the RNA-seq scale):
  older trained people score about 10 years younger on GTEx mitochondrial age than older sedentary people (p = 0.003),
  58% of the sedentary older−young gap (95% CI 29–87%; living model 54%). Young trained and sedentary people do not
  differ, and trained older people still look older than young ones. The whole-transcriptome model sees no training
  difference, so it sits in the mitochondrial programme. Cross-sectional: self-selection cannot be excluded.
- **Two weeks of leg immobilisation** (GSE14901, 24 young adults) raise GTEx mitochondrial age by 5.2 years (dz 1.16,
  p < 0.001), about 30% of the older−young gap; the living model already rises after 48 hours. Pathways move along
  the ageing direction (ρ = 0.80, p = 0.001).
- **Cell-type deconvolution** with a single-nucleus reference (the human skeletal muscle ageing atlas: 87,181
  nuclei, 13 donors aged 15–75, 7 cell types; checked against GSE167186) estimates each sample's type I share and
  non-muscle share. Adjusting for both leaves the ageing separation in place and makes the pooled training effect
  slightly larger (−37% of the gap on GTEx mitochondrial age, 95% CI −55% to −19%). Training raises the non-muscle
  share (new capillaries); inactivity shifts muscle towards fast fibres, which explains part of the short-term bed-rest
  effect but not the 14-day immobilisation effect.
- **The result does not depend on the analysis choices (notebook 25).** A specification curve runs every combination
  of 8 mitochondrial models × 3 adjustments × 3 training studies: 88% of 72 training analyses point younger, 61% are
  significant, 1% significant the other way (joint permutation p = 0.001). Inactivity: 79% of 96 point older
  (p = 0.001). Only the pathway-averaged models are weak.
- **Lifelong activity and blood mtDNA copy number (notebook 28).** A Mendelian randomization, the closest open
  human design to a randomised exercise trial, finds no effect: per SD of accelerometer-measured activity +0.014
  (95% CI −0.052 to +0.080), of self-reported leisure-time activity +0.025, of screen time +0.003 (all p ≥ 0.65).
  This concerns the *amount* of mitochondrial DNA in blood; the training effect in muscle was in the programme's
  composition, not its amount.
- **A pre-registered prospective test (notebook 30).** Before downloading GSE28422 (resistance training, 12 old
  adults aged about 84 and 16 young), we committed a prediction (`prereg/30_gse28422_prediction.md`): training
  lowers the old adults' score by d −0.8, about 30% of the older−young gap. Observed: d −0.71, −31% (confirmed;
  not significant on its own, one-sided p = 0.08, as the 47% power anticipated). The positive control held (AUC
  0.87–0.91); the prediction that young adults change less failed (young −40%).

All results are associations in open-access data with age in 10-year brackets; see Limitations.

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
- `data/raw/motrpac/per_animal/`: MoTrPAC per-animal normalised RNA-seq of gastrocnemius and vastus lateralis, plus
  phenotypes (notebook 18).
- `data/raw/interventions/`: GEO **GSE157585** (MASTERS trial: older adults, 14 weeks resistance training with
  metformin or placebo, plus 21 young adults) and **GSE133261** (nicotinamide riboside vs placebo crossover, 12 older
  men), notebook 16.
- `data/raw/external/gse164471/`: GEO **GSE164471** (GESTALT, Tumasian et al. 2021), gene counts of vastus lateralis
  from 53 healthy adults aged 22-83 (second external cohort for the muscle scorer, notebook 08).
- `data/raw/sarcopenia/`: GEO **GSE111016 / GSE111010 / GSE111006** (Migliavacca et al. 2019; sarcopenic and healthy
  older men in Singapore, Jamaica, Hertfordshire) and **GSE167186** (Perez et al. 2022; young, old healthy and
  sarcopenic men with strength and walking tests), notebooks 19–20.
- `data/raw/inactivity/`: GEO **GSE113165** (5-day bed rest, young and older adults) and **GSE186045** (35-day bed
  rest with or without exercise) and **GSE14901** (Abadi et al. 2009; 24 young adults, leg immobilised 48 h and
  14 days, Affymetrix arrays), notebooks 21 and 23.
- `data/raw/prospective/GSE28422/`: GEO **GSE28422** (Raue et al. 2012; resistance training in young and old adults,
  Affymetrix arrays), the pre-registered test of notebook 30.
- `data/raw/longterm/`: GEO **GSE9103** (Lanza et al. 2008; young and older adults, sedentary or endurance-trained
  for years, Affymetrix arrays), notebook 23. `data/raw/external/gpl570/`: the array's probe-to-gene table.
- `data/raw/external/muscle_ageing_atlas/`: the human skeletal muscle ageing atlas (Kedlian et al. 2024, single
  cells and nuclei, 2 GB), the main cell-type reference of notebook 24.
- `data/raw/sarcopenia/GSE167186/snrna/`: the 17 single-nucleus count matrices (10x) of GSE167186, the check
  reference of notebook 24 (3 donors are deep enough to use).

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

Tables go to `results/tables/`, figures to `results/figures/`. Each notebook ends with a
**Reading the results** section summarising its findings.

**Web page:** `uv run python scripts/export_web_data.py` writes `web/data.js` from the result tables and refits the
small explorer / guess-the-age models; open `web/index.html` in a browser.

**Runtime:** notebook 02 with all models and all feature sets is the slow one (all-genes
models with ~15k features). For a first pass set `FEATURE_SETS = ["pathways", "mito_genes"]`
or a shorter `MODELS` list in its settings cell.

## Re-run everything, and tests

```bash
bash scripts/run_all.sh            # unit tests, notebooks 01-30 (+ DESeq2 step), web data, number check; about 3.5 hours
FROM=09 bash scripts/run_all.sh    # resume from a later notebook
uv run pytest -q tests              # unit tests only (seconds, no data needed)
```

The tests use small synthetic data and check that the leakage-safe transformers learn from training samples only,
that splits never put one donor on both sides, the ordinal age model, the bootstrap, the death-type joint test,
the scorer's input handling, the conformal coverage guarantee, the array-to-RNA-seq quantile mapping and the
calibrated deconvolution.

## Score your own muscle study (command-line tool)

`src/mitoage/tool.py` turns the project into a readout for muscle studies: it ranks people within a study and
follows change within a person (notebook 29 validates it on raw public files).

```bash
# every sample, plus each person's change and a summary per group (and between two groups)
uv run python -m mitoage.tool score counts.csv --samples sheet.csv --subject subject --time time \
    --before pre --after post --group arm --out results/my_study

# sample size: from one of this project's observed effects, from your own effect size, or the reverse
uv run python -m mitoage.tool power --preset "12-14 weeks of training, older adults"   # 9 people
uv run python -m mitoage.tool power --design two-arms --effect 0.6                    # 45 per arm
uv run python -m mitoage.tool power --design paired --n 12                            # detectable dz 0.89
```

- **Input:** a table with genes in rows (gene symbols or Ensembl IDs) and samples in columns; raw counts, TPM or
  log2(TPM + 1), detected automatically. The sample sheet's first column holds the same sample names.
- **Output:** `scores.csv` (living-muscle model and GTEx mitochondrial age per sample), `changes.csv` (per person),
  `summary.csv` (mean change, 95% CI, effect size, p, and the change as a share of the older−young gap in
  independent living cohorts) and `summary.txt` in words.
- **Guardrails:** inputs with under 80% of the model genes are refused, and every result carries the limits:
  scores are compared only within one study; they are not a person's age or a sarcopenia test; skeletal muscle only.
- `scripts/build_tool_reference.py` rebuilds the shipped reference files (`models/gene_lengths.tsv.gz`,
  `models/tool_reference.json`) from the result tables.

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
older adults, it is not an age clock. Validated for skeletal muscle only; this classifier did not detect change after
12 weeks of training (notebook 07), unlike the mitochondrial age models below (notebook 12).

**Mitochondrial age models** (`models/mitoage_muscle_*.joblib`, written by notebook 09): GTEx muscle, MitoCarta genes
or pathway scores, ordinal or ridge; `pipeline.predict` gives an age estimate in years. Apply them through
`scoring.prepare(tpm, model)` for gene alignment. Their absolute level shifts between labs and they are compressed
towards the middle, so compare samples within one dataset (e.g. before vs after an intervention). For living muscle,
notebook 10 shows a model trained on living biopsies transfers better.

## Design choices

- **Target:** open-access GTEx gives age in 10-year brackets only → binary young vs old (main),
  3 groups and bracket-midpoint regression (secondary); the mitochondrial age estimate (notebooks 09–14) models all
  brackets 20–79 with an ordinal model.
- **Report:** `report/report.md` is the main report (about 9 pages: questions, data, methods, results, discussion,
  limitations, conclusions); `report/appendix.md` is the detailed write-up of every analysis (notebooks 01–30), cited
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

## Limitations

- Age in 10-year brackets only; post-mortem tissue (the muscle age signal does transfer to living muscle, notebook 07).
- Death type is strongly linked to both age and pathway scores; adjusted for, and checked within ventilator donors.
- Cell-type composition and mitochondrial content change with age; adjusting for them removes most per-pathway
  age effects outside artery and halves the exercise-vs-ageing correlations (signs kept).
- Heart: small young test set, inconclusive. Lung's age signal is specific to ventilator donors (a model trained on
  ventilator donors does not transfer to other donors, notebook 06); skin's per-pathway age effects depend on them too,
  though skin prediction transfers. Other tissues transfer well (MitoCarta genes AUC 0.77-0.98).
- Mitochondrial pathways are co-regulated, so single exercise-vs-ageing correlations are not significant against a
  sample-level null; the evidence is the consistent direction across independent datasets (9 of 10).
- Rat vs human, young rats vs ageing humans, gastrocnemius vs vastus lateralis; MoTrPAC n = 5 per sex and time point;
  human training arms n = 7-24; bed-rest groups n = 6-19; sarcopenia cohorts have 4-24 cases.
- Mitochondrial age is compressed towards the middle (about 0.3 estimated years per true year); its absolute level
  shifts between labs, and GTEx's mitochondrial ageing pattern only partly matches living muscle (notebook 10).
- The human training effect comes from two before/after studies (GSE97084, MASTERS); no human *training* study had
  a randomised untrained control group. The controlled evidence comes from rats (trained vs sedentary, scored with a
  human model; notebook 18), from a small randomised bed-rest study (exercise vs none during bed rest, 13 people;
  notebook 21), and from a non-randomised comparison of trained and sedentary older adults (GSE9103; notebook 23);
  "younger" describes the muscle's mitochondrial programme, not the person.
- The shared mitochondrial age gap across tissues may be a donor-level mitochondrial state (fitness, body composition,
  agonal duration) rather than a rate of ageing; open-access GTEx cannot separate them.
- Calibrated per-person age ranges hold only for data like the calibration set; across laboratories the
  individual age is not reliable (notebook 19), so the estimate is for ranking and within-person change.
- Cell-type shares come from a nuclear reference of intercostal, not leg, muscle and are calibrated per dataset, so
  they rank samples within a dataset but are not absolute proportions (notebook 24). Years of training
  (GSE9103) is a cross-sectional comparison of about 10 people per group, on arrays.
- All results are associations, not causal effects.
