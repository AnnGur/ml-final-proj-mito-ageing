# Mitochondrial ageing signatures in human tissues, and how exercise relates to them

*Final project · Machine Learning for Bioinformatics, KSE. This is the main report; every section is expanded in the
appendix (`report/appendix.md`, cited as "Appendix §4.x"). Code, notebooks and result tables: this repository
(`notebooks/01`–`32`, `results/`). Interactive summary: `web/index.html`. Archived code and data products:
[doi:10.5281/zenodo.25054002](https://doi.org/10.5281/zenodo.25054002).*

## Abstract

We asked whether the expression of genes encoding mitochondrial proteins (MitoCarta3.0) carries information about age
in human tissue, whether that signal survives the strong confounding of age with death circumstances in post-mortem
data (GTEx v8, seven tissues, about 800 donors), and how exercise and inactivity relate to it.

Young (20–39) and old (60–79) donors can be told apart from mitochondrial features in every tissue (held-out AUC
0.84–0.92 with pathway scores in five tissues), and the signal survives four tests against death type, which alone
predicts age group with AUC 0.73–0.81. An ordinal model on about 1,000 MitoCarta genes estimates age better than
guessing in artery (error 6.7 years, 3.1 better), muscle (7.5, 2.2 better) and skin (8.0, 1.8 better), and a version
trained on living muscle separates older from young adults in new cohorts (AUC 0.91–1.00).

Exercise moves the muscle mitochondrial programme against the ageing direction (8 of 9 independent human signatures). In
older adults, 12–14 weeks of training moved mitochondrial age about a third of the way to young adults (pooled −30%,
95% CI 22–37%), a change in the programme's composition rather than the amount of mitochondria. Years of training go with about half the gap closed; bed rest and immobilisation move
muscle the other way within days. The training effect survives fibre-type and single-nucleus cell-type adjustment and
88% of 72 alternative analyses (joint p = 0.001), and a pre-registered test on an unseen study reproduced its size
(d −0.71, predicted −0.8). The estimate is not an individual age clock (calibrated ranges span about 3.5 of 6 brackets
and fail across laboratories), but as a within-study endpoint about 9–10 people detect the effects seen here; it is
packaged as a command-line tool. All findings are associations in open data.

## 1. Questions

1. Do mitochondrial gene programmes carry information about age, beyond how GTEx donors died?
2. Can they become an age estimate that works in living people, and how precise is it for one person?
3. Does exercise move the programme towards the young pattern, and inactivity towards the old?
4. Do the answers survive composition checks, alternative analysis choices and a test written before the data were
   seen? What is the estimate useful for?

Extensions (alcohol, Mendelian randomization, sex, tissues) are summarised in §4.8.

## 2. Data

| Source | Content | Use |
|---|---|---|
| GTEx v8 (open access) | Gene TPM for seven tissues, 226–803 donors per tissue; sex, 10-year age bracket, death type, sample quality and batch | Training and confounding analyses |
| MitoCarta3.0 | 1,136 mitochondrial protein genes, 149 pathways | Features |
| Living muscle, 12 human studies (GEO) | Vastus lateralis: ageing cohorts (GSE164471, MASTERS), training (GSE97084, MASTERS, GSE9103), a supplement (GSE133261), bed rest (GSE113165, GSE186045), immobilisation (GSE14901), sarcopenia (GSE111016/10/06, GSE167186) | External validation; interventions |
| MetaMEx | Human exercise and inactivity meta-analysis statistics | Exercise signatures |
| Muscle ageing atlas | 87,181 single nuclei, 13 donors aged 15–75 | Cell-type deconvolution |
| GSE28422 | Resistance training, 16 young and 12 old adults (arrays) | Pre-registered test |
| GEO muscle pool | 3,257 muscle RNA-seq samples from 76 GEO studies, re-aligned by GEO with one pipeline | Autoencoder; age test; exact-age model trained on living muscle |

Appendix §2 lists every dataset with sample sizes.

## 3. Methods

**Models without leakage.** Expression as log2(TPM + 1); three feature sets (all genes, MitoCarta genes, pathway
scores). Filtering, feature construction, scaling and the model sit in one scikit-learn pipeline refitted inside every
fold. 20% of donors are held out per tissue; model selection uses donor-grouped 5-fold CV, tuning nested CV. Seventeen
classifiers were compared (linear models, SVMs, trees, boosting, MLP, stacking). For age itself, an ordinal
(cumulative-logit) model over the six age brackets. An autoencoder (a neural network trained without labels) tests
whether a compressed mitochondrial representation still carries age.

**Confounding.** The key quantity is the gain of mitochondrial features over a covariates-only model (sex, death type,
RIN, ischemic time) on the same folds, plus prediction within ventilator donors, transfer from ventilator donors to
others, 1:1 matching on death type, and a covariate ladder adding batch, cell-composition scores and mtDNA share.

**External scoring.** GTEx models are applied unchanged to living muscle. A living-muscle model (young vs older, on
within-sample-centred MitoCarta genes) is trained across living cohorts and always scored leave-one-cohort-out, so no
study is scored by a model that saw it. Before/after changes are expressed as dz and as a share of the cohort's
older−young gap; studies are pooled by random-effects meta-analysis. Pathway signatures are compared with the GTEx
ageing direction by Spearman ρ with sample-level permutation nulls. Arrays are put on the RNA-seq scale one sample at
a time by quantile mapping.

**Robustness.** A fibre-type marker score and single-nucleus deconvolution (type I share, non-muscle share; per-dataset
calibration) enter every contrast as covariates. A specification curve runs 8 models × 3 adjustments × all studies,
with a sign-flip permutation test across them. Split conformal prediction gives calibrated age ranges. For GSE28422,
predictions and decision rules were committed before the data were downloaded.

## 4. Results

### 4.1 In GTEx, age is tangled with how donors died
63–82% of young donors died on a ventilator, against 23–42% of old donors. Death type explains 40% of the first
principal component in muscle, against 1.5% for age, and shifts most mitochondrial pathways. Sex, death type, RIN and
ischemic time alone predict age group with AUC 0.73–0.81, so every result below is judged against covariates
(Appendix §4.1).

### 4.2 Mitochondrial programmes predict age group beyond death type
On held-out donors, pathway scores reach AUC 0.84–0.92 and beat covariates alone in muscle (0.93 vs 0.84), artery
(0.94 vs 0.81), adipose, lung and skin. The signal survives every death-type test:

| Test | Covariates alone | Mitochondrial features |
|---|---|---|
| Ventilator donors only | 0.51–0.61 | MitoCarta genes 0.73–0.92 |
| Trained on ventilator donors, tested on all others | — | artery 0.98, muscle 0.89, skin 0.89; lung 0.62 |
| Young and old matched 1:1 on death type | 0.44–0.56 | MitoCarta genes 0.70–0.93 |

Lung is the exception: its signal exists only in ventilator donors. Linear models win: in nested CV linear models
won 17 of 18 comparisons, and random forest and LightGBM were never first across repeated splits. Single-pathway effects are fragile (they vanish
under batch and composition adjustment outside artery), so the evidence is in the programme as a whole
(Appendix §4.2–4.4).

![Best AUC per tissue and feature set](../results/figures/02_best_auc_heatmap.png)

### 4.3 A mitochondrial age estimate, and its transfer to living muscle
Across all donors aged 20–79 the ordinal model was the best mitochondrial model in every tissue:

| Tissue | Error (years) | Better than guessing (95% CI) | ρ with age |
|---|---|---|---|
| Artery | 6.7 | **3.1** (2.4–3.8) | 0.68 |
| Muscle | 7.5 | **2.2** (1.6–2.8) | 0.60 |
| Skin | 8.0 | **1.8** (1.2–2.4) | 0.57 |

It keeps 62–80% of its age slope after adjustment for death type, batch, nine cell-composition scores and mtDNA share,
but it is compressed towards middle age and 1–1.5 years less accurate than a whole-transcriptome model. In living
muscle, the GTEx pattern transfers only partly; a model trained on living cohorts transfers well (leave-one-cohort-out
AUC 0.91–1.00; ρ 0.67 with exact age in GSE164471) (Appendix §4.6–4.7, §4.10).

### 4.4 Exercise moves the programme towards young
- **Pathways.** Human training opposes the GTEx muscle ageing direction (MetaMEx aerobic ρ −0.45; trained arms of
  GSE97084 −0.28 to −0.64); across independent human signatures the direction repeats in 8 of 9 (p = 0.020).
  Inactivity goes with ageing (ρ +0.68).
- **Mitochondrial age.** Twelve weeks of training moved older adults 32% and 37% of the way to young adults' baseline
  on two independent models (GSE97084); 14 weeks of resistance training replicated it in the MASTERS placebo arm (25–31%
  in all five mitochondrial models). Pooled, scored only by models that never saw each study: **−30% of the older−young
  gap (95% CI −37 to −22%)**.
- **Not just more mitochondria.** Mean MitoCarta expression barely changed, and models blind to the total amount still
  show the shift (−23% to −47%): training changes the programme's composition.
- **Drugs and supplements.** Metformin pushes the training response back towards the older pattern (ρ −0.68 against
  training); nicotinamide riboside does nothing (Appendix §4.5, §4.8–4.10).

![Pooled training effect](../results/figures/17_pooled_training_effect.png)

### 4.5 Disuse, and years of training
- **Bed rest raises it within days.** Five days raised older adults' score by dz +1.02 (+27% of the older−young gap,
  FDR 0.02). In a randomised 35-day study, bed rest alone raised it and exercise during bed rest prevented the rise: the
  arms ended **7.6 years** apart on GTEx mitochondrial age (p = 0.02).
- **Immobilisation.** Fourteen days of leg immobilisation in young adults added 5.2 years (dz 1.16), and the pathways
  moved along the ageing direction (ρ = 0.80).
- **Years of training.** Older adults who had trained for years scored about 10 years younger than sedentary peers:
  **58% of the sedentary older−young gap** (95% CI 29–87%), cross-sectional and about 10 people per group (Appendix
  §4.11, §4.13).

### 4.6 Do the results hold up?
- **Fibre type and cell composition.** Slow fibres carry more mitochondria, and ageing, training and disuse change the
  mix. Adjusting for a fibre-type score leaves the pooled training effect at −29%; adjusting for type I share and
  non-muscle share from a single-nucleus atlas makes it slightly larger, **−37%** of the older−young gap on GTEx
  mitochondrial age (95% CI −55% to −19%). Part of the short-term bed-rest effect is the known shift to fast fibres
  (Appendix §4.12, §4.14).
- **Every study on one scale.** On the evidence map, every training comparison points younger (two studies, four
  groups) and every bed-rest comparison without exercise points older.
- **Analysis choices.** Of 72 combinations of model, adjustment and study, 88% point younger, 61% are significant and
  1% significant the other way (joint permutation test p = 0.001; inactivity: 79% of 96 point older). Only
  pathway-averaged models are weak (Appendix §4.15).
- **A pre-registered test.** Before downloading GSE28422 (resistance training in 84-year-olds), we committed a
  prediction. The positive control held (AUC 0.87–0.91), and training lowered the old adults' score by d −0.71 and 31%
  of the gap, against −0.8 and −30% predicted. On its own it is not significant (one-sided p = 0.08), as the 47% power
  of the design anticipated; the prediction that young adults change less failed (Appendix §4.21).

![Evidence map](../results/figures/22_evidence_map.png)

![Specification curves](../results/figures/25_specification_curve.png)

### 4.7 What the estimate is for
- **Not an age for one person.** Calibrated (conformal) 90% ranges contain the true bracket for 90–92% of GTEx donors
  but span about 3.5 of the 6 brackets, and in living cohorts from other laboratories their coverage falls to 18–62%.
- **Not a sarcopenia test.** Sarcopenic men look clearly older only in one of four cohorts (pooled d = 0.45,
  p = 0.08), and the model recognises sarcopenia no better than age.
- **A within-study endpoint.** It ranks people within a study and follows change within a person. Packaged as a
  command-line tool (`python -m mitoage.tool`), it reproduces the bed-rest results from GEO's raw files, and with the
  effects seen here a study needs 9 people for training in older adults, 9 for immobilisation, 10 for 5 days of bed
  rest, or 44 per arm to compare two randomised arms (80% power) (Appendix §4.11, §4.20).
- **A screen of unseen studies.** Applied unchanged to 12 public muscle studies no model had seen, the tool finds the
  young−older gap inside a new study (−122% of the reference gap) and ranks exposures consistently: every one of 7
  disuse contrasts looks older (median +39%), training and reloading look younger (median −47%), and most drugs and
  other exposures show no measurable shift at their sample sizes (Appendix §4.22).
- **What the models rely on (SHAP).** The living-muscle score is spread over many genes (the top 20 of 729 carry
  about 10%), and so is the training shift: 44 of 47 older adults moved towards young, with no small gene set
  responsible (Appendix §4.23).
- **A neural network that never saw age.** An autoencoder compresses the 728 MitoCarta genes into 8 numbers without
  labels. Those 8 numbers separate young from old GTEx donors as well as PCA does (AUC 0.82; all genes 0.91), and
  its strongest unit tracks death on a ventilator, not age. Trained only on GTEx, it moves older adults towards young
  after training (18 of 23 and 18 of 24 people) but not with metformin (12 of 23). It confirms the results; it does
  not beat the linear models (Appendix §4.24). Trained instead on 3,257 public muscle samples from 76 GEO studies,
  it still does not beat PCA and its code carries less age (AUC 0.76), because those studies vary mainly in what they
  were about. The pool did give a new external test: the GTEx model on all 728 MitoCarta genes rises with recorded
  age in **13 of 13** unseen studies (638 adult samples, pooled ρ 0.41) (Appendix §4.25).
- **Exact age in living people.** A ridge regression trained on the exact ages of 431 adults in 21 living-muscle
  studies, scored on each study left out, ranks people by age at pooled ρ 0.66 (14 of 14 studies; GTEx model 0.53) with
  7.6 years of error against 11.0 for guessing; other linear models tie and non-linear ones do worse. All genes lower
  the error to 6.6 years (ρ 0.73), but so do the genes outside MitoCarta alone, and random sets of 728 muscle genes
  do slightly better than the mitochondrial ones (Appendix §4.27). It estimates older adults about 9 years younger after training,
  including with metformin (Appendix §4.26).

![Sample size with mitochondrial age as the endpoint](../results/figures/29_sample_size.png)

### 4.8 Extensions in brief
- **Tissues move together.** A donor's tissues share their deviation from the age-expected profile (ρ about 0.2 after
  adjustment; one factor carries 37.5% of the variance against 23% by chance) (Appendix §4.16).
- **Men and women** show the same mitochondrial ageing pattern (Appendix §4.17).
- **Alcohol.** Alcohol-related liver disease has a reproducible mitochondrial signature but no consistent link to ageing
  or exercise, and a Mendelian randomization of alcohol on blood mtDNA copy number is not robust without the ADH
  region (Appendix §4.18).
- **Physical activity, genetically.** A Mendelian randomization finds no effect of activity on blood mtDNA copy number
  (accelerometer +0.014 per SD, 95% CI −0.052 to +0.080), consistent with training changing the composition, not the
  amount, of the muscle programme (Appendix §4.19).

## 5. Discussion

**What the data support.** Mitochondrial gene expression carries an age signal in artery, muscle and skin that
survives every confounder check available in open GTEx, and in muscle it is present in living people. Training moves
the muscle programme towards a younger state, consistently across human studies, by about a third of the
young–old difference in 12–14 weeks; disuse moves it the other way within days, and exercise during bed rest prevented
that. The effect is not fibre type or cell composition, does not depend on one analysis choice, and its size was
reproduced in a pre-registered test.

**What they do not support.** Claims about single pathways outside artery; an individual or clinical age clock; a
sarcopenia marker; conclusions for heart and lung; and strong causal claims in humans: no human training study had a
randomised untrained control group. The controlled evidence comes from a small randomised bed-rest study and a
non-randomised comparison of trained and sedentary adults. "Younger" describes the muscle's mitochondrial programme,
not the person.

**Methodological lessons.** In GTEx any age model must be judged against covariates, above all death type;
gene-label permutation is far too optimistic for co-regulated pathways; with a few hundred donors, regularised linear
models are hard to beat, and a neural network (an autoencoder) only matched PCA; and stating a prediction before
seeing the data is cheap and informative.

## 6. Limitations

- **Data:** age in 10-year brackets; post-mortem tissue; open-access covariates only.
- **Confounding:** death type, composition and mitochondrial content are linked to age, so adjusted results may remove
  real biology and are conservative.
- **Mitochondrial age:** compressed; its absolute level shifts between laboratories.
- **Interventions:** small studies (7–24 people per training arm, 6–19 per bed-rest group); no randomised untrained
  human control; years of training is cross-sectional; cell-type shares come from a nuclear reference of intercostal
  muscle and only rank samples within a study.
- **Analysis history:** many analyses were added after earlier results; the specification curve and the pre-registered
  test address this, but effect sizes from later notebooks should be read as exploratory.

Appendix §6 gives the full list.

## 7. Conclusions

1. Mitochondrial gene programmes distinguish young from old human tissue beyond death circumstances and sample
   quality, most clearly in artery, muscle and skin, and in living muscle too.
2. A mitochondrial age estimate is modest but robust within GTEx, and a living-muscle version transfers across
   laboratories as a ranking.
3. Exercise moves the muscle mitochondrial programme towards the young pattern (pooled −30% of the older−young gap in
   older adults), in its composition rather than its amount; disuse moves it the other way. The effect survives
   composition checks, alternative analyses and a pre-registered test.
4. The extensions (alcohol, genetic activity, sex) add no new effects on mitochondrial ageing.
5. The estimate is for comparing groups and following change within a study, not for telling one person their age;
   used that way, it is a practical endpoint for small muscle studies.

## 8. Reproducibility

`bash scripts/download_data.sh`, then `bash scripts/run_all.sh` re-runs the unit tests, notebooks 01–32 (with the
GSE97084 DESeq2 step) and the web page data. Each notebook ends with a "Reading the results" section. All numbers come
from `results/tables/`; `scripts/check_numbers.py` checks the quoted numbers in this report, the appendix and the
README against those tables.

## References

The full reference list is in the appendix. Key sources: GTEx Consortium 2020 (GTEx v8); Rath et al. 2021
(MitoCarta3.0); Pillon et al. 2020 (MetaMEx); Robinson et al. 2017 (GSE97084); Tumasian et al.
2021 (GSE164471); Kulkarni et al. 2020 (MASTERS); Lanza et al. 2008 (GSE9103); Abadi et al. 2009 (GSE14901); Mahmassani
et al. 2019 (GSE113165); Krainski et al. 2014 (GSE186045); Kedlian et al. 2024 (muscle ageing atlas); Raue et al. 2012
(GSE28422); Simonsohn et al. 2020 (specification curves); Angelopoulos and Bates 2023 (conformal prediction).
