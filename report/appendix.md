# Appendix: detailed report, all analyses

*Companion to the main report (`report.md`). This is the complete write-up of every analysis, section by section,
with all figures and numbers. Main-report sections point here as "Appendix §4.x". Code, notebooks and result
tables: this repository (`notebooks/01`–`32`, `results/`). Interactive summary: `web/index.html`. Archived code
and data products: [doi:10.5281/zenodo.25054002](https://doi.org/10.5281/zenodo.25054002).*

## Abstract

We asked whether the expression of nuclear and mitochondrial genes encoding mitochondrial proteins (MitoCarta3.0)
carries information about age in post-mortem human tissue (GTEx v8, seven tissues, about 800 donors), whether that
signal survives the strong confounding of age with death circumstances in GTEx, and how exercise training relates to it.

**Age group.** Young (20–39) and old (60–79) donors can be told apart from mitochondrial features in every tissue
(held-out AUC 0.84–0.92 with pathway scores in five tissues). The signal is not a proxy for death type: it persists
within ventilator donors, transfers from ventilator donors to all others, and remains when young and old donors are
matched on death type, a setting in which covariates alone fall to chance. The exception is lung.

**Age itself.** An ordinal model on about 1,000 MitoCarta genes estimates age across 20–79 better than guessing in
artery (error 6.7 years, 3.1 better), muscle (7.5, 2.2 better) and skin (8.0, 1.8 better). The estimate survives
adjustment for death type, sample quality, batch, cell composition and mitochondrial-DNA share, and is stable across
random splits. It is compressed towards the middle of the age range and is 1–1.5 years less accurate than a
whole-transcriptome model.

**Exercise.** Human training moves muscle mitochondrial pathways against the ageing direction (8 of 9 independent
human signatures; inactivity goes with ageing). Twelve weeks of training moved older adults'
muscle mitochondrial age 32–37% of the way to young adults' baseline, according to two independent models. Models
blind to the total amount of mitochondria show the same shift, so it is a change in the programme's composition. The
effect replicates in an independent trial (resistance training, placebo arm: −25% to −31%); pooled across both
studies it is −30% (95% CI 22–37%). Metformin pushes against it at the pathway level, and an NAD⁺ precursor does
nothing.

**Precision and use.** Calibrated (conformal) 90% ranges for one person span about 3.5 of the six age brackets
within GTEx and do not transfer to living people, so the estimate ranks people and tracks change rather than giving
an individual age. Sarcopenic older men look older in only one of four cohorts (pooled d = 0.45, p = 0.08). Bed rest
raises mitochondrial age within days, and exercise during bed rest prevented the rise in a controlled study
(7.6 years between arms). A fibre-type check leaves the ageing separation and the training effect intact (pooled
−31% raw, −29% fibre-adjusted).

**Longer and shorter exposures, and cell types.** Older adults who had trained for years score about 10 years
younger than sedentary peers (58% of the older−young gap, cross-sectional), and two weeks of leg immobilisation add
about 5 years in young adults. A deconvolution with a 13-donor single-nucleus atlas (type I share, non-muscle share)
leaves the ageing separation in place and the pooled training effect slightly larger (−37%). A specification curve
over 72 combinations of model, adjustment and study finds the training effect in 88% of them (joint permutation
p = 0.001).

**Alcohol (extension, human data only).** Three liver cohorts show a reproducible mitochondrial signature of
alcohol-related liver disease (liver metabolism down, mtDNA maintenance and cristae up) but no consistent link to
ageing or exercise (none of 25 tests significant). A Mendelian randomization of alcohol on blood mtDNA copy number
(IVW −0.087, p 0.017) vanishes without the ADH region (−0.049, p 0.24), so it is not robust. The same design with
physical activity as the exposure finds no effect on blood mtDNA copy number (accelerometer +0.014 per SD, 95% CI
−0.052 to +0.080).

**Systemic component.** A donor's tissues deviate from their age-expected mitochondrial profile together (ρ ≈ 0.2
after adjustment for death type, sample quality and batch). Men and women show the same mitochondrial ageing pattern.

All findings are associations in open-access data with age in 10-year brackets.

## 1. Questions

1. Can mitochondrial gene programmes predict a donor's age group (young 20–39 vs old 60–79)?
2. Which MitoCarta pathways carry the signal, and in which tissues?
3. Do pathway scores and the age signal differ by sex and death type?
4. Does human training move the same pathways in the opposite direction to ageing, and does inactivity look like
   ageing?
5. Are the results robust to batch, cell composition, mitochondrial content, tuning and external cohorts?
6. Can mitochondrial genes estimate age itself? Does this mitochondrial age respond to training, move together
   across a person's tissues, or differ by sex?
7. How precise is one person's estimate? Does it follow sarcopenia and physical function, and does bed rest raise it?
8. Do years of training and two weeks of immobilisation fit the same picture, do the results survive a cell-type
   adjustment with a single-nucleus reference, and do they depend on the analysis choices?
9. Extension: do liver cohorts with alcohol-related disease show a mitochondrial signature that
    resembles ageing or opposes exercise, and does genetically predicted alcohol intake lower blood mtDNA copy number?
10. Does genetically predicted physical activity (a randomisation-like human test) change blood mtDNA copy number?
11. Does the training effect hold in a pre-registered test on a study the models have never seen?

## 2. Data

| Source | Content | Use |
|---|---|---|
| GTEx v8, open access | Gene TPM for skeletal muscle, heart (left ventricle), tibial artery, subcutaneous adipose, liver, lung, sun-exposed skin; donor sex, 10-year age bracket, death type (Hardy scale); sample RIN, ischemic time, batch fields | Main data: 226–803 donors per tissue |
| MitoCarta3.0 | 1,136 human mitochondrial protein genes; 149 MitoPathways | Feature sets |
| GSE97084 | Vastus lateralis RNA-seq, 52 adults (18–30 and 65–80) before and after 12 weeks of HIIT, resistance or combined training | Human training signatures (own DESeq2); external age validation |
| MetaMEx | Per-study statistics of human training and inactivity studies | Meta-analysed training and inactivity signatures |
| GSE164471 (GESTALT) | Vastus lateralis RNA-seq, 53 healthy adults aged 22–83 | Second external cohort, exact ages |
| GSE157585 (MASTERS) | Vastus lateralis RNA-seq, adults ≥ 65 before/after 14 weeks of resistance training with metformin (23) or placebo (24), plus 21 young adults | Replication of the training effect; metformin; third young-vs-old cohort |
| GSE133261 | Vastus lateralis RNA-seq, 12 older men: baseline, placebo, nicotinamide riboside 21 days (crossover) | Placebo-controlled supplement test |
| GSE111016 / GSE111010 / GSE111006 | Vastus lateralis RNA-seq, 119 older men in Singapore, Jamaica and Hertfordshire, with and without sarcopenia | Sarcopenia; exact-age calibration check |
| GSE167186 | Vastus lateralis RNA-seq, 19 young, 29 old healthy and 24 sarcopenic men, with strength and walking tests | Sarcopenia, physical function |
| GSE113165 | Vastus lateralis RNA-seq, 9 young and 19 older adults before and after 5 days of bed rest | Inactivity |
| GSE186045 | Vastus lateralis RNA-seq (coding-gene TPM), 13 adults before and after 35 days of bed rest, with or without exercise | Controlled inactivity test |
| GSE9103 | Vastus lateralis Affymetrix arrays, young and older adults, sedentary or endurance-trained for years (37 arrays after the authors' QC) | Long-term training (cross-sectional) |
| GSE14901 | Vastus lateralis Affymetrix arrays, 24 young adults before, after 48 hours and after 14 days of leg immobilisation | Disuse time course |
| Human skeletal muscle ageing atlas | Single-nucleus RNA-seq of intercostal muscle, 13 donors aged 15–75, 87,181 annotated nuclei | Main cell-type reference for deconvolution |
| GSE167186 single-nucleus | 10x single-nucleus RNA-seq of vastus lateralis, 17 donors (3 deep enough to use, about 50,000 nuclei) | Check reference for deconvolution |
| GSE28422 | Vastus lateralis arrays, 16 young and 12 old adults before and after 12 weeks of resistance training | Pre-registered prospective test (§4.21) |
| 12 screened studies | GSE211204, GSE310858, GSE271606, GSE224900, GSE157988, GSE282733, GSE283368, GSE312780, GSE309217, GSE271452, GSE226646, GSE144304: unloading, bed rest, dry immersion, metformin, NMN, weight loss, parathyroidectomy, training methods, sleep restriction, cold, erythropoietin and Friedreich's ataxia, frailty | The scoring tool on unseen studies (§4.22) |
| GEO muscle pool | 3,257 muscle-tissue RNA-seq samples from 76 GEO studies, re-aligned by GEO with one pipeline (NCBI-generated counts); 20 studies record exact age | Autoencoder training; within-study age test; exact-age model (§4.25–4.26) |
| GSE142530, GSE167308, GSE28619 | Liver RNA-seq/arrays: alcoholic hepatitis, cirrhosis and healthy controls (19–28 samples each) | Alcohol extension (§4.18) |
| GWAS summary statistics | Alcohol consumption (GCST008757); blood mtDNA copy number (GCST90026372); physical activity: accelerometer (GCST006099), leisure activity and screen time (GCST90104341, GCST90104339) | Mendelian randomization (§4.18–4.19) |

Liver was excluded from prediction (24 young donors) but kept in association analyses. One sample per donor per tissue.

In total: GTEx, 29 further expression datasets (12 living-muscle studies for validation and interventions, a muscle
single-nucleus atlas, one prospective study, 12 screened studies, 3 liver cohorts), MitoCarta, MetaMEx, 5 GWAS, and
the 76-study GEO pool used for the neural-network extension and the exact-age model (a few pool studies are also among the screened
ones).

This report uses human data only. The repository also holds analyses of rat endurance training (MoTrPAC; notebooks
04 and 18), which are not part of the report.

## 3. Methods

**Features.** Expression as log2(TPM + 1). Three feature sets: all expressed genes (about 15,000–20,000), expressed
MitoCarta genes (about 1,000), and MitoPathway scores (mean z-score of a pathway's genes, pathways with ≥ 5 measured
genes).

**Leakage-safe pipelines.** The expression filter, gene subsetting, pathway scoring, covariate encoding and imputation,
scaling and the model sit in one scikit-learn pipeline, refitted inside every training fold. Unit tests check this
behaviour.

**Splits.** 20% of donors are held out per tissue for the final test. Model selection uses 5-fold
`StratifiedGroupKFold` grouped by donor, with identical folds for every model; tuning uses nested CV.

**Models.** Logistic regression (L1, L2, elastic net), PCA + logistic, KNN, SVM (linear, polynomial, RBF), decision tree,
bagging, random forest, gradient boosting, histogram GBM, XGBoost, LightGBM, MLP and stacking for classification.
About 20 regressors were used for a bracket-midpoint regression check. For mitochondrial age: an ordinal
(cumulative-logit) logistic model over the six age brackets, plus ridge, elastic net, RBF SVR and histogram gradient
boosting.

**Confounding strategy.** Covariates: sex, death type, RIN, ischemic time. The key quantity is the paired gain of
expression features over a covariates-only model on the same folds. Four further tests:
- prediction within ventilator donors only;
- training on ventilator donors and testing on all others;
- young and old subsampled 1:1 within each death type (10 repeats);
- an extended covariate ladder adding batch (collection centre, exonic rate, isolation and sequencing dates), nine
  cell-composition marker scores and mitochondrial-DNA transcript share.

**Statistics.**
- Per-pathway OLS with Benjamini–Hochberg FDR. Death type is tested jointly across categories with an F-test.
- A mixed model with a random intercept per donor, across tissues.
- Donor-level bootstrap confidence intervals.
- Sample-level permutation nulls for signature correlations, and a sign test across independent signatures.

**Exercise comparison.** Each signature is reduced to the median log fold-change per MitoPathway and compared with the
GTEx muscle ageing direction by Spearman ρ across pathways. All signatures are human. GSE97084 was
analysed with paired DESeq2 per arm and age group; MetaMEx with a random-effects meta-analysis.

**Fibre type.** A within-sample fibre-type score (type I minus type II marker expression) is added to every
contrast: as a covariate for group comparisons, and for before/after comparisons by regressing each person's change
on their fibre-score change (intercept = adjusted effect). All contrasts are summarised as standardised effects
with bootstrap intervals (evidence map).

**Arrays on the RNA-seq scale.** The two Affymetrix studies were put on the log2(TPM + 1) scale one sample at a
time: probes collapsed to genes, then each sample's genes keep their rank and take the sorted values of the mean
living-muscle RNA-seq profile (quantile mapping). No other sample is used, so groups cannot be mixed.

**Cell-type deconvolution.** The main reference is the human skeletal muscle ageing atlas: its annotated nuclei
(seven types: type I and type II myonuclei, fibro-adipogenic progenitors, endothelial, smooth muscle / pericyte,
immune, satellite cells), averaged per type and donor. A second reference was built from GSE167186's three deeply
sequenced donors (k-means clusters named by marker rules) to check that the two agree. Each bulk sample is decomposed
by non-negative least squares on up to 50 marker genes per type. Nuclear and whole-tissue RNA differ gene by gene, so
each gene's signature is rescaled per dataset so that the reference's average composition reproduces the dataset's
mean profile; shares are then comparable within a dataset only. Two covariates enter every contrast, as for the fibre
score: type I share of the myonuclear signal and non-muscle share.

**Specification curve.** Every combination of 8 mitochondrial models, 3 adjustments (none, fibre score,
deconvolution) and the training or inactivity contrasts is run; effects are standardised. Because specifications are
correlated, the joint test is a permutation test: each person's before/after difference has its sign flipped at
random (group labels shuffled for the cross-sectional study), all specifications are recomputed 1,000 times, and the
observed number significant in the expected direction is compared with that null.

**Alcohol liver cohorts (notebook 26).** Three public GEO series with a healthy-liver group: GSE142530 (whole liver
RNA-seq: 11 healthy, 10 severe alcoholic hepatitis, 6 cirrhosis), GSE167308 (microdissected hepatocytes: 5, 7, 7) and
GSE28619 (Affymetrix: 7 healthy, 15 alcoholic hepatitis). Each disease-vs-healthy contrast is reduced to a MitoPathway
median log2 difference and compared by Spearman ρ with five human reference signatures (GTEx liver and muscle ageing, MetaMEx
aerobic, resistance and inactivity). The null shuffles sample labels, which keeps gene–gene
correlation; FDR is over all 25 tests.

**Mendelian randomization (notebook 27).** Two-sample MR from public summary statistics: alcohol consumption
(Evangelou 2019, GCST008757) on blood mtDNA copy number (Chong 2022, GCST90026372, UK Biobank). Instruments are
variants with p < 5e-8, pruned by 500 kb distance (no LD panel offline), alleles harmonised and palindromic variants
dropped. Estimators: inverse-variance weighted with random effects, MR-Egger and weighted median; Cochran Q and
leave-one-out. Sensitivity: removing the ADH region (chr4:99–100.6 Mb) and the MHC, and relaxing the p threshold.

**Mendelian randomization of physical activity (notebook 28).** Same pipeline and outcome as notebook 27, with three
exposures: accelerometer-measured average acceleration (Klimentidis 2018, GCST006099, N 91,084), self-reported
leisure-time moderate-to-vigorous activity and leisure screen time (Wang 2022, GCST90104341 and GCST90104339, N
608,595 and 526,725). Instruments at p < 5e-8, 5e-7 and 5e-6; estimates also per SD of the exposure, with the SD
implied by the variants; sensitivity without the 17q21 inversion, where distance pruning cannot make variants
independent.

**Pre-registered prospective test (notebook 30).** Predictions, processing and decision rules for GSE28422 were written
in `prereg/30_gse28422_prediction.md` and committed before its expression data were downloaded. The arrays are
processed with the notebook 23 method and scored with the tool's unchanged models. GEO gives no subject IDs, so the
primary contrast compares trained and untrained resting biopsies as groups: d = difference / SD of the untrained
group, with a bootstrap CI.

**Calibrated ranges.** Split conformal prediction on the ordinal model's bracket probabilities, nested in the
donor-grouped CV (a quarter of each training fold calibrates). Four set constructions: uncalibrated, probability
threshold, contiguous interval from the most likely bracket, and class-conditional (per-bracket) thresholds.

**External validation.** Models fitted on all GTEx muscle were applied unchanged to GSE97084 and GSE164471, with genes
aligned and missing genes set to the GTEx mean.

## 4. Results

### 4.1 Death type confounds age in GTEx
63–82% of young donors died on a ventilator, against 23–42% of old donors (Cramér's V 0.45–0.58 in every tissue).
Death type dominates expression: in muscle it explains 40% of the first principal component, against 1.5% for age. It
shifts most mitochondrial pathways in muscle, heart, artery and lung (100–111 of about 110; joint F-test, FDR < 5%).
Sex, death type, RIN and ischemic time alone predict age group with AUC 0.73–0.81.

![Donors by age, sex and death type](../results/figures/01_donors_age_sex_hardy.png)

### 4.2 Mitochondrial features predict age group
Best cross-validated AUC per feature set: pathway scores 0.77 (heart) to 0.95 (artery), MitoCarta genes 0.80–0.98,
all genes 0.89–0.99. On held-out donors, pathway scores reach 0.84–0.92 and pathways + covariates beat covariates alone
in muscle (0.93 vs 0.84), artery (0.94 vs 0.81), adipose (0.91 vs 0.84), lung (0.86 vs 0.77) and skin (0.92 vs 0.85).
Heart is inconclusive (0.72 vs 0.80, only 10 young test donors).

Linear models win. In nested CV, tuning changed AUC by −0.03 to +0.03, and linear models won 17 of 18 comparisons.
Across five random splits, L2 logistic regression or a linear SVM won every comparison; random forest and LightGBM
were never first and trailed by a median of 0.054 AUC. Finer resolution is weak: three age groups reach a balanced
accuracy of 0.49–0.64 (chance 0.33).

![Best AUC per tissue and feature set](../results/figures/02_best_auc_heatmap.png)

### 4.3 The signal is not death type, except in lung

| Test | Covariates alone | Mitochondrial features |
|---|---|---|
| Gain over covariates (pathways, CV) | 0.73–0.81 | +0.09 muscle, +0.14 artery, +0.05 skin (every fold positive); +0.04–0.05 heart, adipose, lung |
| Ventilator donors only | 0.51–0.61 | pathways 0.65–0.91, MitoCarta genes 0.73–0.92 |
| Trained on ventilator donors, tested on all others (MitoCarta genes) | 0.49–0.59 (sex, RIN, ischemic time; death type is constant in training) | artery 0.98, muscle 0.89, skin 0.89, heart 0.78, adipose 0.77, **lung 0.62** |
| Young and old matched 1:1 on death type | **0.44–0.56** | MitoCarta genes 0.70–0.93, all genes 0.77–0.94; gain positive in 10 of 10 draws everywhere |

Lung's model does not transfer to donors who died otherwise. Its age effects in ventilator and other donors are
uncorrelated (ρ −0.03), so lung's signal is specific to ventilator donors.

### 4.4 Which pathways
Adjusted for sex, death type, RIN and ischemic time, 59–64 pathways are age-associated in artery, adipose, lung and
skin, 10 in muscle, and none in heart or liver. Pooled across tissues, 14 of 114 pathways change with age: up are
sideroflexins, trafficking, folate/1-C metabolism, selenoproteins, urea cycle, mtDNA maintenance and replication,
coenzyme Q and others; down are ketone metabolism and complex III subunits.

These per-pathway effects are fragile. After adding batch, cell composition and mitochondrial-DNA share, they vanish
in adipose (64 → 1), skin (64 → 0) and muscle (10 → 0). Artery is the only tissue where they survive this adjustment
and also agree between ventilator and other donors (ρ 0.82). Sex has small effects, with one age × sex interaction in
114 pathways × 7 tissues.

![Ageing direction before and after full adjustment](../results/figures/06_ageing_direction_adjusted.png)

### 4.5 Exercise moves muscle mitochondrial pathways against ageing
- **Human training** opposes the GTEx muscle ageing direction: MetaMEx aerobic ρ −0.45; GSE97084 combined training −0.64 (young) and
  −0.47 (older), HIIT older −0.50, resistance −0.28 to −0.38. HIIT in young adults is the exception (+0.25).
- **Inactivity** goes with ageing (+0.68).

Mitochondrial pathways are co-regulated, so a sample-level null is wide (SD of ρ about 0.36–0.47) and no single study
is significant on its own. The direction, however, repeats in 7 of 8 independent human signatures (sign test p = 0.035),
and in 8 of 9 once the MASTERS trial is added (p = 0.020, section 4.9).
After adjusting the ageing direction for composition and mitochondrial content, correlations roughly halve but keep
their sign.

![Human training vs ageing](../results/figures/05_ageing_vs_human_training.png)

### 4.6 The muscle age signal is present in living people
A GTEx muscle classifier, applied unchanged to living vastus lateralis, separates young from older adults:

| Scorer | GSE97084, 18–30 vs 65–80 | GSE164471, 20–39 vs 60–79 |
|---|---|---|
| All genes | 1.00 | 0.95 (0.87–1.00) |
| MitoCarta genes | 0.98 | 0.82 (0.66–0.96) |
| Pathway scores | 0.82 | 0.72 (0.53–0.89) |

The muscle signal is therefore not a post-mortem artefact. Absolute scores shift between labs, so only rankings within
a dataset are meaningful.

### 4.7 A mitochondrial age estimate
Using every donor aged 20–79, the ordinal model on MitoCarta genes was the best mitochondrial model in every tissue
and in every one of five random splits in four tissues. Its error varied by only 0.04–0.15 years between splits.

| Tissue | Error (years) | Better than guessing (95% CI) | ρ with age | Right bracket (guess) |
|---|---|---|---|---|
| Artery | 6.7 | **3.1** (2.4–3.8) | 0.68 | 49% (33%) |
| Muscle | 7.5 | **2.2** (1.6–2.8) | 0.60 | 41% (32%) |
| Skin | 8.0 | **1.8** (1.2–2.4) | 0.57 | 39% (31%) |
| Lung | 8.0 | 0.7 (0.2–1.2) | 0.50 | 37% (35%) |
| Adipose | 8.8 | 0.7 (0.2–1.3) | 0.45 | 34% (32%) |
| Heart | 8.2 | 0.2 (−0.4 to 0.8) | 0.37 | 41% (36%) |

- Pathway scores lose most of this information (7.2–9.4 years), and whole-transcriptome models are 1–1.5 years better.
- Covariates alone are no better than guessing across the whole age range.
- The estimate follows age within ventilator donors (ρ 0.31–0.68) and within all others (0.28–0.52).

**Adjustment.** Unlike single pathways, the estimate survives the full covariate ladder. After adjusting for sex,
death type, RIN, ischemic time, batch, nine cell-composition scores and mitochondrial-DNA share, it keeps 62–80% of its
slope with age in every tissue (artery 79%, muscle 80%, skin 77%; all p < 10⁻⁹). A model given all those covariates
estimates age with 8.5–9.6 years error, close to guessing. Adding MitoCarta genes improves it by 2.8 years in artery
(95% CI 2.2–3.3), 2.1 in muscle (1.6–2.5) and 1.6 in skin (1.1–2.0).

**Compression.** Estimates are pulled towards the middle: donors in their 20s are estimated 9–16 years too old, and
those in their 70s 12–15 years too young. Inverting this with a linear correction removes the tilt but nearly doubles
the error, so later analyses use the residual age gap instead (estimate minus the expected estimate for that age).

**Living muscle.** The GTEx estimate separates GSE97084's age groups (AUC 0.97) but barely tracks exact age in
GSE164471 (ρ 0.18). Normalisation does not fix this. Within GSE164471, mitochondrial genes predict age well
(ρ 0.71), and gene-level mitochondrial age trends agree between the two living cohorts (ρ 0.54) better than with GTEx
(0.20–0.38). Models trained on one living cohort transfer to the other (ρ 0.61; AUC 0.98). Part of the GTEx pattern is
therefore specific to post-mortem tissue or to the GTEx donors.

![Mitochondrial age by true bracket](../results/figures/09_calibration_by_bracket.png)

### 4.8 Training lowers mitochondrial age
GSE97084 biopsies before and after 12 weeks of training were scored by two independent mitochondrial age models: one
fitted on GTEx and one on GSE164471. Neither saw GSE97084's labels.
- **Older adults (n = 23):** mitochondrial age moved **32% and 37% of the way to young adults' baseline**
  (p < 0.001; 78% and 87% of people decreased).
- **Young adults (n = 28):** 7% and 20%.
- **By arm:** combined and resistance training gave the largest effects in older adults (−37% to −49%). HIIT barely
  changed young adults.

The whole-transcriptome classifier did not move with training.

**Is it just more mitochondria?** No. Mean expression of MitoCarta genes barely changed after training (+0.01 log
units, not significant), although the mitochondrial-DNA transcript share rose. Models that ignore total mitochondrial
amount still show older adults moving towards the young baseline:
- −23% (p = 0.005) after subtracting each sample's mitochondrial mean;
- −29% (p = 0.004) when the mtDNA-encoded genes are also excluded;
- −47% (p < 0.001) with the living-muscle model.

The per-person change in amount explains about 2% of the change in the estimate. Training therefore shifts the
*composition* of the mitochondrial programme towards a younger pattern, not only its size.

![Training and mitochondrial age](../results/figures/12_training_mito_age.png)

### 4.9 Replication, metformin and an NAD⁺ precursor
Every model was applied to every sample of two further studies (notebook 16). Sample identity was checked by
predicted sex: no person's biopsies disagreed.
- **Third living cohort.** MASTERS young vs older adults (one sequencing batch, 21 vs 36): AUC 1.00 for mitochondrial
  age and the MitoCarta classifier, 0.97–0.99 for living-muscle models, 0.90–0.92 for pathway scores. The cohort's
  older-vs-young pathway signature matches the GTEx ageing direction (ρ 0.68, sample-level p = 0.03).
- **Replication of the training effect.** Placebo + 14 weeks of resistance training (n = 24) lowered mitochondrial age
  by 25–31% of the cohort's older−young gap in all five mitochondrial models, including the amount-blind ones (dz
  about −1.0, FDR ≤ 0.002).
- **Metformin.** Drops are smaller with metformin (−19% to −29%), but not significantly different from placebo. At the
  pathway level, placebo + training opposes ageing (ρ −0.50), metformin + training barely (−0.13).
- **Nicotinamide riboside.** No change in any prediction against placebo (all FDR ≥ 0.74), and no pathway-level
  relation to ageing (ρ −0.01).
- **Repeat sampling.** Placebo vs untreated baseline in the same men, weeks apart, did not lower mitochondrial age.
  This is indirect evidence that the training effect is not a repeated-biopsy artefact.
- **Cross-dataset sign test.** It now stands at 8 of 9 independent human signatures (p = 0.020).

![Intervention effects](../results/figures/16_intervention_effects.png)

### 4.10 A living-muscle model, pooled training effect and metformin
**Living-muscle model.** A young-vs-older classifier on within-sample-centred MitoCarta genes was trained on two living
cohorts and tested on the third (leave-one-cohort-out). Held-out AUC:
- GSE164471: 0.91 (GTEx model 0.78), with ρ 0.67 with exact age (GTEx model 0.41);
- GSE97084: 0.99;
- MASTERS: 1.00.

Living-trained mitochondrial models generalise across labs much better than GTEx-trained ones.

**Pooled training effect.** Each study was scored only by models that never saw it. A random-effects meta-analysis of
older adults without metformin (GSE97084 and the MASTERS placebo arm, 47 people) gives **−30% of the older−young gap
(95% CI −37 to −22%, p < 0.001)**, with negligible heterogeneity; young adults −14% (p = 0.04). Across 98 people, the
effect is larger in older adults (by 19–24 points) and smaller with HIIT, and does not differ by sex (sex predicted from
XIST/RPS4Y1).

**Metformin.** No single pathway's training response differs between metformin and placebo (smallest FDR 0.42). Across
pathways, however, metformin's effect runs opposite to the training response (ρ −0.68, permutation p = 0.04) and with
the GTEx ageing direction (ρ +0.67, p = 0.003): a distributed push back towards the older pattern.

![Pooled training effect](../results/figures/17_pooled_training_effect.png)

### 4.11 How precise is one person's estimate, and does it track muscle health and disuse?

Three further questions (notebooks 19–21): how wide is a calibrated range for one person, does mitochondrial age
follow sarcopenia and physical function, and does inactivity raise it?

**Calibrated ranges (conformal prediction).** Split conformal prediction turns the ordinal model's bracket
probabilities into a set of brackets that contains the true bracket with a chosen probability, provided new people
resemble the calibration donors. It was run inside the nested CV: in each outer fold, a quarter of the training donors
calibrate a model fitted on the rest, and the test fold is never touched. Four constructions were compared: the
model's own probabilities without calibration, a probability threshold, a contiguous interval grown from the most
likely bracket, and a class-conditional threshold per bracket.

- In GTEx the calibrated 90% intervals contain the true bracket for **90–92%** of test donors in every tissue. The
  model's own probabilities manage only 73–86%, so it is overconfident.
- The honest intervals are **wide: about 3.5 of the 6 brackets** (35–40 years) at 90%, and about 3 at 80%.
- Average coverage hides the extremes: the youngest and oldest donors are covered only 23–61% of the time. A
  per-bracket threshold fixes this (worst bracket 0.85–0.96), but by giving almost everyone 5 of 6 brackets.
- **The guarantee does not reach living people.** With GTEx calibration, coverage in five living cohorts is 18–62%.
  Recalibrating on a living cohort restores coverage only with ranges that include every bracket. A model trained on
  four living cohorts and tested on the fifth is 19–27 years off in the two cohorts with young adults.

So the estimate ranks people within a cohort and tracks change within a person, but it does not give a reliable age
for one person from a new laboratory.

![Coverage by true age bracket](../results/figures/19_coverage_by_bracket.png)

**Sarcopenia and physical function.** Four cohorts of older adults' vastus lateralis biopsies: Singapore,
Jamaica and Hertfordshire (Migliavacca et al. 2019; 20, 9 and 4 sarcopenic men) and GSE167186 (24 sarcopenic, 29
healthy older and 19 young men, with strength and walking tests). Each cohort was compared at equal age (OLS adjusted
for age, effect in healthy-group SD) and pooled by random-effects meta-analysis.

| | Singapore | Jamaica | Hertfordshire | GSE167186 | Pooled |
|---|---|---|---|---|---|
| Living-muscle model, d (sarcopenic − healthy) | **1.06** (p < 0.001) | 0.07 | 0.30 | 0.25 | 0.45 (p = 0.08) |
| GTEx mitochondrial age, d | 0.52 (p = 0.03) | −0.65 | 0.15 | −0.21 | 0.04 |

- Sarcopenic men look clearly older only in Singapore, the cohort where the original study found its strongest
  mitochondrial signal.
- Low physical function leans towards older-looking muscle (0.37–0.41 SD, p = 0.08–0.22); low muscle mass does not.
- In older men of GSE167186, every strength and walking measure points the expected way on the living model (β −0.10
  to −0.27 SD), but none is significant (FDR ≥ 0.76).
- Trained on three cohorts and tested on the fourth, MitoCarta genes recognise sarcopenia **no better than age**
  (AUC 0.60 vs 0.65).
- The sarcopenia pathway signature runs along the ageing direction in Singapore (ρ = 0.73, p = 0.002), weakly in
  Hertfordshire and GSE167186 (0.39, 0.31), and not in Jamaica (−0.13).

**Bed rest.** Two studies, biopsied before and after bed rest: GSE113165 (5 days; 9 young and 19 older adults)
and GSE186045 (35 days; randomised to bed rest only, 6 people, or bed rest with rowing and resistance exercise, 7).

| | Living-muscle model | GTEx mitochondrial age |
|---|---|---|
| Older adults, 5 days | dz +1.02, **+27% of the older−young gap** (FDR 0.02) | +1.0 years (n.s.) |
| Young adults, 5 days | +26% (p = 0.05) | +9.5 years (p = 0.02) |
| Bed rest only, 35 days | dz +1.27 (p = 0.06) | +2.3 years, dz +1.24 (p = 0.06) |
| Bed rest + exercise, 35 days | dz +0.26 | −5.3 years (p = 0.08) |
| Difference between arms | | **7.6 years** (p = 0.02; amount-blind model 8.4, p = 0.01) |

- The amount-blind model rises as much as the absolute one, so this is not only less mitochondria.
- The bed-rest pathway signatures run along the ageing direction (ρ 0.49–0.61); with exercise the direction reverses
  (ρ −0.36).
- Baseline mitochondrial age does not predict who loses more muscle (AUC 0.39–0.68).
- Both studies are part of the MetaMEx inactivity pool of section 4.5, so at the pathway level they confirm rather than
  add independent evidence. The new information is per-person: disuse raises mitochondrial age within days, and
  exercise during bed rest prevented the rise in the one controlled comparison.

![Bed rest and mitochondrial age](../results/figures/21_bed_rest_effects.png)

### 4.12 Fibre type, and every study on one scale

**Is it fibre type?** Slow (type I) muscle fibres are packed with mitochondria; fast (type II) fibres have fewer.
Ageing loses type II fibres, training and disuse shift the mix, and sarcopenia changes it. A shift in the fibre mix
alone would move every mitochondrial score without any change inside the fibres. Notebook 22 adds a fibre-type score to
every dataset: the mean log expression of type I markers (MYH7, TNNT1, TNNI1, TNNC1, MYL3, MYL2) minus that of type II
markers (MYH2, MYH1, MYH4, TNNT3, TNNI2, TNNC2, MYL1, MYLPF, ACTN3). It is a within-sample difference, so it does not
depend on a laboratory's scale.

How each contrast was adjusted:
- **Before/after contrasts:** each person's change in score is regressed on their change in fibre score. The
  intercept, the change expected with no fibre shift, is the adjusted effect.
- **Group contrasts:** the fibre score is added as a covariate.

Results:
- **The fibre mix changes with age as expected.** Older adults have relatively more type I transcripts in three of
  five living cohorts (d 0.7–1.3). In GTEx muscle the fibre score is unrelated to age and to the mitochondrial age
  estimate (ρ 0.00), and adjusting for it keeps 100% of the age slope.
- **The ageing signal is not fibre type.** Removing the fibre score within each living cohort leaves the living
  model's older-vs-young AUC at 0.85–1.00 (raw 0.91–1.00).
- **The training effect is not fibre type.** Training barely shifts the fibre score. Adjusted effects keep 83–101% of
  their size in older adults. The **pooled effect in older adults is −31% of the older−young gap raw and −29%
  fibre-adjusted** (95% CI −37% to −21%).
- **Bed rest is partly fibre type.** Bed rest shifts muscle towards fast fibres (older −0.8 SD, p = 0.005; young −1.4
  SD, p = 0.01), the known slow-to-fast shift of disuse. In older adults, the 5-day rise on the living model keeps 79%
  (p = 0.014). In young adults it falls to 32% on the living model but not on the GTEx model. So the direction holds,
  but part of the short-term effect is a change in fibre mix.

**Evidence map.** Every contrast on one scale: a standardised effect (dz for before/after, d for groups) with a 95%
bootstrap interval, positive = older-looking. Each study is scored by models that never saw it.
- All training rows point younger: two studies, four groups.
- All bed-rest rows without exercise point older.
- Nicotinamide riboside sits at zero; metformin sits between placebo and no effect.
- Sarcopenia is positive in one of four cohorts.

Fibre-adjusted estimates sit close to the raw ones, except in short-term bed rest.

![Evidence map](../results/figures/22_evidence_map.png)

### 4.13 Years of training, and two weeks of immobilisation

Two microarray studies, scored with models that never saw them after putting the arrays on the RNA-seq scale. The
conversion works: in GSE9103 the models separate older from young sedentary adults with AUC 1.00 (living model) and
0.96 (GTEx mitochondrial age), and predicted sex matches GEO for all 72 GSE14901 arrays.

**Years of endurance training (GSE9103).** Young (18–30) and older (59–76) adults, either sedentary or with years of
vigorous endurance training, about 10 per group.
- Older trained people score **about 10 years younger** on GTEx mitochondrial age than older sedentary people
  (p = 0.003): **58% of the sedentary older−young gap** (95% CI 29–87%). The living model gives 54% (28–84%).
- After fibre-type adjustment (trained people have far more type I markers): 45% and 81%.
- In young adults training makes no difference (interaction p = 0.003–0.022). Trained older people still look older
  than young sedentary people (+7.7 years, p = 0.04).
- The whole-transcriptome model, which separates the age groups perfectly, sees no training difference (−6%,
  p = 0.65): the difference sits in the mitochondrial programme.
- Pathways: trained − sedentary in older adults runs against the ageing direction (ρ = −0.54, p = 0.008).

This is a cross-sectional comparison: people who train for years differ from sedentary people in more than training.

**Leg immobilisation (GSE14901).** 24 young adults, one leg in a brace.
- After 48 hours the living model already rises (dz 0.82, p = 0.002).
- After 14 days every model rises (dz 1.06–1.16, p < 0.001): **GTEx mitochondrial age +5.2 years**, about 30% of the
  older−young gap measured on the same array platform. Fibre adjustment keeps 96–111%.
- Pathways move along the ageing direction (ρ = 0.80, p = 0.001). GSE14901 is part of the MetaMEx inactivity pool, so
  this confirms rather than adds to the sign test of section 4.5.

![Years of training and immobilisation](../results/figures/23_longterm_training_immobilisation.png)

### 4.14 Cell-type deconvolution with a single-nucleus atlas

The marker fibre score of section 4.12 is a coarse proxy, and it ignores non-muscle cells. Notebook 24 estimates cell
types from single-nucleus references. The main one is the **human skeletal muscle ageing atlas** (87,181 annotated
nuclei, 13 donors aged 15–75, intercostal muscle). A check reference from GSE167186 (vastus lateralis) has only 3
usable donors of 17.

- **Calibration was essential.** Without it, most bulk samples got a type I share of exactly zero with the small
  reference; with the atlas and per-dataset calibration, none do. The type I share agrees with the marker fibre score
  at ρ 0.84–0.95 in all 13 datasets (partly built in: the atlas's fibre markers include 13 of the score's 14 genes),
  and the two references agree at ρ 0.87–0.98. Synthetic mixtures of a donor left out of the signature are recovered
  at r ≥ 0.98 (r ≥ 0.91 when their average composition is deliberately shifted).
- **Ageing.** In GTEx the FAP share rises with age and the satellite-cell share falls, the type I share barely
  changes, and adjusting for both covariates keeps 99% of the age slope. In living cohorts older adults have a higher
  type I share (all six, significant in three); after adjustment the living model's older-vs-young AUC is 0.82–0.99.
- **Training.** Training raises the non-muscle share (+0.55 to +1.03 SD in every 12–14-week arm), consistent with new
  capillaries, and does not change the type I share. Adjusted, the **pooled training effect is −37%** of the
  older−young gap on GTEx mitochondrial age (95% CI −55% to −19%) and −35% on the living model (−61% to −9%), against
  −31% and −30% raw. Years of training (GSE9103) keep 88% and 137%.
- **Inactivity.** Bed rest and immobilisation shift muscle towards fast fibres. After adjustment, 14-day
  immobilisation keeps its full effect (99–106%, p < 0.01); 5-day bed rest in older adults keeps 71% on the living
  model, no longer significant (p = 0.12).
- **Sarcopenia** is unchanged.

![Deconvolution: validation and adjusted effects](../results/figures/24_deconvolution.png)

### 4.15 Do the results depend on the analysis choices?

Over 24 notebooks the training and inactivity effects were measured in many ways. A specification curve runs every
reasonable combination: 8 mitochondrial models (GTEx ordinal, ridge and pathway age models, two amount-blind models,
two GTEx young/old classifiers, the living-muscle model) × 3 adjustments (none, marker fibre score, deconvolution) ×
the studies.

| | Training (older adults; 3 studies) | Inactivity (4 contrasts) |
|---|---|---|
| Specifications | 72 | 96 |
| In the expected direction | 88% | 79% |
| Significant in the expected direction | 61% | 33% |
| Significant in the opposite direction | 1% | 2% |
| Median standardised effect | −0.87 | +0.55 |
| Joint permutation test (number significant) | 44 vs null 95th percentile 9, **p = 0.001** | 32 vs 8, **p = 0.001** |

- **The adjustment barely matters** for training (median −0.79 none, −0.75 fibre score, −0.90 deconvolution). For
  inactivity it shrinks the effect (0.68 → 0.57 → 0.31), in line with the fibre shift of disuse.
- **The model matters most.** The living-muscle model, the ordinal GTEx model on MitoCarta genes and both
  amount-blind models point younger in every training specification. The pathway-score models are weak (the GTEx
  young/old classifier on pathways: 44% in the expected direction, none significant): pathway scores average many
  genes, and the training shift is in the composition of the programme (section 4.8).
- Inactivity is carried mostly by two-week immobilisation (96% of its specifications significant).

![Specification curves](../results/figures/25_specification_curve.png)

### 4.16 A person's tissues move together
Each tissue's mitochondrial age gap was adjusted for sex, death type, RIN, ischemic time, collection centre, exonic rate
and batch dates.
- Gaps still correlate between tissues of the same donor: muscle–artery ρ 0.24, artery–skin 0.24, muscle–skin 0.23
  (FDR < 0.001).
- This holds among donors whose two samples were processed on different dates (ρ 0.11–0.31).
- One shared factor carries 37.5% of the variance across five tissues, against 23% by chance (276 donors, p < 0.001).

Heart's gap also correlates with adipose, although heart has no age signal. The shared factor is therefore partly a
donor-level mitochondrial state, not only a rate of ageing.

![Mitochondrial age gap between tissues](../results/figures/11_tissue_gap_correlation.png)

### 4.17 Men and women
Per-gene mitochondrial age trends agree between the sexes (ρ 0.76–0.86) as well as two random groups of men of the
same size agree (0.67–0.85). Sex-specific models never beat the pooled model, and accuracy is similar for both sexes.

### 4.18 Alcohol: liver cohorts and a Mendelian randomization
**Liver cohorts.** Alcohol-related liver disease changes the mitochondrial pathways in a reproducible way. Pathway
signatures correlate across cohorts (ρ 0.33–0.85 between alcoholic hepatitis cohorts), and 49 of 107 pathways share a
sign in all three alcoholic hepatitis cohorts, against about 27 expected by chance. Liver metabolic pathways fall
(glyoxylate, GABA, ketone, lysine, urea cycle, gluconeogenesis, fatty acid oxidation); mtDNA maintenance, replication,
MICOS and cristae formation rise. Compared with ageing and exercise, however, nothing is established: of 25 tests none
passes FDR (smallest p 0.044, q 0.74). The liver-disease signature is negatively correlated with GTEx liver ageing in
all five comparisons (mean ρ −0.27), so it does not look like faster mitochondrial ageing, and its relation to
exercise signatures changes sign between cohorts.

![Alcohol liver signature vs ageing and exercise](../results/figures/26_alcohol_vs_ageing_exercise.png)

**Mendelian randomization.** With 87 independent variants (mean F 67, minimum 29), genetically higher alcohol intake is
associated with lower blood mtDNA copy number: IVW −0.087 (p 0.017), MR-Egger −0.187 and weighted median −0.164. The
result does not hold up. Removing the ADH gene region leaves IVW −0.049 (p 0.24), MR-Egger −0.156 (p 0.25) and a
weighted median of +0.034 (p 0.55). Heterogeneity is strong (Cochran Q p < 1e-4), and relaxing the threshold to 5e-6
moves IVW to −0.014 (p 0.60). The estimate is therefore not robust evidence of a causal effect.

![Mendelian randomization](../results/figures/27_mr_scatter_funnel.png)

Whether exercise reduces alcohol harm cannot be tested here: no open human mitochondrial dataset has both exposures.
That question rests on epidemiology (for example Perreault 2016; Powell 2020 in UK Biobank).

### 4.19 Physical activity and blood mtDNA copy number: a Mendelian randomization
No human training study here had a randomised untrained control group. Mendelian randomization is the closest open
substitute: variants that make people more or less active are assigned at conception. With the notebook 27 pipeline:

| Exposure (genome-wide significant instruments) | Variants | Mean F | IVW per SD of exposure (95% CI) | p |
|---|---|---|---|---|
| Accelerometer, average acceleration | 10 | 34 | +0.014 (−0.052 to +0.080) | 0.68 |
| Leisure-time MVPA, self-reported | 17 | 39 | +0.025 (−0.078 to +0.127) | 0.65 |
| Leisure screen time, self-reported | 136 | 39 | +0.003 (−0.030 to +0.036) | 0.86 |

- The null holds with weaker instruments (p < 5e-6: 72, 164 and 503 variants; accelerometer +0.015, p = 0.18), with
  MR-Egger and the weighted median (one nominal estimate among 27), in leave-one-out (no p below 0.24) and without
  the 17q21 inversion (accelerometer −0.048, p = 0.17).
- Under the MR assumptions, one SD more device-measured activity raises blood mtDNA copy number by at most about
  0.04–0.08 SD.
- This is not in conflict with the muscle results: training changed the *composition* of the muscle mitochondrial
  programme, not its amount (section 4.8), and mtDNA copy number in blood is an amount measure in another tissue.

All exposures and the outcome share UK Biobank participants, self-reported activity carries education and personality
pleiotropy, and instruments are pruned by distance, not LD.

![Mendelian randomization: physical activity and mtDNA copy number](../results/figures/28_mr_activity.png)

### 4.20 A usable application: a readout and sample-size tool for muscle studies
The model is not an individual age clock (section 4.11), but it reliably ranks people within a study and follows
change within a person, and the effects of training and disuse are large. `src/mitoage/tool.py` packages this as a
command-line tool: it reads raw counts, TPM or log2(TPM + 1), refuses inputs with under 80% of the model genes,
scores every sample, and from a sample sheet reports each person's change with a 95% CI and as a share of the
older−young gap in independent living cohorts. It prints its limits with every result.

- **Validation (notebook 29).** Run on GEO's raw files, it reproduces notebook 21: identical results for GSE113165
  (raw counts) and effect sizes within 0.06 for GSE186045 (coding-gene TPM).
- **Sample sizes** for a trial with mitochondrial age as the endpoint (80% power, α 0.05), from this project's
  observed effects: 9 people for 12–14 weeks of training in older adults, 9 for 14 days of immobilisation, 10 for
  5 days of bed rest; 44 per arm for the between-arm difference of the 35-day bed-rest trial. An effect of dz 0.5
  needs 34 people before/after, or 64 per arm.

The intended use is a secondary endpoint in small muscle studies of exercise, disuse, rehabilitation (including
spaceflight analogues such as bed rest) or drugs that target mitochondria. It needs a biopsy, and scores are compared
only within one study.

![Sample size with mitochondrial age as the endpoint](../results/figures/29_sample_size.png)

### 4.21 A pre-registered prospective test
Before GSE28422 (Raue et al. 2012: 12 weeks of resistance training in 16 young and 12 old adults aged about 84,
arrays) was downloaded, the predictions and decision rules were committed to the repository. The study had never been
used by any model; its summary statistics are only part of MetaMEx.

| Prediction | Predicted | Observed | Verdict |
|---|---|---|---|
| Old vs young, untrained (positive control) | AUC ≥ 0.85 / ≥ 0.80 | 0.87 / 0.91 | confirmed |
| **Training in old adults (primary)** | d −0.8 (−0.3 to −1.5) | **d −0.71** (95% CI −1.79 to +0.32) | **confirmed** |
| Same, as a share of the study's own gap | −30% (−10% to −55%) | −31% | inside range |
| Young adults change less than old | yes | young −40%, old −31% | not confirmed |

The primary effect matched the prediction almost exactly but is not significant on its own (one-sided p = 0.08):
an unpaired comparison of 12 biopsies per visit had about 47% power, as stated in advance. Re-identifying people to
pair their biopsies, the pre-specified secondary analysis, matched no one on arrays and was not run. Young adults
moved at least as much as old adults in this resistance-training study, which was not predicted.

![Pre-registered prospective test](../results/figures/30_prospective_test.png)

### 4.22 Screening unseen public studies with the tool
To see what the model says about interventions it has never met, the tool, unchanged, scored 12 public muscle RNA-seq
studies from GEO that no earlier notebook used (notebook 31). They were found by a GEO search (human skeletal muscle,
RNA-seq, an intervention or disease) and kept when they publish a count table and a readable before/after or
case/control design. Two fell just under the tool's 80% gene-coverage rule and were not scored (an NMN trial, 79.8%,
and a weight-loss trial, 80.0% rounded down from 79.98%). Changes are shares of the older − young gap in independent
living cohorts; Benjamini–Hochberg FDR across the 20 screened contrasts.

| Group | Contrasts | Median shift | Older-looking | FDR < 0.05 |
|---|---|---|---|---|
| Disuse (unloading, bed rest, dry immersion) | 7 | +39% | 7 of 7 | 5 |
| Training and reloading | 4 | −47% | 0 of 4 | 1 |
| Drugs and other exposures | 7 | +3% | 5 of 7 | 0 |
| Conditions (Friedreich's ataxia, frailty) | 2 | +37% | 2 of 2 | 1 |

- **Positive control:** young vs fit older adults inside one new study (GSE144304) −122% (d −3.4).
- **Disuse ages muscle in every study:** 10 days of one-leg unloading +75%, 6 days of dry immersion +33% (vastus) and
  +49% (soleus), 20 days of head-down bed rest +39% in soleus, 5 days of bed rest in adults over 60 +41%. The exception
  is vastus lateralis after 20-day bed rest (+2%), while the same people's soleus, the postural muscle, moved.
- **Reloading and training move it back:** active recovery after unloading −92%; resistance training −60% with
  blood-flow restriction and −25% conventional (p 0.03 and 0.02; q 0.07 and 0.05).
- **Most drugs and other exposures show nothing** at these sizes: 2 weeks of metformin, erythropoietin in Friedreich's
  ataxia, parathyroid surgery and cold acclimation are all within ±5%. Sleep restriction (+19%) and frailty (+12%)
  lean older, not significantly. Older adults on metformin moved +12% during bed rest against +41% on placebo; the
  difference (−29%, 95% CI −68 to +9) is a hint, not a finding.
- **A mitochondrial disease looks older:** Friedreich's ataxia +63% vs healthy controls (7 vs 6 people, q 0.047).
- The GTEx mitochondrial-age model separates young from old (−25 years) but barely moves with these short exposures.

The ranking compares studies from different laboratories, so only the direction and size class are meaningful, not
the order of neighbouring rows; the drug results are mostly underpowered nulls. The screen generates hypotheses, for
example that metformin blunts disuse, to be tested as in §4.21.

![Twelve unseen public muscle studies, scored with the tool](../results/figures/31_screen_ranking.png)

### 4.23 What the models rely on: SHAP
SHAP splits each prediction into one additive contribution per feature; for these linear models it is exact
(`shap.LinearExplainer`, all samples as background). Earlier notebooks used permutation importance and coefficient
stability; SHAP adds per-sample contributions and a decomposition of the training change (notebook 32).
- **GTEx muscle classifier (pathway scores, L1 logistic regression).** The model keeps 46 of 109 pathways. Higher
  intramitochondrial membrane interactions, cristae formation, glycine metabolism and mt-tRNA synthetases push a donor
  towards young; higher proteases, TCA cycle, fatty acid oxidation and TIM23 import towards old. Pathway scores are
  correlated, so these signs are conditional on the other pathways.
- **Living-muscle model (729 MitoCarta genes).** No small gene set drives it: the top 20 genes carry about 10% of the
  total contribution. Among specific pathways, complex I subunits and assembly factors, the mitochondrial ribosome,
  apoptosis and iron-sulfur proteins carry the most.
- **The training effect.** For a linear model a person's change in score is the sum of the genes' changes in SHAP.
  44 of 47 older adults moved towards young, and the 20 genes that pushed most towards young give 28% of all
  younger-pushing contributions: training shifts the whole programme, consistent with §4.8.

![SHAP: GTEx muscle classifier](../results/figures/32_shap_gtex_pathways.png)

![SHAP: training change in older adults](../results/figures/32_shap_training_change.png)

### 4.24 A neural network without labels: autoencoder
An autoencoder is a neural network trained to reproduce its input through a narrow middle layer. Here it rebuilds the
728 MitoCarta genes of the living-muscle tool (within-sample centred, standardised) from 8 numbers
(728 → 256 → 8 → 256 → 728, ReLU, L2 penalty 0.01, early stopping; scikit-learn `MLPRegressor` with the input as
target). It never sees age, sex, death type or training. A logistic regression on the 8 numbers reads out young vs
old (notebook 33).
- **Compression.** On held-out GTEx muscle donors (5-fold), 8 numbers keep 59% of the gene variance, PCA with 8
  components 58%; with 16, PCA keeps slightly more (69% vs 67%). At 803 donors the network finds no non-linear
  structure that PCA misses.
- **Age.** Nested 5-fold AUC for young vs old: 0.82 from the 8-number code (5 seeds, 0.81–0.82), 0.82 from PCA, 0.91
  from all 728 genes. Adding 3,263 samples of six other GTEx tissues to the autoencoder's training lowers it to 0.79.
- **What the units track.** No unit correlates with age above |ρ| 0.23; the strongest pattern is a unit tracking death
  on a ventilator (ρ −0.56) and ischaemic time (ρ 0.49). Unsupervised, the network makes death circumstances one of the
  main axes of post-mortem muscle (§4.1).
- **Living muscle.** Fitted on GTEx only, with genes standardised within each living cohort, a 10-seed ensemble
  separates young from older adults (AUC 0.77 GSE164471, 0.93 GSE97084, 0.96 MASTERS) and moves older adults towards
  young after training: 18 of 23 in GSE97084 (dz −0.78, Wilcoxon p = 0.0005), 18 of 24 in the MASTERS placebo arm
  (dz −0.64, p = 0.003), but not with metformin (12 of 23, dz −0.08, p = 0.87), as in §4.9–4.10.
- **Limits.** Single networks vary with the random seed (GSE164471 AUC 0.60–0.89), hence the ensemble. The autoencoder
  matches PCA and does not beat the linear models; it confirms the results with a representation learned without age.

![Autoencoder: compression, age and training](../results/figures/33_autoencoder.png)

### 4.25 The autoencoder on a large pool of public muscle RNA-seq
To test whether more data lets the network beat PCA, the autoencoder was trained on a pool of public human muscle
RNA-seq (notebook 34). ARCHS4 was planned but its server did not respond, so the pool uses GEO's own uniform
re-alignment of human RNA-seq series ("NCBI-generated counts", one pipeline for every study). Of 241 GEO series
about skeletal muscle, 3,257 muscle-tissue samples from 76 studies remain after removing cultured cells, single
fibres and other tissues, the living test cohorts (and GSE129643, the same GESTALT people as GSE164471), samples
re-deposited by another series (matched by profile; GSE140089 copies GSE128177), samples whose muscle-marker level is
below GTEx muscle, and studies with fewer than 10 samples. Genes are centred within each sample and standardised
within each study; series that share samples are held out together.
- **No gain over PCA.** On whole held-out studies the autoencoder rebuilds the genes slightly worse than PCA (R² 0.39 vs
  0.40 with 8 numbers, 0.50 vs 0.55 with 32).
- **Less age in the code.** Read out on GTEx, a code learned on the pool separates young from old with AUC 0.76 (PCA on
  the pool 0.76), against 0.82 for a code learned on GTEx. Within each study, the pool varies mostly with what the
  study was about (exercise time courses, meals, disease, bed rest), so that is what the 8 numbers describe.
- **No better transfer.** In the living cohorts, age AUC 0.72, 0.94 and 0.95; the training effect disappears in
  GSE97084 (10 of 23 towards young) and holds in MASTERS placebo (18 of 24, dz −0.72, p = 0.004).
- **A new external test of the GTEx model.** In 13 pooled studies that record age (638 samples from adults, none
  used by any model), the GTEx young-vs-old logistic regression on all 728 MitoCarta genes rises with age in **13 of 13**
  (pooled ρ 0.41, 95% CI 0.34–0.47; sign test p < 0.001). Some studies hold several biopsies per person, so the pooled
  p-value is optimistic; the sign test is not affected. The 8-number codes keep less of the signal (ρ 0.30–0.36).
  Under-18s are excluded (GSE201255 includes infants and children).

![Autoencoder on the GEO pool](../results/figures/34_pool_autoencoder.png)

### 4.26 An exact-age model trained on living muscle
GTEx gives age in brackets and from post-mortem tissue. Of the pooled studies, 20 record each person's exact age; with
GSE164471 and restricted to adults (age ≥ 18) they give 21 studies and 431 people (990 samples). A ridge regression on
exact age (age minus the study's mean, on the 728 MitoCarta genes centred within sample and standardised within study)
was trained on all studies but one and scored on the held-out one, for 14 studies with at least 10 people and a
20-year age range (372 people; notebook 35). Repeated biopsies are averaged to one profile per person, and studies that
share people are held out together.
- **Better ranking by age.** Pooled ρ 0.66 (95% CI 0.59–0.71), positive in 14 of 14 studies; mean error 7.6 years
  against 11.0 years for guessing each study's mean age. On the same people the GTEx young-vs-old model reaches 0.53
  (11 of 14) and the existing living-muscle classifier 0.55 (13 studies it can be scored on). Adding GTEx to the
  training data helps a little (0.69).
- **The algorithm is not the bottleneck.** On the same held-out studies, other linear models tie (elastic net 0.66,
  partial least squares 0.64), non-linear ones do worse (kernel ridge and RBF support-vector regression 0.61, gradient
  boosting 0.55), pathway scores lose information (0.57), and adding sex or rescaling the shrunk predictions does not
  lower the error. Averaging with the GTEx score adds a little to the ranking (0.67).
- **Not better everywhere.** GSE164471: 0.56, below the earlier leave-one-cohort-out living model (0.67, §4.10).
  Weakest in older-only studies with narrow age ranges (sarcopenia 53–88: 0.17; bed rest 60–81: 0.30).
- **Two corrections.** A first run gave 0.78 because two public studies were copies of others, putting the same people
  in training and test; matching profiles across studies and holding out study groups removed this. Infants and
  children (GSE201255, congenital myotonic dystrophy and paediatric controls, from 2 weeks of age) were then excluded,
  because growing muscle changes for reasons other than ageing.
- **Training.** Applied to GSE97084 and MASTERS (never in its training data), it separates young from older adults
  (AUC 1.00 in both) and estimates older adults about 9 years younger after training (GSE97084: 19 of 23, dz −0.79;
  MASTERS placebo: 21 of 24, dz −0.84). Unlike the GTEx-based scores it shows the same with metformin (19 of 23,
  dz −0.84). The years are on the model's shrunk within-study scale; within a study, age also goes with fitness and
  disease, which the model may learn as well.

![Exact-age model, leave one study out](../results/figures/35_living_exact_age.png)

### 4.27 Exact age from all genes, not only mitochondrial ones
The pool of §4.25 kept MitoCarta genes only. Notebook 36 re-reads the cached GEO counts with all genes for the same
431 adults and repeats §4.26 (same preprocessing, ridge, 14 held-out studies, study groups held out together) with
other gene sets.
- **All genes lower the error by about a year.** Ridge on all 7,522 expressed genes: pooled ρ 0.73 (95% CI
  0.68–0.78), positive in 14 of 14 studies; mean error 6.6 years against 7.6 for the MitoCarta model and 11.0 for
  guessing. The largest gain is in GSE164471 (0.83 vs 0.56).
- **The extra signal is not mitochondrial.** Without the MitoCarta genes the result is the same (0.74, 6.5 years).
  Random sets of 728 non-mitochondrial muscle genes reach a median 0.68 (range 0.64–0.72); MitoCarta (0.66) is above
  only 5 of 30. Mitochondrial genes carry exact age slightly less well than other muscle genes of the same number,
  consistent with GTEx (all genes 6.3 vs 7.5 years of error, §4.1): age shows up across muscle transcription.
- **The GTEx all-genes classifier transfers well** without any living data: 0.65, positive in 14 of 14 (the 728-gene
  GTEx model: 0.53).
- **Training.** The all-genes model moves older adults towards young in 21 of 23 (GSE97084, dz −1.31) and 23 of 24
  (MASTERS placebo, dz −1.56); with metformin 21 of 23 (dz −0.83). Many of these genes respond to training itself, and
  fitness falls with age in cross-sectional data, so this is not stronger evidence that the mitochondrial programme
  moves; the MitoCarta model stays the instrument for the project's question.

![Exact age from all genes vs MitoCarta](../results/figures/36_all_genes.png)

## 5. Discussion

**What the data support.**
- Mitochondrial gene expression carries an age signal in artery, muscle and skin. It survives every confounder check
  available in open-access GTEx: death type (four tests), sample quality, batch, cell composition and mitochondrial
  content.
- In muscle it is present in living people.
- Training moves the muscle mitochondrial programme towards a younger state, consistently across human studies.
  In older adults the shift equals roughly a third of the young–old difference after 12–14 weeks (pooled −30%), it
  concerns the programme's composition, not just the amount of mitochondria, and it replicated in an independent trial.
  Metformin pushes against it; an NAD⁺ precursor does not
  reproduce it. Inactivity does the opposite: bed rest raises it within days, and exercise during bed rest prevented
  that in a controlled study. Years of training go with a mitochondrial age about halfway between older sedentary and
  young people, and two weeks of immobilisation move young muscle about a third of the way towards old. None of this
  is a change in fibre type or in the share of non-muscle cells.
- Part of mitochondrial ageing appears systemic, shared across a person's tissues.

**What they do not support.**
- Claims about individual pathways outside artery: per-pathway effects disappear under composition adjustment, and
  pathways are co-regulated.
- Mitochondrial age as a clinical or individual age clock: calibrated ranges for one person are wide (about 3.5 of 6
  brackets at 90%) and fail across laboratories; it is compressed and less accurate than the whole transcriptome.
- Mitochondrial age as a sarcopenia or physical-function marker: one of four cohorts shows a clear difference, and it
  does not beat age at recognising sarcopenia.
- Heart and lung conclusions: heart has no reliable signal, and lung's signal is specific to ventilator donors.
- Strong causal claims in humans: no human training study had a randomised untrained control group. The controlled
  evidence comes from a small randomised bed-rest study (exercise vs none during
  bed rest, 13 people), and from a non-randomised comparison of trained and sedentary older adults. "Younger"
  describes the muscle's mitochondrial programme, not the person.

**Methodological lessons.**
- In GTEx, any age model must be judged against covariates, especially death type.
- Gene-label permutation is far too optimistic for co-regulated pathways; sample-level nulls are needed.
- With a few hundred donors, regularised linear models are hard to beat.

## 6. Limitations

- **Data limits:**
  - age in 10-year brackets only;
  - post-mortem tissue;
  - one sample per donor and tissue;
  - open-access covariates only (no fitness, body composition, medication or agonal duration).
- **Confounding:** death type, cell composition and mitochondrial content are linked to age; adjustment may also remove
  real ageing biology, so adjusted results are conservative.
- **Mitochondrial age:**
  - compressed (about 0.3 estimated years per true year);
  - its absolute level shifts between labs;
  - the GTEx pattern only partly matches living muscle.
- **Training effect:** two human before/after studies (7–11 and 23–24 people per arm); no human *training* study had
  a randomised untrained control group. The controlled evidence comes from a small randomised bed-rest study (exercise vs none
  during bed rest, 13 people), and from a non-randomised comparison of trained and sedentary older adults (about 10
  per group).
- **Cell types** are estimated from a nuclear reference of intercostal, not leg, muscle (13 donors), calibrated per
  dataset: the shares rank samples within a dataset but are not absolute proportions.
- **Arrays and long-term training:** GSE9103 is cross-sectional (about 10 people per group) and, like GSE14901,
  measured on arrays; quantile mapping keeps only relative levels within a sample.
- **Bed rest and sarcopenia:** 6–19 people per bed-rest group and 4–24 sarcopenic people per cohort; most bed-rest
  FDRs are 0.02–0.15, and one bed-rest dataset has coding-gene TPM only (changes within a person are unaffected).
- **CALERIE** (calorie restriction) could not be included. Its public release has only per-gene summaries pooled over both trial arms. Per-sample data
  requires an application to the NIA Aging Research Biobank.
- **Exercise comparisons:** rank-level comparison of pathway medians across studies with different training types.
- **Alcohol extension:** the liver cohorts compare disease with health, not drinking with abstaining, with 5–15
  samples per group. The MR uses distance pruning instead of LD clumping, the outcome (UK Biobank) overlaps the
  exposure GWAS, and the estimate depends on the ADH region.
- **Analysis history:** many analyses were added after seeing earlier results. They are reported with the robustness
  checks that followed, and a specification curve (section 4.15) shows the training and inactivity results do not
  hinge on any one choice; still, effect sizes from later notebooks should be read as exploratory.

## 7. Conclusions

1. Mitochondrial gene programmes distinguish young from old human tissue beyond death circumstances and sample
   quality, most clearly in artery, muscle and skin, and in living muscle too.
2. A mitochondrial age estimated from MitoCarta genes is modest but robust within GTEx (3.1, 2.2 and 1.8 years better
   than guessing in artery, muscle and skin). It survives adjustment for death type, batch, cell composition and
   mitochondrial content, and is shared across a person's tissues.
3. Exercise training moves the human muscle mitochondrial programme against the ageing direction. In
   older adults, 12 weeks of training shifted mitochondrial age about a third of the way towards young adults. The
   shift is in the programme's composition, not just more mitochondria. It replicated in an independent trial (pooled
   −30%). Metformin pushes against it; an NAD⁺ precursor did not reproduce it.
   Bed rest moves it the other way, and exercise during bed rest prevented that. Years of training go with about half
   the age gap closed; two weeks of immobilisation open about a third of it. The training shift is not a change in
   fibre-type mix or cell composition (−29% after fibre adjustment, −37% after deconvolution); part of the short-term
   inactivity effect is.
4. In human liver, alcohol-related disease has a reproducible mitochondrial pathway signature but no consistent link to
   ageing or exercise (none of 25 tests significant), and a Mendelian randomization of alcohol on blood mtDNA copy
   number is not robust once the ADH region is removed. Genetically predicted physical activity has no detectable
   effect on blood mtDNA copy number.
5. The estimate is for ranking people within a cohort and following change within a person. Calibrated individual
   ranges are wide and do not survive a change of laboratory, and it is not a reliable marker of sarcopenia. Used that
   way, as a command-line tool, it is a practical endpoint for small muscle studies: about 9–10 people detect the
   training and disuse effects seen here.

## 8. Reproducibility

`bash scripts/download_data.sh`, then `bash scripts/run_all.sh` re-runs the unit tests, notebooks 01–32 (with the
GSE97084 DESeq2 step) and the web page data, in about 3.5 hours. Each notebook ends with a "Reading the results"
section. All numbers in this report come from `results/tables/`; `scripts/check_numbers.py` checks the key
quoted numbers against those tables.

## References

- GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* 2020.
- Rath S. et al. MitoCarta3.0: an updated mitochondrial proteome now with sub-organelle localization and pathway
  annotations. *Nucleic Acids Research* 2021.
  Mitochondria-content-adjusted results: Zenodo 10.5281/zenodo.8382114.
- Robinson M.M. et al. Enhanced protein translation underlies improved metabolic and physical adaptations to different
  exercise training modes in young and old humans. *Cell Metabolism* 2017 (GSE97084).
- Pillon N.J. et al. Transcriptomic profiling of skeletal muscle adaptations to exercise and inactivity.
  *Nature Communications* 2020 (MetaMEx).
- Tumasian R.A. et al. Skeletal muscle transcriptome in healthy aging. *Nature Communications* 2021 (GSE164471).
- Kulkarni A.S. et al. Metformin alters skeletal muscle transcriptome adaptations to resistance training in older
  adults. *Aging* 2020 (GSE157585, MASTERS trial).
- Elhassan Y.S. et al. Nicotinamide riboside augments the aged human skeletal muscle NAD+ metabolome and induces
  transcriptomic and anti-inflammatory signatures. *Cell Reports* 2019 (GSE133261).
- Migliavacca E. et al. Mitochondrial oxidative capacity and NAD+ biosynthesis are reduced in human sarcopenia across
  ethnicities. *Nature Communications* 2019 (GSE111016, GSE111010, GSE111006).
- Perez K. et al. Single nuclei profiling identifies cell specific markers of skeletal muscle aging, frailty, and
  senescence. *Aging* 2022 (GSE167186).
- Mahmassani Z.S. et al. Age-dependent skeletal muscle transcriptome response to bed rest-induced atrophy.
  *Journal of Applied Physiology* 2019 (GSE113165).
- Krainski F. et al. The effect of rowing ergometry and resistive exercise on skeletal muscle structure and function
  during bed rest. *Journal of Applied Physiology* 2014 (cohort of GSE186045).
- Kedlian V.R. et al. Human skeletal muscle aging atlas. *Nature Aging* 2024.
- Lanza I.R. et al. Endurance exercise as a countermeasure for aging. *Diabetes* 2008 (GSE9103).
- Abadi A. et al. Limb immobilization induces a coordinate down-regulation of mitochondrial and other metabolic
  pathways in men and women. *PLoS One* 2009 (GSE14901).
- Evangelou E. et al. 2019. GWAS of alcohol consumption (GWAS Catalog GCST008757).
- Chong M. et al. 2022. GWAS of blood mitochondrial DNA copy number, UK Biobank (GWAS Catalog GCST90026372).
- Klimentidis Y.C. et al. Genome-wide association study of habitual physical activity in over 377,000 UK Biobank
  participants. *International Journal of Obesity* 2018 (GCST006099).
- Wang Z. et al. Genome-wide association analyses of physical activity and sedentary behavior. *Nature Genetics* 2022
  (GCST90104341, GCST90104339).
- Perreault K. et al. 2016; Powell et al. 2020 (UK Biobank): physical activity and alcohol-related outcomes. Cited as
  background; not re-checked against the sources for this report.
- Raue U. et al. Transcriptome signature of resistance exercise adaptations: mixed muscle and fiber type specific
  profiles in young and old adults. *Journal of Applied Physiology* 2012 (GSE28422).
- Simonsohn U., Simmons J.P., Nelson L.D. Specification curve analysis. *Nature Human Behaviour* 2020.
- Angelopoulos A.N., Bates S. Conformal prediction: a gentle introduction. *Foundations and Trends in Machine
  Learning* 2023.
- Love M.I., Huber W., Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2.
  *Genome Biology* 2014.
- Pedregosa F. et al. Scikit-learn: machine learning in Python. *JMLR* 2011.
