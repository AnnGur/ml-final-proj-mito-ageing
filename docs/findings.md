# Research questions and key findings, notebook by notebook

*Back to the [README](../README.md). The main report (`report/report.md`) tells the same story in prose. Human data
only; the repository also holds rat analyses (notebooks 04 and 18) that are not part of the findings.*

## Questions
1. Can mitochondrial gene programmes predict a donor's age group (young 20–39 vs old 60–79)?
2. Which MitoCarta pathways carry the signal, and in which tissues?
3. Do pathway scores and the age signal differ by sex and death type (Hardy scale)?
4. Does human training move the same pathways in the opposite direction to ageing, and does inactivity look like
   ageing?
5. Are the results robust to batch, cell composition, mitochondrial content, tuning and an external cohort?
6. Can mitochondrial genes estimate age itself, across all adults? Does that "mitochondrial age" respond to training,
   move together across a person's tissues, or differ between men and women?
7. How precise is one person's mitochondrial age? Does it track sarcopenia and physical function, and does
   inactivity (bed rest) raise it?
8. Do years of training, or two weeks of immobilisation, show the same picture? Do the results survive a proper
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

**Exercise against ageing (notebooks 05, 06).**
- Human training moves muscle mitochondrial pathways against the ageing direction: 8 of 9 independent human
  signatures (sign test p = 0.020, notebook 16), while inactivity looks like ageing.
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
- **No human training study had an untrained control group.** The closest controlled human evidence: a small
  randomised bed-rest study, exercise vs none during bed rest (notebook 21), and a non-randomised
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
- **A screen of 12 unseen public studies (notebook 31).** The tool, unchanged, finds the young−older gap inside a new
  study (−122% of the reference gap) and moves muscle towards old in all 7 disuse contrasts (median +39%: one-leg
  unloading +75%, bed rest and dry immersion +33% to +49%) and towards young with training and reloading (median
  −47%: recovery after unloading −92%, resistance training −25% to −60%). Most drugs and other exposures (metformin,
  erythropoietin, parathyroid surgery, cold) are within ±5%; Friedreich's ataxia looks older than healthy muscle
  (+63%). Metformin during bed rest: +12% vs +41% on placebo, not significantly different.
- **SHAP (notebook 32).** The GTEx muscle classifier keeps 46 of 109 pathways; the living-muscle score is spread over
  many genes (top 20 of 729 carry about 10%), and so is the training shift (44 of 47 older adults moved towards young).
- **Autoencoder (notebook 33).** A neural network trained without labels to rebuild 728 MitoCarta genes from 8
  numbers keeps as much held-out variance as PCA (0.59 vs 0.58). A logistic regression on the 8 numbers separates
  young from old GTEx muscle donors with AUC 0.82 (PCA 0.82, all genes 0.91). The strongest code unit tracks death on
  a ventilator (ρ −0.56), not age. Trained only on GTEx, the 10-seed ensemble separates young from older adults in
  living muscle (AUC 0.77–0.96) and moves older adults towards young after training (18 of 23, dz −0.78; 18 of 24,
  dz −0.64), but not with metformin (12 of 23, dz −0.08). It confirms the results; it does not beat the linear models.
- **Autoencoder on a GEO pool (notebook 34).** Trained on 3,257 public muscle samples from 76 GEO studies (GEO's
  uniform counts; ARCHS4 was unreachable), the autoencoder still does not beat PCA, and its code carries less age
  (AUC 0.76 vs 0.82 when learned on GTEx). The pool gives a new external test: the GTEx model on all 728 MitoCarta
  genes rises with recorded age in 13 of 13 studies (638 samples, pooled ρ 0.41), adults only.
- **Exact-age model on living muscle (notebook 35).** Ridge regression on the exact ages of 431 adults from 21 studies,
  leave one study out: pooled ρ 0.66 in 14 of 14 held-out studies (GTEx model 0.53), 7.6 years of error vs 11.0 for
  guessing; older adults look about 9 years younger after training, with or without metformin.
- **All genes for exact age (notebook 36).** Same test on all 7,522 expressed genes: pooled ρ 0.73, 6.6 years of
  error (MitoCarta 0.66, 7.6). Genes outside MitoCarta alone do as well (0.74); random 728-gene sets reach a median
  0.68, so mitochondrial genes carry exact age slightly less well than other muscle genes.

All results are associations in open-access data with age in 10-year brackets; see Limitations.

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
- Human training arms n = 7-24; bed-rest groups n = 6-19; sarcopenia cohorts have 4-24 cases.
- Mitochondrial age is compressed towards the middle (about 0.3 estimated years per true year); its absolute level
  shifts between labs, and GTEx's mitochondrial ageing pattern only partly matches living muscle (notebook 10).
- The human training effect comes from two before/after studies (GSE97084, MASTERS); no human *training* study had
  a randomised untrained control group. The controlled evidence comes from a small randomised bed-rest study (exercise vs none during bed rest, 13 people;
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
