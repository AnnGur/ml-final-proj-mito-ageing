# Defence Q&A: likely questions, short answers

Each answer is meant to be said in under a minute. "Where" points to the report (`report/report.md`, main;
`report/appendix.md`, details) and the notebook with the numbers.

---

### The data and the confounding

**1. GTEx is post-mortem, and young donors die differently from old ones. Isn't your age signal just death type?**
That was the first worry, and it's real: 63–82% of young donors died on a ventilator against 23–42% of old ones, and
covariates alone predict age group with AUC 0.73–0.81. So every result is judged as the *gain* over covariates, and the
signal survives four further tests: within ventilator donors only (MitoCarta genes 0.73–0.92 vs covariates
0.51–0.61), trained on ventilator donors and tested on everyone else (0.77–0.98), and with young and old matched 1:1
on death type, where covariates fall to chance (0.44–0.56) but mitochondrial genes stay at 0.70–0.93. Lung is the
exception: its signal exists only in ventilator donors. *Where: main §4.1–4.2; appendix §4.1–4.3; notebooks 01, 03, 06.*

**2. Is it a post-mortem artefact?**
No. The GTEx muscle classifier separates young from older living adults in biopsies it never saw (AUC 0.98 in
GSE97084), and a model trained on living muscle separates them in every new cohort (leave-one-cohort-out AUC
0.91–1.00). Part of the GTEx pattern is post-mortem-specific, which is why the living-trained model transfers better.
*Where: appendix §4.6, §4.10; notebooks 07, 08, 17.*

**3. Batch, sample quality, cell composition, mitochondrial content: did you adjust for those?**
Yes, as a covariate ladder: sex, death type, RIN, ischemic time, then batch (centre, exonic rate, dates), nine
cell-composition marker scores and mtDNA transcript share. Single-pathway effects mostly vanish under it (outside
artery), but the mitochondrial age estimate keeps 62–80% of its age slope. *Where: appendix §4.4, §4.7; notebooks 06,
15.*

### The machine learning

**4. Why not a deep model or gradient boosting?**
I compared 17 classifiers on identical donor-grouped folds. With a few hundred donors per tissue, regularised linear
models win: in nested CV with tuning, linear models won 17 of 18 comparisons, and across five random splits random
forest and LightGBM were never first and trailed by a median of 0.054 AUC. Tuning changed AUC by only about ±0.03.
*Where: appendix §4.2; notebooks 02, 07, 14.*

**5. How did you avoid data leakage?**
Every step that learns from data (expression filter, gene subsetting, pathway scoring, covariate encoding, scaling,
model) sits in one scikit-learn pipeline refitted inside each training fold; folds are grouped by donor; tuning is
nested; 20% of donors are held out for a single final test. Unit tests check that the transformers learn from training
samples only. External cohorts are always scored by models that never saw them (leave-one-cohort-out).
*Where: main §3; `src/mitoage/features.py`; `tests/`.*

**6. Why an ordinal model for age?**
GTEx gives age only in 10-year brackets. A cumulative-logit model respects that the brackets are ordered without
pretending the midpoints are exact ages. It beat ridge, elastic net, SVR and boosting in every tissue. *Where:
appendix §4.7; notebook 09.*

**7. Why only mitochondrial genes, when the whole transcriptome is more accurate?**
Because the question is about mitochondria, not about building the best age clock. The whole transcriptome is 1–1.5
years more accurate, and I say so. But it doesn't move with training (−6% in long-term training), while the
mitochondrial models do: the exercise signal is specific to the mitochondrial programme. *Where: appendix §4.7, §4.8,
§4.13.*

### The exercise result

**8. Is the training effect just "more mitochondria"?**
No. Mean MitoCarta expression barely changed after training (+0.01 log units), and models blind to the total amount
(centred within each sample, or with the mtDNA genes removed) still show older adults moving 23–47% towards the young
baseline. Training changes the *composition* of the programme. *Where: appendix §4.8; notebooks 12, 15.*

**9. Couldn't it be fibre type, or more blood vessels?**
Checked twice. A fibre-type marker score leaves the pooled effect at −29% of the gap (−31% raw). Single-nucleus
deconvolution with a 13-donor muscle atlas (type I share and non-muscle share as covariates) makes it slightly larger,
−37%. Training does raise the non-muscle share (new capillaries), which is why adjusting increases the effect. Part of
the short-term bed-rest effect *is* the known shift to fast fibres. *Where: main §4.6; appendix §4.12, §4.14; notebooks
22, 24.*

**10. Neither human training study had an untrained control group. How do you know it's the training?**
Correct, and it's the main limitation. The controlled human evidence comes from two places: a randomised bed-rest
study where exercise during bed rest prevented the rise (arms 7.6 years apart), and older adults who trained for years
vs sedentary peers (58% of the gap, not randomised). The direction also repeats in an unseen study (the pre-registered
test) and across 12 public studies (disuse older-looking in 7 of 7, training younger-looking). A repeat-biopsy check (placebo vs baseline weeks apart) showed no drift. *Where: main §4.4–4.5;
appendix §4.9–4.10, §4.13.*

**11. You ran many analyses. Did you pick the one that worked?**
I tested that directly. A specification curve runs every combination of 8 mitochondrial models, 3 adjustments and 3
studies: 88% of 72 point younger, 61% are significant, 1% significant the other way, joint permutation p = 0.001. And
the last test was pre-registered. *Where: main §4.6; appendix §4.15, §4.21; notebooks 25, 30.*

**12. Your pre-registered test isn't significant. Isn't that a failure?**
The prediction was about size and direction, and both matched: d −0.71 and −31% of the gap, against −0.8 and −30%
predicted. The study (GSE28422) has no subject IDs, so it could only be analysed as groups, and the pre-registration
stated a power of 47%; a non-significant result was the expected outcome half the time. One prediction did fail:
young adults changed at least as much as old ones. *Where: appendix §4.21; `prereg/30_gse28422_prediction.md`.*

**13. Why didn't the Mendelian randomization find anything?**
It tested whether genetically more active people have more mitochondrial DNA in *blood*. That's an amount measure in
another tissue, and the muscle result is about composition, not amount, so a null fits. The estimate is tight enough
to rule out more than about 0.04–0.08 SD per SD of measured activity. *Where: appendix §4.19; notebook 28.*

### Use and limits

**14. Can I get my own mitochondrial age from a biopsy?**
No, and I'd discourage it. Calibrated (conformal) 90% ranges span about 3.5 of the 6 age brackets even within GTEx,
and in other laboratories the coverage falls to 18–62%. The estimate is for ranking people within one study and
following change within a person. *Where: main §4.7; appendix §4.11; notebook 19.*

**15. Is it a marker of sarcopenia?**
No. Sarcopenic men look clearly older in one of four cohorts (pooled d 0.45, p = 0.08), and the model recognises
sarcopenia no better than age does. *Where: appendix §4.11; notebook 20.*

**16. So what is it good for?**
A secondary endpoint for small muscle studies of exercise, disuse, rehabilitation or mitochondrial drugs. The effects
are large, so 9–10 people detect them in a before/after design. It's packaged as a command-line tool that scores raw
RNA-seq files and reproduces the bed-rest results from GEO's raw data. *Where: main §4.7; appendix §4.20; notebook 29;
`python -m mitoage.tool`.*

**17. Which pathways matter most?**
Honestly, single pathways are not robust: per-pathway age effects disappear under composition adjustment except in
artery, and pathways are co-regulated, so gene-label permutation tests are far too optimistic. The evidence is at the
level of the whole programme and of consistent direction across independent datasets (8 of 9 human training and
inactivity signatures go the expected way). *Where: appendix §4.4–4.5.*

**18. What would you do with more time or data?**
A paired, properly powered pre-registered test on an RNA-seq training study with subject IDs; a protein-level check
(GESTALT proteomics); controlled-access cohorts with exact ages and fitness data (dbGaP FUSION, the CALERIE
calorie-restriction trial via the NIA biobank); and a cross-laboratory alignment step that might make individual
estimates transferable. *Where: appendix §6.*

---

**One-sentence summary to open or close with:** mitochondrial gene programmes carry an age signal that survives every
confounder check we could run, exercise moves muscle about a third of the way back towards young within three months
and disuse moves it the other way within days, and the result holds up under fibre-type and cell-type checks, 72
alternative analyses and a pre-registered test, but it ranks people rather than telling one person their age.
