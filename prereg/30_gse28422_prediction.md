# Pre-registered prediction: notebook 30, a prospective test of the scoring tool on GSE28422

Written and committed **before** GSE28422's expression data were downloaded or scored. Only the GEO series and sample
records (design, group sizes, labels) had been read. The git commit that adds this file is the timestamp.

## Data
GSE28422 (Raue et al. 2012, *Journal of Applied Physiology*): vastus lateralis, Affymetrix HG-U133 Plus 2, 28 adults:
16 young (about 24 years; 8 men, 8 women) and 12 old (about 84 years; 6 men, 6 women), 12 weeks of progressive
resistance training (knee extension, 3 days a week). Biopsies at rest and 4 hours after an acute bout, untrained
(T1 rest, T2 acute) and trained (T3 rest, T4 acute). GEO gives no subject IDs, so the samples of one person cannot be
paired from the metadata.

This study has never been used by any model or analysis in this project. Its summary statistics are part of the
MetaMEx resistance-training meta-analysis used in notebook 05; its per-sample data have not been used.

## Processing (fixed in advance)
- Series matrix → `cohorts.array_to_genes` → `cohorts.quantile_map` (the notebook 23 array method).
- Scored with `mitoage.tool.score` on the log2 scale: the combined living-muscle model and the GTEx ordinal
  mitochondrial age model, unchanged. No retraining, tuning or recalibration on GSE28422.
- Only resting biopsies (T1, T3) enter the primary and positive-control tests.

## Predictions
**P1, positive control.** Untrained resting biopsies, old vs young: AUC ≥ 0.85 for the living-muscle model and
≥ 0.80 for GTEx mitochondrial age.

**P2, primary.** In old adults, trained rest (T3) vs untrained rest (T1), the living-muscle score is **lower after
training**. Unpaired standardised difference d = (mean T3 − mean T1) / SD(T1):
- point prediction **d = −0.8**; predicted range **−0.3 to −1.5**;
- as a share of this study's own untrained old − young gap: point **−30%**, range **−10% to −55%**.

Basis: the same quantity in the two earlier human training studies is −1.24 (GSE97084, older) and −0.96 (MASTERS,
placebo), shrunk because arrays are noisier and these adults are about 84, older than any earlier training cohort.

**P3.** The young adults' change, as a share of the gap, is smaller in magnitude than the old adults' (earlier:
young −7% to −20%, older −32% to −37%).

## Decision rules
- P2 **confirmed** if the point estimate is negative and inside −0.3 to −1.5; **direction only** if negative but
  outside the range; **not confirmed** if ≥ 0.
- Power for an unpaired 12-vs-12 comparison at α 0.05 is 0.47 at d = −0.8 and 0.65 at d = −1.0, so statistical
  significance is reported but is **not** part of the confirmation rule. A one-sided p < 0.05 would be a bonus.
- GTEx mitochondrial age is reported for the same contrasts as a secondary score, with the same direction predicted.

## Secondary analysis (stated in advance)
Re-identify each person's four arrays by expression of strongly individual genes (sex genes and common deletion or
expression polymorphisms: XIST, RPS4Y1, GSTM1, GSTT1, HLA-DRB4, HLA-DQA1, ERAP2, CHI3L2, UTY). Samples are grouped
only within sex and age group, a group of four is accepted only if its members are mutual best matches, and the paired
analysis (T3 − T1 per person) is run only if at least 8 old adults are matched this way. Otherwise it is not run.

## Exploratory (no prediction)
The acute 4-hour response (T2 − T1, T4 − T3).
