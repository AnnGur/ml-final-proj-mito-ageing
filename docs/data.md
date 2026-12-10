# Setup and data

*Back to the [README](../README.md).*

## Setup (once)

```bash
cd ~/AnnaProjects/ml-final-proj-mito-ageing
uv sync                      # creates .venv with all dependencies
uv sync --extra boost        # optional: XGBoost + LightGBM (on macOS may need: brew install libomp)
```

Notebook 05 also needs R with Bioconductor `DESeq2` (`BiocManager::install("DESeq2")`).

## Data (once, about 4 GB on disk)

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
- `data/raw/screen/<GSE>/`: 12 GEO RNA-seq series screened in notebook 31, each with its count table and series
  matrix: **GSE211204** (10-day one-leg unloading and recovery), **GSE310858** (20-day head-down bed rest),
  **GSE271606** (6-day dry immersion with electrical stimulation), **GSE224900** (metformin and 5-day bed rest, adults
  60+), **GSE157988** (NMN), **GSE282733** (16-week weight loss), **GSE283368** (parathyroidectomy), **GSE312780**
  (resistance training with or without blood-flow restriction), **GSE309217** (sleep restriction), **GSE271452**
  (cold acclimation), **GSE226646** (Friedreich's ataxia, erythropoietin), **GSE144304** (young, fit and frail
  adults).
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
