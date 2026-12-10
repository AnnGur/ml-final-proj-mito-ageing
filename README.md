# Mitochondrial ageing signatures, and how exercise moves them

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25054002.svg)](https://doi.org/10.5281/zenodo.25054002)

Final project · Machine Learning for Bioinformatics, KSE.

Do the genes that build mitochondria carry information about age? Does that survive the confounders of post-mortem
data? And does exercise move it the other way? Machine learning on GTEx (seven tissues, about 800 donors), tested on
12 living-muscle studies, rat training data and a pre-registered prospective study.

## Key results

- **An age signal beyond how donors died.** Mitochondrial gene programmes separate young (20–39) from old (60–79)
  donors in every tissue (held-out AUC 0.84–0.92), including within ventilator donors and with young and old matched
  on death type. An ordinal model estimates age in artery (6.7 years error), muscle (7.5) and skin (8.0).
- **Exercise moves muscle towards young.** In older adults, 12–14 weeks of training moved mitochondrial age about a
  third of the way to young adults (pooled −30% of the gap, 95% CI 22–37%), by changing the programme's composition
  rather than the amount of mitochondria. Trained rats look younger than sedentary rats; bed rest and immobilisation
  move muscle the other way within days.
- **It holds up.** The effect survives fibre-type and single-nucleus cell-type adjustment, 88% of 72 alternative
  analyses point the same way (joint p = 0.001), and a pre-registered test on an unseen study reproduced its size
  (d −0.71, predicted −0.8).
- **Use, and limits.** It is not an age for one person (calibrated ranges span about 3.5 of 6 age brackets), but it is
  a practical endpoint for small muscle studies: about 9–10 people detect the effects seen here. A command-line tool
  scores new studies; on 12 unseen public studies it finds every disuse contrast older-looking (7 of 7) and training
  and reloading younger-looking.
- **Associations in open data**, with age in 10-year brackets; no human training study had a randomised untrained
  control group.

## Read

| What | Where |
|---|---|
| Main report (about 9 pages) | [`report/report.md`](report/report.md) |
| Every analysis in detail | [`report/appendix.md`](report/appendix.md) |
| Findings and limitations, notebook by notebook | [`docs/findings.md`](docs/findings.md) |
| Interactive summary | `web/index.html` (open in a browser after running the pipeline, or the published page) |
| Likely questions with short answers | [`docs/defence_qa.md`](docs/defence_qa.md) |
| The pre-registered prediction | [`prereg/30_gse28422_prediction.md`](prereg/30_gse28422_prediction.md) |

## Quickstart

```bash
uv sync                               # Python environment (add --extra boost for XGBoost / LightGBM)
bash scripts/download_data.sh         # public data: about 4 GB kept on disk (GWAS files are streamed and filtered)
bash scripts/run_all.sh               # tests, notebooks 01-31, web data, number check (a few hours)
```

Notebook 05 also needs R with Bioconductor `DESeq2`. Details: [`docs/data.md`](docs/data.md) (setup and every
dataset) and [`docs/notebooks.md`](docs/notebooks.md) (what each notebook does, resuming a run, tests).

Score your own muscle RNA-seq study, or plan one:

```bash
uv run python -m mitoage.tool score counts.csv --samples sheet.csv --subject subject --time time \
    --before pre --after post --group arm --out results/my_study
uv run python -m mitoage.tool power --preset "12-14 weeks of training, older adults"   # 9 people
```

Inputs, outputs and guardrails: [`docs/tool.md`](docs/tool.md).

## Repository

| Folder | Contents |
|---|---|
| `notebooks/` | 31 analysis notebooks, run in order; each ends with "Reading the results" |
| `src/mitoage/` | the package: loaders, leakage-safe pipelines, models, statistics, deconvolution, the tool |
| `scripts/` | downloads, the full pipeline, web export, the number check |
| `results/` | every table and figure the report quotes |
| `models/` | saved models and the tool's reference files |
| `report/`, `docs/`, `prereg/` | the write-up, documentation and the pre-registration |
| `web/` | the interactive page |
| `tests/` | unit tests, run on every push by GitHub Actions |

Design choices, the full model list and a module-by-module guide: [`docs/methods.md`](docs/methods.md).

**Checking the numbers.** `uv run python scripts/check_numbers.py` recomputes every key number quoted in this README,
the documentation and the report from `results/tables/`, and fails if any text is stale.

## Licence and data

Code: MIT licence (see [`LICENSE`](LICENSE)). The data are not redistributed here; `scripts/download_data.sh`
fetches them from their public sources (GTEx, MitoCarta, MoTrPAC, GEO, the GWAS Catalog, the muscle ageing atlas),
and each keeps its own terms of use.

**Citing.** Archived on Zenodo: [doi:10.5281/zenodo.25054002](https://doi.org/10.5281/zenodo.25054002) (always the
latest version; see also [`CITATION.cff`](CITATION.cff)).
