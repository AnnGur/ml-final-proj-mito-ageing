# Scoring tools

*Back to the [README](../README.md).*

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
