#!/usr/bin/env bash
# Re-run the whole analysis end to end: unit tests, notebooks 01-30 in order (with the GSE97084 DESeq2 step),
# then the web page data. Stops at the first failure. Needs the data (scripts/download_data.sh) and R + DESeq2.
#
#   bash scripts/run_all.sh            # everything (about 3.5 hours; notebook 02 alone takes about 2)
#   FROM=05 bash scripts/run_all.sh    # start from notebook 05 (earlier results must already exist)
#
# Logs: logs/<step>.log
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p logs
FROM="${FROM:-01}"

STEPS=(01_data_check_and_eda 02_age_classification 03_sex_and_death_type 04_motrpac_exercise_vs_ageing
       deseq2 05_human_exercise_vs_ageing 06_robustness_batch_composition 07_tuning_and_external_validation
       08_scorer_and_second_cohort 09_mitochondrial_age_estimate 10_mito_age_robustness 11_tissues_in_step
       12_training_and_mito_age 13_sex_differences 14_repeated_splits 15_mito_age_adjustment
       16_interventions_metformin_nr 17_pooled_training_living_model 18_rat_training_vs_sedentary
       19_conformal_age_ranges 20_sarcopenia_and_function 21_bed_rest_inactivity 22_fibre_type_and_evidence_map
       23_longterm_training_immobilisation 24_cell_type_deconvolution 25_specification_curve
       26_alcohol_liver_disease 27_alcohol_mtdna_mr 28_activity_mtdna_mr 29_scoring_tool 30_prospective_test
       31_screen_public_studies 32_shap_explanations)

echo "== unit tests"
uv run pytest -q tests

started=0
for s in "${STEPS[@]}"; do
  num="${s%%_*}"
  [[ "$s" == deseq2 ]] && num="04b"
  if [[ $started == 0 && "$num" < "$FROM" ]]; then continue; fi
  started=1
  echo "== $s  $(date +%H:%M:%S)"
  if [[ "$s" == deseq2 ]]; then
    Rscript scripts/gse97084_deseq2.R > logs/deseq2.log 2>&1
  else
    uv run jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=-1 \
      "notebooks/$s.ipynb" > "logs/$s.log" 2>&1 || { echo "FAILED: $s (see logs/$s.log)"; exit 1; }
  fi
done

echo "== web page data  $(date +%H:%M:%S)"
uv run python scripts/export_web_data.py > logs/export_web_data.log 2>&1
echo "== number check (quoted numbers vs result tables)"
uv run python scripts/check_numbers.py | tee logs/check_numbers.log | tail -1
echo "All done  $(date +%H:%M:%S)"
