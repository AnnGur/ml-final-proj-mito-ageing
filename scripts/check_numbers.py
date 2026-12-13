"""Check that key numbers quoted in README.md and report/report.md match results/tables/.

Each check recomputes a number (or range) from a result table, formats it the way the documents write it, and
looks for that text in the documents (whitespace-normalised). Run after re-running notebooks:

    uv run python scripts/check_numbers.py

Exit code 1 if any quoted number is missing (stale text or changed results).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "results" / "tables"
DOCS = {"README": [ROOT / "README.md", ROOT / "docs" / "findings.md", ROOT / "docs" / "tool.md"], "report": [ROOT / "report" / "report.md", ROOT / "report" / "appendix.md"],
        "main": [ROOT / "report" / "report.md"]}
# the main report and its appendix are checked together: a number may be quoted in either
TEXT = {k: re.sub(r"\s+", " ", " ".join(p.read_text() for p in ps)) for k, ps in DOCS.items()}


def t(name):
    return pd.read_csv(T / name)


def m(v, d=0):
    """Number with a real minus sign, as the documents write it."""
    s = f"{abs(v):.{d}f}"
    return ("−" if round(v, d) < 0 else "") + s


def rng(vals, d=0, pct=False, signed=False):
    lo, hi = min(vals), max(vals)
    f = (lambda v: m(v, d)) if signed else (lambda v: f"{v:.{d}f}")
    u = "%" if pct else ""
    return f"{f(lo)}–{f(hi)}{u}"


checks = []   # (description, expected text, documents)


def add(desc, text, docs=("README", "report")):
    checks.append((desc, text, docs))


# notebook 07: nested CV tuning effect (changes slightly between runs: liblinear L1 fits are not bit-reproducible)
tv = t("07_tuned_vs_untuned.csv")
dt = tv["auc_mean"] - tv["untuned_auc"]
add("nb07 tuning AUC change", f"tuning changed AUC by {m(dt.min(), 2)} to +{dt.max():.2f}", ("report",))

# notebook 09/10: mitochondrial age error and gain over guessing
b = t("09_best_mito_age_model.csv").set_index("tissue")
ci = t("10_bootstrap_ci.csv").query("compared_with == 'median guess'").set_index("tissue")
add("nb09 artery MAE + gain + CI",
    f"artery {b.loc['artery_tibial', 'mae_best_mito']:.1f} years error ({ci.loc['artery_tibial', 'gain_years']:.1f} better, "
    f"95% CI {ci.loc['artery_tibial', 'gain_lo']:.1f}–{ci.loc['artery_tibial', 'gain_hi']:.1f})", ("README",))
add("nb09 muscle MAE + gain", f"muscle {b.loc['muscle_skeletal', 'mae_best_mito']:.1f} ({ci.loc['muscle_skeletal', 'gain_years']:.1f} better)", ("README",))
add("nb09 skin MAE + gain", f"skin {b.loc['skin_sun_exposed_lower_leg', 'mae_best_mito']:.1f} ({ci.loc['skin_sun_exposed_lower_leg', 'gain_years']:.1f} better)", ("README",))
add("nb09 report abstract", f"artery (error {b.loc['artery_tibial', 'mae_best_mito']:.1f} years, {ci.loc['artery_tibial', 'gain_years']:.1f} better)", ("report",))

# notebook 11: shared factor
f11 = t("11_shared_factor.csv").iloc[0]
add("nb11 shared factor", f"{100 * f11['pc1_share']:.1f}% of the variance vs {100 * f11['null_mean']:.0f}% by chance", ("README",))

# notebook 12: training effect in older adults, both models, all arms
tr = t("12_training_mito_age_change.csv").query("arm == 'all arms' and age == 'Old'")
add("nb12 older all arms (% of gap)", f"{rng(-tr['change_pct_of_old_young_gap'])}% of the way to young adults", ("README",))

# notebook 15: slope kept after full adjustment
lad = t("15_mito_age_ladder.csv")
full = lad[lad["covariates"] == lad.groupby("tissue")["covariates"].transform("last")]
add("nb15 slope kept (all six tissues)", f"keeps {rng(100 * full['share_of_unadjusted'])}% of its age slope", ("README",))

# notebook 16: MASTERS placebo, mitochondrial age models
ie = t("16_intervention_effects.csv")
FIVE = ["age_gtex_mito", "age_gtex_mito_relative", "age_gtex_nuclear_relative", "age_living_mito", "age_living_mito_relative"]
pl = ie[(ie["contrast"] == "placebo + training: post − pre") & ie["prediction"].isin(FIVE)]
add("nb16 MASTERS placebo range (five mitochondrial models)", f"{m(pl['pct_of_older_young_gap'].max())}% to {m(pl['pct_of_older_young_gap'].min())}%")

# notebook 17: pooled training effect, living model, older without metformin
pm = t("17_pooled_meta.csv").query("pooled == 'older adults, no metformin' and model == 'living (leave-one-cohort-out)'").iloc[0]
add("nb17 pooled effect + CI", f"{abs(pm['pooled_change_pct']):.0f}% of the older−young gap (95% CI {abs(pm['ci_hi']):.0f}–{abs(pm['ci_lo']):.0f}%", ("README",))
add("nb17 pooled (report abstract)", f"it is −{abs(pm['pooled_change_pct']):.0f}% (95% CI {abs(pm['ci_hi']):.0f}–{abs(pm['ci_lo']):.0f}%)", ("report",))
lo = t("17_living_model_loco.csv").query("held_out == 'GSE164471' and model.str.startswith('living')", engine="python").iloc[0]
add("nb17 LOCO GSE164471 rho", f"ρ {lo['rho_exact_age']:.2f} with exact age in GSE164471", ("README",))


# notebook 19: conformal coverage
cg = t("19_conformal_gtex_coverage.csv").query("alpha == 0.1")
add("nb19 calibrated coverage", f"{rng(100 * cg[cg['method'] == 'ordinal']['coverage'])}%")
add("nb19 naive coverage", f"{rng(100 * cg[cg['method'] == 'naive']['coverage'])}%")
cl = t("19_conformal_living_transfer.csv").query("alpha == 0.1 and method == 'ordinal'")
add("nb19 living transfer coverage", f"{rng(100 * cl['coverage'])}%")

# notebook 20: sarcopenia
sa = t("20_sarcopenia_effects.csv").query("score == 'living model'").set_index("cohort")
add("nb20 Singapore living d", f"d = {sa.loc['Singapore', 'd_age_adjusted']:.2f}, p < 0.001", ("README",))
add("nb20 pooled living d", f"d = {sa.loc['pooled (random effects)', 'd_age_adjusted']:.2f}, p = {sa.loc['pooled (random effects)', 'p']:.2f}", ("README",))

# notebook 21: bed rest
br = t("21_bed_rest_effects.csv")
o = br.query("contrast == 'older: after − before 5 d' and score == 'living model'").iloc[0]
add("nb21 older 5 d living", f"{o['pct_of_older_young_gap']:.0f}% of the cohort's older−young gap", ("README",))
add("nb21 older 5 d living (report table)", f"+{o['pct_of_older_young_gap']:.0f}% of the older−young gap", ("report",))
arm = br[br["contrast"].str.startswith("bed rest only − ") & (br["score"] == "GTEx mito age")].iloc[0]
add("nb21 arm difference (years)", f"{arm['mean_change']:.1f} years", ("report",))

# notebook 22: fibre type
pf = t("22_pooled_training_fibre.csv").query("score == 'GTEx mito age'").set_index("version")
add("nb22 pooled raw → adjusted", f"−{abs(pf.loc['raw', 'pooled_pct_of_gap']):.0f}% of the older−young gap raw and −{abs(pf.loc['fibre-adjusted', 'pooled_pct_of_gap']):.0f}% fibre-adjusted")

# notebook 23: years of training, immobilisation
lt = t("23_longterm_training.csv").query("score == 'GTEx mito age' and not fibre_adjusted").iloc[0]
add("nb23 years trained % of gap + CI", f"{abs(lt['pct_of_sedentary_gap']):.0f}% of the sedentary older−young gap "
    f"(95% CI {abs(lt['pct_hi']):.0f}–{abs(lt['pct_lo']):.0f}%", ("README",))
add("nb23 years trained % of gap (report)", f"{abs(lt['pct_of_sedentary_gap']):.0f}% of the sedentary older−young gap** "
    f"(95% CI {abs(lt['pct_hi']):.0f}–{abs(lt['pct_lo']):.0f}%)", ("report",))
im = t("23_immobilisation.csv").query("contrast == '0 → 14 d' and score == 'GTEx mito age'").iloc[0]
add("nb23 immobilisation 14 d years", f"by {im['mean_change']:.1f} years (dz {im['dz']:.2f}", ("README",))

# notebook 24: pooled training effect after deconvolution
pc = t("24_pooled_training_composition.csv").query("score == 'GTEx mito age' and version == 'deconvolution'").iloc[0]
add("nb24 pooled deconvolution-adjusted", f"−{abs(pc['pooled_pct_of_gap']):.0f}% of the gap on GTEx mitochondrial age, "
    f"95% CI −{abs(pc['ci_lo']):.0f}% to −{abs(pc['ci_hi']):.0f}%", ("README",))
add("nb24 pooled deconvolution-adjusted (report)", f"−{abs(pc['pooled_pct_of_gap']):.0f}%** of the older−young gap on GTEx "
    f"mitochondrial age (95% CI −{abs(pc['ci_lo']):.0f}% to −{abs(pc['ci_hi']):.0f}%)", ("report",))
ag = t("24_deconvolution_agreement.csv")["rho_type1_share_vs_marker_fibre"]
add("nb24 agreement with marker fibre", f"ρ {rng(ag, 2)}", ("report",))

# notebook 25: specification curve
sc = t("25_summary.csv").set_index("block")
add("nb25 training share younger", f"{100 * sc.loc['training', 'share_expected_direction']:.0f}% of "
    f"{sc.loc['training', 'specifications']} training analyses point younger, "
    f"{100 * sc.loc['training', 'share_significant_expected']:.0f}% are significant", ("README",))
add("nb25 report table", f"| {sc.loc['training', 'n_significant_expected']} vs null 95th percentile "
    f"{sc.loc['training', 'null_95th_n_significant']:.0f}, **p = {sc.loc['training', 'p_perm_n_significant']:.3f}**", ("report",))

# ---- notebooks 26-27 (alcohol)
ar = t("26_alcohol_vs_ageing_exercise.csv")
lv = ar[ar["reference"] == "GTEx liver ageing"]
add("nb26 tests, smallest p, q", f"of {len(ar)} tests none passes FDR (smallest p {ar['p_sample_perm'].min():.3f}, q {ar.loc[ar['p_sample_perm'].idxmin(), 'q_fdr']:.2f})", ("report",))
add("nb26 liver ageing mean rho", f"all five comparisons (mean ρ {m(lv['rho'].mean(), 2)})", ("report",))
add("nb26 consistent pathways", f"{len(t('26_alcohol_consistent_pathways.csv'))} of 107 pathways share a sign", ("report",))
mr = t("27_mr_estimates.csv").set_index(["instrument_set", "method"])
a, b = "main (p < 5e-8)", "without ADH region"
add("nb27 main IVW", f"IVW {m(mr.loc[(a, 'IVW (random effects)'), 'beta'], 3)} (p {mr.loc[(a, 'IVW (random effects)'), 'p']:.3f})", ("report",))
add("nb27 main Egger / WM", f"MR-Egger {m(mr.loc[(a, 'MR-Egger'), 'beta'], 3)} and weighted median {m(mr.loc[(a, 'Weighted median'), 'beta'], 3)}", ("report",))
add("nb27 without ADH", f"IVW {m(mr.loc[(b, 'IVW (random effects)'), 'beta'], 3)} (p {mr.loc[(b, 'IVW (random effects)'), 'p']:.2f})", ("report",))
add("nb27 without ADH WM", f"weighted median of +{mr.loc[(b, 'Weighted median'), 'beta']:.3f} (p {mr.loc[(b, 'Weighted median'), 'p']:.2f})", ("report",))

# notebook 28: physical activity -> mtDNA copy number (IVW, genome-wide significant instruments, per SD)
pa = t("28_mr_activity_estimates.csv")
pa = pa[(pa["threshold"] == "p < 5e-8") & pa["method"].str.startswith("IVW")].set_index("exposure")
inst28 = t("28_mr_activity_instruments.csv").query("threshold == 'p < 5e-8'").set_index("exposure")
for ex, label in [("accelerometer", "Accelerometer, average acceleration"), ("mvpa", "Leisure-time MVPA, self-reported"),
                  ("screen_time", "Leisure screen time, self-reported")]:
    r = pa.loc[ex]
    est = f"+{r['beta_per_SD']:.3f}" if r["beta_per_SD"] >= 0 else m(r["beta_per_SD"], 3)
    lo, hi = m(r["ci_low_per_SD"], 3), f"+{r['ci_high_per_SD']:.3f}"
    add(f"nb28 {ex} row", f"| {label} | {inst28.loc[ex, 'n_variants']} | {inst28.loc[ex, 'mean_F']:.0f} | {est} ({lo} to {hi}) | {r['p']:.2f} |", ("report",))
# notebook 29: tool validation and sample sizes
v29 = t("29_tool_validation.csv")
add("nb29 validation dz", f"effect sizes within {(v29['tool_dz'] - v29['nb21_dz']).abs().max():.2f} for GSE186045", ("report",))
ps = t("29_sample_sizes_presets.csv").set_index("scenario")["n (people, or per arm)"]
add("nb29 training n", f"{ps['12-14 weeks of training, older adults']} people for 12–14 weeks of training in older adults", ("report",))
add("nb29 arms n", f"{ps['35 days of bed rest vs bed rest with exercise']} per arm for the between-arm difference", ("report",))
# notebook 30: pre-registered test
o30 = t("30_training_contrasts.csv").set_index(["age_group", "score"])
r30 = o30.loc[("old", "living_model")]
add("nb30 primary d", f"**d {m(r30['d'], 2)}** (95% CI {m(r30['d_ci_low'], 2)} to +{r30['d_ci_high']:.2f})", ("report",))
add("nb30 share", f"d {m(r30['d'], 2)}, {m(r30['pct_of_own_gap'], 0)}% (confirmed", ("README",))
# notebook 31: screen of unseen public studies
r31 = t("31_ranking_living_model.csv").set_index("contrast")
g31 = t("31_summary_by_group.csv").set_index("group")
pct31 = lambda c: f"{'+' if r31.loc[c, 'pct_of_older_young_gap'] >= 0 else ''}{m(r31.loc[c, 'pct_of_older_young_gap'])}%"
add("nb31 positive control", f"study (−{abs(r31.loc['Young vs fit older adults (positive control)', 'pct_of_older_young_gap']):.0f}% of the reference gap)",
    ("README", "main"))
add("nb31 disuse", f"all {g31.loc['Disuse', 'contrasts']} disuse contrasts (median +{g31.loc['Disuse', 'median_pct']:.0f}%",
    ("README",))
add("nb31 disuse count", f"| Disuse (unloading, bed rest, dry immersion) | {g31.loc['Disuse', 'contrasts']} | "
    f"+{g31.loc['Disuse', 'median_pct']:.0f}% | {g31.loc['Disuse', 'older_looking']} of {g31.loc['Disuse', 'contrasts']} | "
    f"{g31.loc['Disuse', 'significant_fdr']} |", ("report",))
add("nb31 training", f"training and reloading look younger (median {m(g31.loc['Training and recovery', 'median_pct'])}%)", ("main",))
add("nb31 unloading + recovery", f"one-leg unloading {pct31('10 days of one-leg unloading (ULLS)')}", ("report",))
add("nb31 recovery", f"active recovery after unloading {pct31('Recovery after unloading (ULLS → active recovery)')}", ("report",))
add("nb31 Friedreich", f"Friedreich's ataxia {pct31('Friedreich' + chr(39) + 's ataxia vs healthy (mitochondrial disease)')} vs healthy", ("report",))
# notebook 32: SHAP
g32 = t("32_shap_gtex_pathways.csv"); l32 = t("32_shap_living_genes.csv")
add("nb32 L1 pathways", f"keeps {int((g32['coefficient'] != 0).sum())} of {len(g32)} pathways", ("README", "report"))
add("nb32 top-20 share", f"top 20 of {len(l32)} carry about {100 * l32['mean_abs_shap'].head(20).sum() / l32['mean_abs_shap'].sum():.0f}%", ("README", "main"))
# notebook 33: autoencoder
r33 = t("33_ae_reconstruction.csv").set_index("k"); a33 = t("33_ae_age_auc_folds.csv").groupby("model")["auc"].mean()
s33 = a33[a33.index.str.contains("seed")]
v33 = pd.read_csv(T / "33_ae_living.csv", index_col=0)["autoencoder, 10-seed ensemble"]
add("nb33 reconstruction", f"8 numbers keep {100 * r33.loc[8, 'autoencoder']:.0f}% of the gene variance, PCA with 8\n"
    f"  components {100 * r33.loc[8, 'PCA']:.0f}%", ("report",))
add("nb33 age AUC", f"0.{round(100 * s33.mean()):02d} from the 8-number code (5 seeds, {s33.min():.2f}–{s33.max():.2f}), "
    f"{a33['PCA, 8 components']:.2f} from PCA, {a33['all 728 genes']:.2f}", ("report",))
add("nb33 training", f"{v33['GSE97084 older: towards young']} in GSE97084 (dz {m(float(v33['GSE97084 older: dz']), 2)}", ("report",))
add("nb33 metformin", f"not with metformin ({v33['MASTERS metformin: towards young']}, dz {m(float(v33['MASTERS metformin: dz']), 2)}", ("README", "report"))
# notebook 34: GEO pool
f34 = t("34_pool_flow.csv").iloc[-1]; q34 = t("34_pool_within_study_age_pooled.csv").set_index("score").loc["all 728 genes"]
a34 = t("34_pool_age_auc.csv").set_index("model")["auc"]
add("nb34 pool size", f"{int(f34['samples']):,} muscle-tissue samples from {int(f34['series'])} studies", ("report",))
add("nb34 pool AUC", f"AUC {a34['autoencoder fitted on the pool']:.2f} (PCA on\n  the pool {a34['PCA fitted on the pool']:.2f})", ("report",))
add("nb34 within-study age", f"in **{int(q34['studies with rho > 0'])} of {int(q34['studies'])}** (pooled\n  ρ {q34['pooled rho']:.2f}, 95% CI {q34['ci_lo']:.2f}–{q34['ci_hi']:.2f}", ("report",))
add("nb34 within-study README", f"{int(q34['studies with rho > 0'])} of {int(q34['studies'])} studies ({int(q34['samples'])} samples, pooled ρ {q34['pooled rho']:.2f})", ("README",))
# notebook 35: exact-age model on living muscle
q35 = t("35_loso_pooled.csv").set_index(t("35_loso_pooled.csv").columns[0])
n35, g35 = q35.loc["living exact-age ridge (new)"], q35.loc["GTEx young-vs-old (728 genes)"]
add("nb35 pooled rho", f"Pooled ρ {n35['pooled rho']:.2f} (95% CI {n35['ci_lo']:.2f}–{n35['ci_hi']:.2f}), positive in "
    f"{int(n35['studies with rho > 0'])} of {int(n35['studies'])} studies; mean error {n35['mean error (y)']:.1f} years\n  "
    f"against {n35['guessing the study mean (y)']:.1f} years", ("report",))
add("nb35 GTEx comparator", f"GTEx young-vs-old model reaches {g35['pooled rho']:.2f}\n  ({int(g35['studies with rho > 0'])} of {int(g35['studies'])})", ("report",))
add("nb35 findings", f"pooled ρ {n35['pooled rho']:.2f} in {int(n35['studies with rho > 0'])} of {int(n35['studies'])} held-out studies (GTEx model {g35['pooled rho']:.2f})", ("README",))
# notebook 36: all genes for exact age
q36 = t("36_gene_sets.csv").set_index(t("36_gene_sets.csv").columns[0])
a36, w36 = q36.loc["all expressed genes"], q36.loc["expressed genes without MitoCarta"]
r36 = t("36_random_sets.csv")["pooled rho"]
add("nb36 all genes", f"pooled ρ {a36['pooled rho']:.2f} (95% CI\n  {a36['ci_lo']:.2f}–{a36['ci_hi']:.2f}), positive in {int(a36['studies with rho > 0'])} of {int(a36['of'])} studies; mean error {a36['mean error (y)']:.1f} years", ("report",))
add("nb36 without mito", f"({w36['pooled rho']:.2f}, {w36['mean error (y)']:.1f} years)", ("report",))
add("nb36 random", f"median {r36.median():.2f} (range {r36.min():.2f}–{r36.max():.2f})", ("report",))
add("nb36 findings", f"pooled ρ {a36['pooled rho']:.2f}, {a36['mean error (y)']:.1f} years of\n  error", ("README",))
# main report (report.md alone): its headline numbers
pm2 = t("17_pooled_meta.csv").query("pooled == 'older adults, no metformin' and model == 'living (leave-one-cohort-out)'").iloc[0]
add("main pooled", f"−{abs(pm2['pooled_change_pct']):.0f}% of the older−young gap (95% CI −{abs(pm2['ci_lo']):.0f} to −{abs(pm2['ci_hi']):.0f}%)", ("main",))
sc2 = t("25_summary.csv").set_index("block").loc["training"]
add("main spec curve", f"{int(sc2['specifications'])} combinations of model, adjustment and study, "
    f"{100 * sc2['share_expected_direction']:.0f}% point younger, {100 * sc2['share_significant_expected']:.0f}% are significant", ("main",))
pc2 = t("24_pooled_training_composition.csv").query("score == 'GTEx mito age' and version == 'deconvolution'").iloc[0]
add("main deconvolution", f"−{abs(pc2['pooled_pct_of_gap']):.0f}%** of the older−young gap on GTEx mitochondrial age "
    f"(95% CI −{abs(pc2['ci_lo']):.0f}% to −{abs(pc2['ci_hi']):.0f}%)", ("main",))
r30b = t("30_training_contrasts.csv").set_index(["age_group", "score"]).loc[("old", "living_model")]
add("main prereg", f"by d {m(r30b['d'], 2)} and {abs(r30b['pct_of_own_gap']):.0f}% of the gap", ("main",))
ps2 = t("29_sample_sizes_presets.csv").set_index("scenario")["n (people, or per arm)"]
add("main sample size", f"a study needs {ps2['12-14 weeks of training, older adults']} people for training in older adults", ("main",))
acc = pa.loc["accelerometer"]
add("nb28 README accelerometer", f"+{acc['beta_per_SD']:.3f}\n  (95% CI {m(acc['ci_low_per_SD'], 3)} to +{acc['ci_high_per_SD']:.3f})", ("README",))

bad = 0
for desc, text, docs in checks:
    norm = re.sub(r"\s+", " ", text)
    missing = [d for d in docs if norm not in TEXT[d]]
    status = "ok " if not missing else "MISSING in " + ", ".join(missing)
    bad += bool(missing)
    print(f"[{status}] {desc}: “{norm}”")
print(f"\n{len(checks) - bad} of {len(checks)} quoted numbers found")

# The web page computes its numbers from web/data.js, so it is current exactly when data.js was exported after the
# newest result table (scripts/export_web_data.py).
newest = max(T.glob("*.csv"), key=lambda p: p.stat().st_mtime)
web_js = ROOT / "web" / "data.js"
web_stale = web_js.stat().st_mtime < newest.stat().st_mtime
print("web page data: " + (f"STALE (older than {newest.name}); run scripts/export_web_data.py" if web_stale else "up to date"))
sys.exit(1 if bad or web_stale else 0)
