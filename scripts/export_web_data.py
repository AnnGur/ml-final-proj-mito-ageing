"""Export results + two small linear models per tissue for the web explainer (web/index.html).

Run after notebooks 01-04 (02 optional: its sections show as pending if its new tables are missing):
    uv run python scripts/export_web_data.py

Writes web/data.js (window.MITO_DATA = {...}). No donor IDs are exported.

Models (refit here on the SAME training donors as notebook 02: same hold-out split and seed):
- explorer: L2 logistic regression on pathway scores + covariates (sex, death type, RIN, ischemic time)
- game:     L2 logistic regression on pathway scores only, scored on held-out donors
"""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mitoage import config as C, features, io, labels, modeling as M  # noqa: E402

warnings.filterwarnings("ignore")
T = C.TABLES
OUT = ROOT / "web" / "data.js"
N_SLIDERS = 8          # pathways exposed as sliders in the explorer
N_GAME_PATHWAYS = 8    # pathways shown per donor card in the game
MODEL_TISSUES = ["muscle_skeletal", "heart_left_ventricle", "artery_tibial",
                 "adipose_subcutaneous", "lung", "skin_sun_exposed_lower_leg"]
LABEL = {"muscle_skeletal": "Skeletal muscle", "heart_left_ventricle": "Heart (left ventricle)",
         "artery_tibial": "Tibial artery", "adipose_subcutaneous": "Subcutaneous fat",
         "liver": "Liver", "lung": "Lung", "skin_sun_exposed_lower_leg": "Skin (lower leg)"}



def evidence_map():
    """Notebook 22's evidence map plus the contrasts only notebook 24 has (years of training, immobilisation, the
    GSE9103 ageing anchor): raw effect with its bootstrap CI and the marker-fibre-adjusted effect (no CI there)."""
    ev = read("22_evidence_map.csv")
    if ev is None:
        return None
    ev = ev[~ev["block"].str.startswith("Rat") & ~ev["contrast"].str.startswith("Rat")]     # human data only
    new = read("24_contrasts_composition_adjusted.csv")
    if new is not None and "raw_lo" in new:
        new = new[~new["contrast"].isin(ev["contrast"])]
        add = pd.DataFrame({"block": new["block"], "contrast": new["contrast"], "score": new["score"], "kind": new["kind"],
                            "n": new["n"], "effect": new["raw"], "lo": new["raw_lo"], "hi": new["raw_hi"], "p": new["p_raw"],
                            "effect_fibre_adjusted": new["marker fibre"], "kept_pct": new["kept_pct_marker"]})
        ev = pd.concat([ev, add], ignore_index=True)
        order = list(dict.fromkeys(ev["block"]))
        ev = ev.assign(_b=ev["block"].map(order.index)).sort_values("_b", kind="stable").drop(columns="_b")
    return records(ev, 4)

def r(x, nd=4):
    """Round floats for compact JSON; NaN -> None."""
    if isinstance(x, (float, np.floating)):
        return None if not np.isfinite(x) else round(float(x), nd)
    return x


def records(df, nd=4):
    return [{k: r(v, nd) for k, v in row.items()} for row in df.to_dict("records")]


def read(name):
    p = T / name
    return pd.read_csv(p) if p.exists() else None


# ------------------------------------------------------------------ static results
def confounding():
    hb = read("01_hardy_by_age_group.csv")
    ov = read("01_tissue_overview.csv")
    return {"hardy_by_age": records(hb, 3), "overview": records(ov, 3)}


def ageing():
    assoc = read("03_age_associations.csv")
    assoc["effect_per_decade"] = assoc["coef"] * 10
    sizes = {k: len(v) for k, v in io.load_mito_pathways().items()}
    sig = assoc[assoc["fdr"] < 0.05].groupby("pathway").size()
    return {"assoc": records(assoc[["pathway", "tissue", "effect_per_decade", "fdr"]], 4),
            "n_tissues_sig": {k: int(v) for k, v in sig.items()},
            "pathway_size": sizes}


HUMAN_LABELS = {
    "Living ageing (old vs young)": ("check", "Living muscle, old vs young", "GSE97084 baseline biopsies, 52 adults"),
    "MetaMEx inactivity": ("check", "Inactivity (bed rest, immobilisation)", "MetaMEx, 16 studies"),
    "MetaMEx aerobic": ("human", "Aerobic, all ages", "MetaMEx, 21 studies"),
    "MetaMEx aerobic young": ("human", "Aerobic, young", "MetaMEx, 13 studies"),
    "MetaMEx aerobic elderly": ("human", "Aerobic, elderly", "MetaMEx, 7 studies"),
    "MetaMEx resistance": ("human", "Resistance, all ages", "MetaMEx, 21 studies"),
    "MetaMEx resistance young": ("human", "Resistance, young", "MetaMEx, 6 studies"),
    "MetaMEx resistance elderly": ("human", "Resistance, elderly", "MetaMEx, 13 studies"),
    "MetaMEx HIIT": ("human", "HIIT, all ages", "MetaMEx, 4 studies"),
    "HIIT young": ("human", "HIIT, young (18–30)", "GSE97084, 11 adults, 12 weeks"),
    "HIIT old": ("human", "HIIT, older (65–80)", "GSE97084, 8 adults, 12 weeks"),
    "RT young": ("human", "Resistance, young (18–30)", "GSE97084, 10 adults, 12 weeks"),
    "RT old": ("human", "Resistance, older (65–80)", "GSE97084, 8 adults, 12 weeks"),
    "CT young": ("human", "Combined, young (18–30)", "GSE97084, 7 adults, 12 weeks"),
    "CT old": ("human", "Combined, older (65–80)", "GSE97084, 7 adults, 12 weeks"),
}


def human():
    """Notebook 05: human training, inactivity and living-muscle ageing vs GTEx ageing; None if not run."""
    sig, comp, corr = read("05_pathway_signatures.csv"), read("05_signature_comparisons.csv"), read("05_signature_correlation.csv")
    if sig is None or comp is None or corr is None:
        return None
    sig = sig.set_index(sig.columns[0])
    corr = corr.set_index(corr.columns[0])
    vs_age = comp[comp["reference"] == "GTEx ageing"].set_index("signature")
    rows = []
    for name, (group, label, source) in HUMAN_LABELS.items():
        if name not in sig.columns:
            continue
        rho = float(corr.loc[name, "GTEx ageing"])
        fdr = float(vs_age.loc[name, "fdr"]) if name in vs_age.index else None
        rows.append({"key": name, "group": group, "label": label, "source": source, "rho": r(rho, 3), "fdr": r(fdr, 4)})
    pts = {k: {p: r(float(v), 5) for p, v in sig[k].dropna().items()} for k in ["GTEx ageing"] + [x["key"] for x in rows]}
    return {"rows": rows, "signatures": pts}


def tool_data():
    """Notebook 29: the scoring tool's validation and the sample-size presets; None if not run."""
    pre, val = read("29_sample_sizes_presets.csv"), read("29_tool_validation.csv")
    ref_path = C.ROOT / "models" / "tool_reference.json"
    if pre is None or val is None or not ref_path.exists():
        return None
    ref = json.loads(ref_path.read_text())
    from mitoage import tool
    effects = [round(e, 2) for e in np.arange(0.20, 2.001, 0.01)]
    table = {f"{design}|{pw}": [next(iter(v for k, v in tool.sample_size(design, effect=e, power=pw).items() if k.startswith("n_")))
                                for e in effects]
             for design in ["paired", "two-arms"] for pw in [0.8, 0.9]}
    return {"presets": records(pre, 3), "effects": effects, "n_table": table, "gaps": {k: v["older_young_gap_median"] for k, v in ref["scores"].items()},
            "max_dz_difference": float((val["tool_dz"] - val["nb21_dz"]).abs().max())}


def activity_mr():
    """Notebook 28: physical activity -> blood mtDNA copy number MR (per SD of exposure); None if not run."""
    est, inst = read("28_mr_activity_estimates.csv"), read("28_mr_activity_instruments.csv")
    if est is None or inst is None:
        return None
    est = est[est["threshold"].isin(["p < 5e-8", "p < 5e-6"])]
    return {"estimates": records(est[["exposure", "threshold", "method", "n_snps", "beta_per_SD", "ci_low_per_SD",
                                      "ci_high_per_SD", "p"]], 4),
            "instruments": records(inst, 2)}


def alcohol():
    """Notebooks 26-27: alcohol-related liver disease cohorts and the alcohol -> mtDNA copy number MR; None if not run."""
    coh, rho, cons, mr = (read("26_alcohol_cohorts.csv"), read("26_alcohol_vs_ageing_exercise.csv"),
                          read("26_alcohol_consistent_pathways.csv"), read("27_mr_estimates.csv"))
    if coh is None or rho is None or cons is None or mr is None:
        return None
    cons = cons.sort_values("mean_log2fc")
    return {"cohorts": records(coh[["cohort", "control", "alcoholic_hepatitis", "cirrhosis"]]),
            "rho": records(rho[["cohort", "disease", "n_case", "n_healthy", "reference", "rho", "p_sample_perm", "q_fdr"]], 3),
            "n_consistent": int(len(cons)),
            "down": records(cons.head(8), 2), "up": records(cons.tail(6).iloc[::-1], 2),
            "mr": records(mr[mr["instrument_set"].isin(["main (p < 5e-8)", "without ADH region", "relaxed (p < 5e-6)"])]
                          [["instrument_set", "method", "n_snps", "beta", "ci_low", "ci_high", "p"]], 3)}


def autoencoder():
    """Notebook 33: autoencoder on MitoCarta genes; None if not run."""
    rec, auc, liv, dl, uc = (read("33_ae_reconstruction.csv"), read("33_ae_age_auc_folds.csv"), read("33_ae_living.csv"),
                             read("33_ae_training_deltas.csv"), read("33_ae_unit_correlations.csv"))
    if any(x is None for x in (rec, auc, liv, dl, uc)):
        return None
    m = auc.groupby("model")["auc"].mean()
    seeds = m[m.index.str.contains("seed")]
    e = liv.set_index(liv.columns[0])["autoencoder, 10-seed ensemble"]
    groups = ["GSE97084 older", "MASTERS placebo", "MASTERS metformin"]
    return {"reconstruction": records(rec, 3),
            "age_auc": [{"model": "All 728 genes", "auc": r(m["all 728 genes"], 3)},
                        {"model": "PCA, 8 numbers", "auc": r(m["PCA, 8 components"], 3)},
                        {"model": "Autoencoder, 8 numbers", "auc": r(seeds.mean(), 3),
                         "lo": r(seeds.min(), 3), "hi": r(seeds.max(), 3)},
                        {"model": "Autoencoder + 6 other tissues", "auc": r(m["autoencoder + 6 other tissues"], 3)}],
            "living_auc": {k: r(float(e[f"{k} age AUC"]), 3) for k in ["GSE164471", "GSE97084", "MASTERS"]},
            "training": [{"group": g, "younger": str(e[f"{g}: towards young"]), "dz": r(float(e[f"{g}: dz"]), 3),
                          "p": r(float(e[f"{g}: p"]), 4),
                          "deltas": [r(v, 3) for v in dl.loc[dl["group"] == g, "change_sd"]]} for g in groups],
            "units": records(uc.rename(columns={uc.columns[0]: "unit"}), 4),
            "pool": pool_data()}


def pool_data():
    """Notebook 34: the autoencoder on the GEO muscle pool; None if not run."""
    flow, auc, rec, w, q, lv, ser = (read("34_pool_flow.csv"), read("34_pool_age_auc.csv"), read("34_pool_reconstruction.csv"),
                                     read("34_pool_within_study_age.csv"), read("34_pool_within_study_age_pooled.csv"),
                                     read("34_pool_living.csv"), read("34_pool_series.csv"))
    if any(x is None for x in (flow, auc, rec, w, q, lv, ser)):
        return None
    last = flow.iloc[-1]
    e = lv.set_index(lv.columns[0])["pool autoencoder, 10-seed ensemble"]
    titles = ser.set_index("gse")["title"]
    w = w[w["score"] == "all 728 genes"].sort_values("rho", ascending=False)
    return {"samples": int(last["samples"]), "studies": int(last["series"]), "searched": int(flow.iloc[0]["series"]),
            "age_auc": records(auc, 3), "reconstruction": records(rec, 3),
            "living_auc": {k: r(float(e[f"{k} age AUC"]), 3) for k in ["GSE164471", "GSE97084", "MASTERS"]},
            "training": {g: {"younger": str(e[f"{g}: towards young"]), "dz": r(float(e[f"{g}: dz"]), 3)}
                         for g in ["GSE97084 older", "MASTERS placebo", "MASTERS metformin"]},
            "within": [{"gse": x.gse, "n": int(x.n), "ages": x.age_range, "rho": r(x.rho, 3), "title": titles.get(x.gse, "")}
                       for x in w.itertuples()],
            "pooled": records(q.rename(columns={q.columns[0]: "score"}), 4)}


def exact_age():
    """Notebook 35: exact-age ridge on living muscle, leave one study group out; None if not run."""
    per, pooled, ext, var, studies = (read("35_loso_per_study.csv"), read("35_loso_pooled.csv"), read("35_external.csv"),
                                      read("35_variants.csv"), read("35_studies.csv"))
    if any(x is None for x in (per, pooled, ext, var, studies)):
        return None
    pooled = pooled.rename(columns={pooled.columns[0]: "model"})
    var = var.rename(columns={var.columns[0]: "variant"})
    e = ext.set_index(ext.columns[0])["living exact-age ridge (new)"]
    genes = None
    gs, rs, p36 = read("36_gene_sets.csv"), read("36_random_sets.csv"), read("36_per_study.csv")
    if gs is not None and rs is not None and p36 is not None:      # notebook 36: all genes
        gs = gs.rename(columns={gs.columns[0]: "set"})
        genes = {"sets": records(gs[["set", "genes", "pooled rho", "ci_lo", "ci_hi", "studies with rho > 0", "of",
                                     "mean error (y)"]], 4),
                 "random": [r(float(v), 4) for v in rs["pooled rho"]],
                 "per_study": records(p36[p36["feature set"] == "all expressed genes"][["study", "rho", "mae"]], 3)}
    return {"people": int(studies["people"].sum()), "studies": int(len(studies)), "genes": genes,
            "per_study": records(per[["study", "model", "people", "rho", "mae", "mae_guess"]], 3),
            "pooled": records(pooled, 3), "variants": records(var, 3),
            "training": {g: {"younger": str(e[f"{g}: towards young"]), "dz": r(float(e[f"{g}: dz"]), 3),
                             "years": r(float(e[f"{g}: mean change (years)"]), 2)}
                         for g in ["GSE97084 older", "MASTERS placebo", "MASTERS metformin"]}}


def robustness():
    """Notebooks 03 (ventilator split), 05 (sample-level null), 06 (covariate ladder) and 07 (tuning, external)."""
    need = ["03_age_ventilator_vs_other.csv", "05_sample_permutation.csv", "05_signature_correlation.csv",
            "06_gain_extended_covariates.csv", "06_ventilator_extended.csv", "06_ladder_associations.csv",
            "06_exercise_vs_adjusted_ageing.csv", "07_tuned_vs_untuned.csv", "07_external_validation.csv",
            "07_training_model_score_change.csv"]
    if any(read(n) is None for n in need):
        return None
    corr = read("05_signature_correlation.csv"); corr = corr.set_index(corr.columns[0])
    indep = {"HIIT young": -1, "HIIT old": -1, "RT young": -1, "RT old": -1, "CT young": -1, "CT old": -1,
             "MetaMEx aerobic": -1, "MetaMEx inactivity": +1}
    signs = [{"key": k, "label": HUMAN_LABELS[k][1], "source": HUMAN_LABELS[k][2], "rho": r(float(corr.loc[k, "GTEx ageing"]), 3),
              "expected": e} for k, e in indep.items() if k in corr.index]
    from scipy.stats import binomtest
    m16 = read("16_pathway_signatures_vs_ageing.csv")
    if m16 is not None:                                     # MASTERS placebo arm: an independent training study
        row = m16[m16["signature"] == "MASTERS: placebo + training"]
        if len(row):
            signs.append({"key": "MASTERS placebo", "label": "Resistance, older (65+), 14 weeks", "source": "MASTERS",
                          "rho": r(float(row["rho_vs_GTEx_ageing"].iloc[0]), 3), "expected": -1})
    hits = sum(np.sign(s["rho"]) == s["expected"] for s in signs)
    tv = read("07_tuned_vs_untuned.csv")
    ladder = read("06_ladder_associations.csv")
    return {
        "vent_split": records(read("03_age_ventilator_vs_other.csv"), 3),
        "sample_perm": records(read("05_sample_permutation.csv"), 4),
        "signs": signs, "sign_hits": int(hits), "sign_p": r(binomtest(hits, len(signs), 0.5, alternative="greater").pvalue, 4),
        "gain_ext": records(read("06_gain_extended_covariates.csv"), 4),
        "vent_ext": records(read("06_ventilator_extended.csv"), 4),
        "ladder": records(ladder, 3),
        "exercise_adj": records(read("06_exercise_vs_adjusted_ageing.csv").query("not signature.str.startswith('Rat')", engine="python"), 3),
        "tuning_max_change": r(float((tv["auc_mean"] - tv["untuned_auc"]).abs().max()), 3),
        "tuning_linear_wins": int(tv["family"].isin(["logreg", "svm_linear"]).sum()), "tuning_cells": int(len(tv)),
        "external": records(read("07_external_validation.csv").drop(columns=["params"]), 4),
        "training_score": records(read("07_training_model_score_change.csv"), 4),
        # notebook 06 section 4b: train on ventilator donors, test on all other donors; optional
        "vent_transfer": (None if read("06_ventilator_to_other_transfer.csv") is None else
                          records(read("06_ventilator_to_other_transfer.csv"), 4)),
        # notebook 06 section 4c: young/old matched 1:1 within each death type; optional
        "hardy_matched": (None if read("06_hardy_matched.csv") is None else records(read("06_hardy_matched.csv"), 4)),
        # notebook 08: second living cohort (GSE164471), GTEx-scale scores only; optional
        "loco": (None if read("17_living_model_loco.csv") is None else records(read("17_living_model_loco.csv"), 4)),
        "external3": (None if read("16_masters_young_vs_older.csv") is None else
                      records(read("16_masters_young_vs_older.csv"), 4)),
        "external2": (None if read("08_external_gse164471.csv") is None else
                      records(read("08_external_gse164471.csv").query("scale == 'GTEx scale'").drop(columns=["scale"]), 4)),
    }


def mito_age():
    """Notebook 09: mitochondrial age estimate (all donors 20-79). None if 09 has not been run."""
    names = ["09_age_models_cv.csv", "09_best_mito_age_model.csv", "09_confounding_check.csv",
             "09_external_living_muscle.csv", "09_pathway_coefficients.csv", "09_oof_predictions.csv"]
    if any(read(n) is None for n in names):
        return None
    cv, best = read(names[0]), read(names[1]).rename(columns={"Unnamed: 0": "tissue"})
    conf = read(names[2])
    ext = read(names[3]).drop(columns=["params"], errors="ignore")
    coefs = read(names[4]).set_index("Unnamed: 0")
    oof = read(names[5]).set_index("Unnamed: 0")
    age = io.load_subjects().set_index("donor")["age_mid"]
    sample_age = pd.Series([age.get(io.donor_id(s)) for s in oof.index], index=oof.index, dtype=float)
    calib = {}
    for _, b in best.iterrows():
        fs, m = b["best_mito_model"].split(" · ")
        pred = oof[f"{b['tissue']}|{fs}|{m}"].dropna()
        g = pd.DataFrame({"age": sample_age.loc[pred.index], "pred": pred}).groupby("age")["pred"].agg(["mean", "size"])
        calib[b["tissue"]] = [{"age": float(a), "pred": r(v["mean"], 2), "n": int(v["size"])} for a, v in g.iterrows()]
    top = {}
    for t in coefs.columns:
        c = coefs[t].dropna()
        c = c[c.abs() > 1e-3].sort_values()
        top[t] = [{"pathway": k, "coef": r(v, 3)} for k, v in pd.concat([c.head(4), c.tail(4)]).drop_duplicates().items()]
    mito_models = cv[cv["features"] == "mito_genes"].pivot(index="model", columns="tissue", values="mae_years")
    return {"summary": records(best, 4), "conf": records(conf, 4), "calib": calib, "external": records(ext, 4),
            "top_pathways": top,
            "mito_models": {"models": list(mito_models.index), "tissues": list(mito_models.columns),
                            "mae": [[r(v, 2) for v in row] for row in mito_models.values]},
            "pathway_mae": {t: r(v, 2) for t, v in cv[(cv["features"] == "pathways") & (cv["model"] != "median_baseline")]
                            .groupby("tissue")["mae_years"].min().items()},
            "training": None if read("12_training_mito_age_change.csv") is None else
                records(read("12_training_mito_age_change.csv").query("arm == 'all arms'"), 4),
            "training_all": None if read("12_training_mito_age_change.csv") is None else
                records(read("12_training_mito_age_change.csv").query("age != 'both'"), 4),
            "training_relative": None if read("15_training_amount_vs_composition.csv") is None else
                records(read("15_training_amount_vs_composition.csv"), 4),
            "pooled": None if read("17_pooled_meta.csv") is None else records(read("17_pooled_meta.csv"), 4),
            "moderators": None if read("17_effect_moderators.csv") is None else records(read("17_effect_moderators.csv"), 4),
            "met_vs_training": None if read("17_metformin_vs_training.csv") is None else records(read("17_metformin_vs_training.csv"), 4),
            "conformal_gtex": None if read("19_conformal_gtex_coverage.csv") is None else
                records(read("19_conformal_gtex_coverage.csv").query("alpha == 0.1"), 4),
            "conformal_living": None if read("19_conformal_living_transfer.csv") is None else
                records(read("19_conformal_living_transfer.csv").query("alpha == 0.1"), 4),
            "sarcopenia": None if read("20_sarcopenia_effects.csv") is None else records(read("20_sarcopenia_effects.csv"), 4),
            "sarcopenia_loco": None if read("20_sarcopenia_loco.csv") is None else records(read("20_sarcopenia_loco.csv"), 4),
            "bed_rest": None if read("21_bed_rest_effects.csv") is None else records(read("21_bed_rest_effects.csv"), 4),
            "evidence_map": evidence_map(),
            "pooled_fibre": None if read("22_pooled_training_fibre.csv") is None else records(read("22_pooled_training_fibre.csv"), 4),
            "interventions": None if read("16_intervention_effects.csv") is None else
                records(read("16_intervention_effects.csv"), 4),
            "adjusted": None if read("15_mito_age_vs_extended_covariates.csv") is None else
                records(read("15_mito_age_vs_extended_covariates.csv"), 4),
            "ladder15": None if read("15_mito_age_ladder.csv") is None else records(read("15_mito_age_ladder.csv"), 4),
            "in_step": None if read("11_tissue_pairs.csv") is None else {
                "pairs": records(read("11_tissue_pairs.csv").query("gap == 'adjusted + technical'")
                                 .sort_values("rho", ascending=False)[["pair", "n_donors", "rho", "fdr"]], 3),
                "factor": records(read("11_shared_factor.csv"), 3)[0]}}


def nb02_results():
    """Notebook 02's new tables; None if 02 has not been re-run with the new sections."""
    gain, vent, hold = read("02_gain_over_covariates.csv"), read("02_cv_ventilator_only.csv"), read("02_holdout_results.csv")
    if gain is None or vent is None or hold is None or "test_auc_ci_low" not in hold.columns:
        return None
    cv = read("02_cv_all_tissues.csv")
    best = (cv.sort_values("roc_auc_mean", ascending=False).groupby(["tissue", "feature_set"]).head(1))
    vent_best = (vent.sort_values("roc_auc_mean", ascending=False).groupby(["tissue", "feature_set"]).head(1))
    return {"gain": records(gain, 4),
            "ventilator": records(vent_best[["tissue", "feature_set", "model", "roc_auc_mean", "roc_auc_sd",
                                             "n_young", "n_old"]], 4),
            "holdout": records(hold, 4),
            "cv_best": records(best[["tissue", "feature_set", "model", "roc_auc_mean", "roc_auc_sd"]], 4),
            "cv_all": records(cv[["tissue", "feature_set", "model", "lecture", "roc_auc_mean", "roc_auc_sd"]], 3)}


# ------------------------------------------------------------------ models
def linear_export(pipe):
    """Pipeline (features -> StandardScaler -> LogisticRegression) as plain numbers."""
    names = list(pipe[:-2].get_feature_names_out())
    sc, lr = pipe.named_steps["scale"], pipe.named_steps["model"]
    return {"features": names, "mean": [r(v, 5) for v in sc.mean_], "scale": [r(v, 5) for v in sc.scale_],
            "coef": [r(v, 5) for v in np.ravel(lr.coef_)], "intercept": r(float(lr.intercept_[0]), 5)}


def models():
    pathways, mito = io.load_mito_pathways(), io.load_mitocarta_genes()
    explorer, game = {}, {}
    for t in MODEL_TISSUES:
        X, meta = io.build_dataset(t)
        y = labels.age_binary(meta)
        keep = y.notna()
        X, meta, y = X[keep], meta[keep], y[keep].astype(int)
        tr, te = M.holdout_split(y, meta["donor"])          # identical to notebook 02
        Xc = features.add_covariates(X, meta)

        # ---- explorer: pathways + covariates
        pe = M.make_pipeline("pathways+cov", "logreg_l2", mito_genes=mito, pathways=pathways).fit(Xc.loc[tr], y.loc[tr])
        lin = linear_export(pe)
        F = pe[:-2].transform(Xc.loc[tr])                     # training-donor feature matrix
        pw_names = [f for f in lin["features"] if not f.startswith(features.COV_PREFIX)]
        coef = pd.Series(lin["coef"], index=lin["features"])
        sliders = coef[pw_names].abs().sort_values(ascending=False).head(N_SLIDERS).index.tolist()
        presets = {}
        for lab, grp in [("young", 0), ("old", 1)]:
            sub = F[y.loc[tr].values == grp]
            presets[lab] = {f: r(float(sub[f].median()), 4) for f in pw_names}
        rng = {f: [r(float(F[f].quantile(0.02)), 4), r(float(F[f].quantile(0.98)), 4)] for f in sliders}
        num = {c: [r(float(meta.loc[tr, c].quantile(q)), 1) for q in (0.02, 0.5, 0.98)] for c in features.COV_NUM}
        explorer[t] = {**lin, "sliders": sliders, "slider_range": rng, "presets": presets,
                       "covariate_range": num, "n_train": int(len(tr))}

        # ---- game: pathways only, held-out donors
        pg = M.make_pipeline("pathways", "logreg_l2", mito_genes=mito, pathways=pathways).fit(X.loc[tr], y.loc[tr])
        Ftr, Fte = pg[:-1].transform(X.loc[tr]), pg[:-1].transform(X.loc[te])   # scaled scores (training z)
        Ftr = pd.DataFrame(Ftr, columns=pg[:-1].get_feature_names_out())
        Fte = pd.DataFrame(Fte, columns=Ftr.columns, index=te)
        gcoef = pd.Series(np.ravel(pg[-1].coef_), index=Ftr.columns)
        shown = gcoef.abs().sort_values(ascending=False).head(N_GAME_PATHWAYS).index.tolist()
        prob = pg.predict_proba(X.loc[te])[:, 1]
        donors = []
        for i, s in enumerate(te):
            donors.append({"z": [r(float(Fte.loc[s, p]), 2) for p in shown], "old": int(y.loc[s]),
                           "p_old": r(float(prob[i]), 3), "sex": meta.loc[s, "sex"],
                           "hardy": meta.loc[s, "hardy"] if pd.notna(meta.loc[s, "hardy"]) else "missing",
                           "bracket": meta.loc[s, "age_bracket"]})
        from sklearn.metrics import roc_auc_score
        game[t] = {"pathways": shown, "coef": [r(float(gcoef[p]), 3) for p in shown], "donors": donors,
                   "test_auc": r(roc_auc_score(y.loc[te], prob), 3)}
        print(f"{t}: train {len(tr)} test {len(te)} | game AUC {game[t]['test_auc']}")
        del X, Xc
    return explorer, game


def main():
    explorer, game = models()
    data = {"labels": LABEL, "model_tissues": MODEL_TISSUES, "confounding": confounding(), "ageing": ageing(),
            "nb02": nb02_results(), "human": human(), "alcohol": alcohol(), "activity_mr": activity_mr(), "autoencoder": autoencoder(), "exact_age": exact_age(), "tool": tool_data(), "robust": robustness(), "mito_age": mito_age(), "explorer": explorer, "game": game}
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text("window.MITO_DATA = " + json.dumps(data, separators=(",", ":"), allow_nan=False) + ";\n")
    print(f"wrote {OUT} ({OUT.stat().st_size / 1e6:.2f} MB) | nb02 section: {'yes' if data['nb02'] else 'pending'}")


if __name__ == "__main__":
    main()
