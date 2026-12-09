import numpy as np
import pandas as pd
import pytest

from mitoage import tool


def test_detect_scale():
    rng = np.random.default_rng(0)
    counts = pd.DataFrame(rng.poisson(500, (50, 4)) * 10, index=[f"G{i}" for i in range(50)])
    assert tool.detect_scale(counts) == "counts"
    assert tool.detect_scale(counts / 7.3) == "tpm"
    assert tool.detect_scale(np.log2(counts / 7.3 + 1)) == "log2tpm"


def test_counts_to_log_tpm_uses_lengths():
    ann = tool._lengths().dropna().drop_duplicates("symbol").head(200)
    counts = pd.DataFrame({"s1": ann["length"].to_numpy() * 2, "s2": ann["length"].to_numpy() * 2}, index=ann["symbol"])
    X, notes = tool.to_log_tpm(counts, "counts")
    assert notes["scale"] == "counts"
    tpm = 2 ** X - 1
    assert np.allclose(tpm.sum(axis=1), 1e6, rtol=1e-3)         # TPM sums to a million
    assert np.allclose(tpm.iloc[0], tpm.iloc[0].mean(), rtol=1e-3)  # counts proportional to length -> equal TPM


def test_low_coverage_is_refused():
    X = pd.DataFrame(np.ones((3, 20)), columns=[f"NOTAGENE{i}" for i in range(20)], index=["a", "b", "c"])
    with pytest.raises(ValueError, match="too few model genes"):
        tool.score(X)


def test_paired_summary_and_groups():
    sc = pd.DataFrame({"living_model": [0, 1, 0, 2, 0, 1.5, 0, -1, 0, -0.5],
                       "gtex_mito_age": [40, 42, 40, 44, 40, 43, 40, 38, 40, 39]},
                      index=[f"x{i}" for i in range(10)])
    sheet = pd.DataFrame({"subject": [1, 1, 2, 2, 3, 3, 4, 4, 5, 5], "time": ["pre", "post"] * 5,
                          "arm": ["a"] * 6 + ["b"] * 4}, index=sc.index)
    d = tool.paired_changes(sc, sheet, "subject", "time", "pre", "post", "arm")
    assert list(d["living_model"]) == [1, 2, 1.5, -1, -0.5]
    ref = {"scores": {"living model": {"older_young_gap_median": 5.0}, "GTEx mito age": {"older_young_gap_median": 20.0}}}
    s = tool.summarise_changes(d, ref, "arm")
    a = s[(s.group == "a") & (s.score == "living_model")].iloc[0]
    assert a["mean_change"] == pytest.approx(1.5) and a["pct_of_older_young_gap"] == pytest.approx(30)
    assert "a − b" in set(s.group)


def test_sample_size_matches_known_values():
    assert tool.sample_size("paired", effect=1.1)["n_people"] == 9
    assert tool.sample_size("two-arms", effect=1.0)["n_per_arm"] == 17
    e = tool.sample_size("paired", n=9)["smallest_detectable_effect"]
    assert 1.0 < e < 1.1
