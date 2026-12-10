import gzip

import pandas as pd

from mitoage import screen


def test_series_samples_reads_titles_and_characteristics(tmp_path, monkeypatch):
    d = tmp_path / "GSE1"
    d.mkdir()
    lines = [
        '!Series_title\t"x"',
        '!Sample_title\t"pre.1"\t"post.1"',
        '!Sample_geo_accession\t"GSM1"\t"GSM2"',
        '!Sample_characteristics_ch1\t"subjectid: 1"\t"subjectid: 1"',
        '!Sample_characteristics_ch1\t"time point: pre"\t"time point: post"',
        '!Sample_description\t"Library name: A"\t"Library name: B"',
    ]
    with gzip.open(d / "GSE1_series_matrix.txt.gz", "wt") as f:
        f.write("\n".join(lines) + "\n")
    monkeypatch.setattr(screen, "RAW", tmp_path)
    s = screen.series_samples("GSE1")
    assert list(s["title"]) == ["pre.1", "post.1"]
    assert list(s["ch:time point"]) == ["pre", "post"]
    assert list(screen._library(s)) == ["A", "B"]


def test_contrast_list_is_consistent():
    for c in screen.STUDIES:
        assert hasattr(screen, c.loader), c.loader
        assert c.design in ("paired", "change, two arms", "two groups")
        if c.design != "paired":
            assert len(c.groups) == 2
        else:
            assert c.before and c.after
    assert sum(c.kind == "control" for c in screen.STUDIES) == 1
