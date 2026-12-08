import zipfile

import numpy as np
import pandas as pd
import pytest

from pbatlas.enrich import (make_ranking, n_enriched, prerank, read_gmt, restrict_sets,
                            set_rank)

GMT = "SET_A\tdesc\tg1\tg2\tg2\tg3\nSET_B\thttp://x\tg4\tg5\n\nBROKEN\tonly\n"


def test_read_gmt_plain_and_zip(tmp_path):
    p = tmp_path / "s.gmt"
    p.write_text(GMT, encoding="utf-8")
    sets = read_gmt(p)
    assert sets == {"SET_A": ["g1", "g2", "g3"], "SET_B": ["g4", "g5"]}
    z = tmp_path / "s.gmt.zip"
    with zipfile.ZipFile(z, "w") as zf:
        zf.writestr("inner.gmt", GMT)
    assert read_gmt(z) == sets


def test_read_gmt_zip_needs_one_gmt(tmp_path):
    z = tmp_path / "bad.zip"
    with zipfile.ZipFile(z, "w") as zf:
        zf.writestr("a.gmt", GMT)
        zf.writestr("b.gmt", GMT)
    with pytest.raises(ValueError):
        read_gmt(z)


def test_restrict_sets_counts_only_tested_genes():
    sets = {"big": list("abcdef"), "small": ["a", "z1", "z2", "z3"]}
    out = restrict_sets(sets, universe=list("abcdeq"), min_size=3, max_size=10)
    assert out == {"big": list("abcde")}       # "small" has only 1 tested gene


def test_make_ranking_cleans_and_breaks_ties():
    s = pd.Series([1.0, np.nan, 3.0, 1.0, np.inf, -5.0, 2.0],
                  index=["b", "x", "c", "a", "y", "d", "d"])
    r = make_ranking(s)
    # NaN/inf dropped, duplicate "d" keeps the most extreme value, tie a/b broken by name
    assert list(r.index) == ["c", "a", "b", "d"]
    assert r["d"] == -5.0
    assert r.is_monotonic_decreasing


def _planted_ranking(n=2000, seed=0):
    rng = np.random.default_rng(seed)
    genes = [f"g{i}" for i in range(n)]
    stat = pd.Series(rng.normal(size=n), index=genes)
    up = genes[:40]
    down = genes[40:80]
    stat[up] += 4.0
    stat[down] -= 4.0
    rand = list(rng.choice(genes[80:], 40, replace=False))
    return stat, {"UP": up, "DOWN": down, "RANDOM": rand}


def test_prerank_recovers_planted_sets():
    stat, sets = _planted_ranking()
    res = prerank(stat, sets, permutations=200, seed=1, min_size=10)
    by = res.set_index("term")
    assert by.loc["UP", "nes"] > 2 and by.loc["UP", "fdr"] < 0.05
    assert by.loc["DOWN", "nes"] < -2 and by.loc["DOWN", "fdr"] < 0.05
    assert by.loc["RANDOM", "fdr"] > 0.25
    assert set_rank(res, "UP") == 1.0
    assert np.isnan(set_rank(res, "MISSING"))
    assert n_enriched(res, 0.25) == 2
    assert (res["set_size"] == 40).all()


def test_prerank_is_seed_deterministic():
    stat, sets = _planted_ranking(seed=3)
    a = prerank(stat, sets, permutations=100, seed=7, min_size=10)
    b = prerank(stat, sets, permutations=100, seed=7, min_size=10)
    pd.testing.assert_frame_equal(a, b)


def test_prerank_no_valid_sets_returns_empty():
    stat, _ = _planted_ranking()
    res = prerank(stat, {"tiny": ["g1", "g2"]}, permutations=50, min_size=15)
    assert res.empty and n_enriched(res) == 0
