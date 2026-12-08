import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from pbatlas.de import (balanced_splits, deseq2_de, flip_condition, mock_condition,
                        n_significant, wilcoxon_de)
from pbatlas.pseudobulk import aggregate_counts, complete_pairs, filter_genes


@pytest.fixture
def pb_adata():
    # 2 donors x 2 conditions; donor d2/ctrl has only 1 cell
    X = np.array([
        [1, 0, 2],   # d1 ctrl
        [3, 1, 0],   # d1 ctrl
        [0, 5, 1],   # d1 stim
        [2, 2, 2],   # d1 stim
        [4, 0, 0],   # d2 ctrl
        [1, 1, 1],   # d2 stim
        [0, 0, 7],   # d2 stim
    ], dtype=np.float32)
    obs = pd.DataFrame({
        "donor": ["d1", "d1", "d1", "d1", "d2", "d2", "d2"],
        "condition": ["ctrl", "ctrl", "stim", "stim", "ctrl", "stim", "stim"],
    }, index=[f"c{i}" for i in range(7)])
    a = ad.AnnData(X=sp.csr_matrix(np.log1p(X)), obs=obs, var=pd.DataFrame(index=["g1", "g2", "g3"]))
    a.layers["counts"] = sp.csr_matrix(X)
    return a


def test_aggregate_known_sums(pb_adata):
    counts, meta = aggregate_counts(pb_adata, ["donor", "condition"], min_cells=1)
    assert list(counts.index) == ["d1|ctrl", "d1|stim", "d2|ctrl", "d2|stim"]
    np.testing.assert_array_equal(counts.loc["d1|ctrl"].to_numpy(), [4, 1, 2])
    np.testing.assert_array_equal(counts.loc["d1|stim"].to_numpy(), [2, 7, 3])
    np.testing.assert_array_equal(counts.loc["d2|stim"].to_numpy(), [1, 1, 8])
    assert meta["n_cells"].tolist() == [2, 2, 1, 2]
    assert counts.to_numpy().sum() == pb_adata.layers["counts"].sum()
    assert counts.dtypes.unique().tolist() == [np.dtype("int64")]


def test_min_cells_filter_and_complete_pairs(pb_adata):
    counts, meta = aggregate_counts(pb_adata, ["donor", "condition"], min_cells=2)
    assert "d2|ctrl" not in counts.index and len(counts) == 3
    keep = complete_pairs(meta, "donor", "condition", ["ctrl", "stim"])
    assert list(keep) == ["d1|ctrl", "d1|stim"]


def test_aggregate_rejects_non_integer_layer(pb_adata):
    with pytest.raises(ValueError, match="integer counts"):
        aggregate_counts(pb_adata, ["donor"], layer=None, min_cells=1)


def test_filter_genes():
    c = pd.DataFrame({"a": [10, 10, 10], "b": [10, 10, 0], "c": [100, 0, 0]})
    assert list(filter_genes(c, min_count=10, min_samples=2).columns) == ["a", "b"]


def test_balanced_splits_are_unique_halves():
    donors = [f"d{i}" for i in range(8)]
    splits = balanced_splits(donors)
    assert len(splits) == 35
    assert all(len(s) == 4 and s[0] == "d0" for s in splits)
    as_sets = {frozenset(s) for s in splits}
    assert len(as_sets) == 35
    # no split appears together with its complement
    assert not any(frozenset(set(donors) - s) in as_sets for s in as_sets)
    with pytest.raises(ValueError):
        balanced_splits(donors[:3])


def test_flip_and_mock_condition(pb_adata):
    obs = pb_adata.obs
    f = flip_condition(obs, "donor", "condition", ["d2"], ("ctrl", "stim"))
    assert f.tolist() == ["ctrl", "ctrl", "stim", "stim", "stim", "ctrl", "ctrl"]
    m = mock_condition(obs, "donor", ["d1"])
    assert m.tolist() == ["A"] * 4 + ["B"] * 3


def _simulate(n_donors=6, cells=60, n_genes=200, n_de=20, donor_sd=0.6, seed=0):
    """NB counts with donor random effects; of genes 0..n_de-1, even ones go up 4x and odd ones
    down 4x in stim. A symmetric effect keeps DESeq2's median-of-ratios size factors unbiased
    (all-up effects shift the median and push null genes slightly negative)."""
    rng = np.random.default_rng(seed)
    base = rng.lognormal(0.0, 1.0, n_genes)
    rows, obs = [], []
    for d in range(n_donors):
        donor_eff = rng.normal(0, donor_sd, n_genes)
        for cond in ("ctrl", "stim"):
            mu = base * np.exp(donor_eff)
            if cond == "stim":
                mu[0:n_de:2] *= 4.0
                mu[1:n_de:2] /= 4.0
            r = 5.0
            rows.append(rng.negative_binomial(r, r / (r + mu), size=(cells, n_genes)))
            obs += [(f"d{d}", cond)] * cells
    X = np.vstack(rows).astype(np.float32)
    obs = pd.DataFrame(obs, columns=["donor", "condition"],
                       index=[f"c{i}" for i in range(len(obs))])
    a = ad.AnnData(X=sp.csr_matrix(X), obs=obs, var=pd.DataFrame(index=[f"g{i}" for i in range(n_genes)]))
    a.layers["counts"] = a.X.copy()
    lib = X.sum(1, keepdims=True)
    a.X = sp.csr_matrix(np.log1p(X / lib * 1e4))
    return a


def test_deseq2_recovers_planted_effect_and_is_quiet_under_null():
    a = _simulate()
    counts, meta = aggregate_counts(a, ["donor", "condition"], min_cells=10)
    res = deseq2_de(counts, meta, "~donor + condition", "condition", "stim", "ctrl", n_cpus=1)
    sig = set(res.index[res["padj"].fillna(1) < 0.05])
    truth = {f"g{i}" for i in range(20)}
    assert len(sig & truth) >= 18          # power
    assert len(sig - truth) <= 3           # FDR roughly controlled
    up, down = [f"g{i}" for i in range(0, 20, 2)], [f"g{i}" for i in range(1, 20, 2)]
    assert (res.loc[up, "log2fc"] > 1.0).all() and (res.loc[down, "log2fc"] < -1.0).all()

    # between-donor mock split of ctrl only: nothing should be found
    ctrl = a[a.obs["condition"] == "ctrl"].copy()
    ctrl.obs["mock"] = mock_condition(ctrl.obs, "donor", ["d0", "d1", "d2"]).to_numpy()
    c2, m2 = aggregate_counts(ctrl, ["donor", "mock"], min_cells=10)
    null = deseq2_de(c2, m2, "~mock", "mock", "A", "B", n_cpus=1)
    assert n_significant(null) <= 2


def test_wilcoxon_inflates_under_donor_null():
    # the pseudoreplication effect in miniature: strong donor effects, no condition effect
    a = _simulate(n_de=0, donor_sd=0.8, cells=150, seed=1)
    ctrl = a[a.obs["condition"] == "ctrl"].copy()
    ctrl.obs["mock"] = mock_condition(ctrl.obs, "donor", ["d0", "d1", "d2"]).to_numpy()
    wx = wilcoxon_de(ctrl, "mock", "A", "B")
    assert list(wx.columns) == ["log2fc", "stat", "pval", "padj"]
    c2, m2 = aggregate_counts(ctrl, ["donor", "mock"], min_cells=10)
    pb = deseq2_de(c2, m2, "~mock", "mock", "A", "B", n_cpus=1)
    assert n_significant(wx) > 5 * max(n_significant(pb), 1)
