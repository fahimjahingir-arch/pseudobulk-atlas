import numpy as np
import pytest
import scipy.sparse as sp

from pbatlas.integrate import bbknn_graph, knn_graph_from_embedding
from pbatlas.metrics import (batch_asw, celltype_asw, clisi, graph_connectivity, graph_lisi, ilisi,
                             leiden_nmi_ari, scib_overall, smoothed_score_auroc)


def _blobs(shift_batch: float, seed: int = 0, n_per: int = 60):
    """2 cell types x 2 batches in 5-D. Cell types are 10 apart; batch B is offset by shift_batch."""
    rng = np.random.default_rng(seed)
    X, ct, b = [], [], []
    for t, centre in enumerate([0.0, 10.0]):
        for bi, off in enumerate([0.0, shift_batch]):
            pts = rng.normal(size=(n_per, 5))
            pts[:, 0] += centre
            pts[:, 1] += off
            X.append(pts)
            ct += [f"t{t}"] * n_per
            b += [f"b{bi}"] * n_per
    return np.vstack(X), np.array(ct), np.array(b)


@pytest.fixture(scope="module")
def mixed():
    return _blobs(shift_batch=0.0)


@pytest.fixture(scope="module")
def separated():
    return _blobs(shift_batch=12.0)


def test_asw_orders_mixed_above_separated(mixed, separated):
    Xm, ctm, bm = mixed
    Xs, cts, bs = separated
    assert batch_asw(Xm, bm, ctm) > 0.9
    assert batch_asw(Xs, bs, cts) < 0.3
    # cell types are cleanly separated in the mixed case
    assert celltype_asw(Xm, ctm) > 0.8


def test_ilisi_and_clisi(mixed, separated):
    Gm = knn_graph_from_embedding(mixed[0], n_neighbors=15)
    Gs = knn_graph_from_embedding(separated[0], n_neighbors=15)
    assert ilisi(Gm, mixed[2]) > 0.6
    assert ilisi(Gs, separated[2]) < 0.05
    assert clisi(Gm, mixed[1]) > 0.95
    assert clisi(Gs, separated[1]) > 0.95


def test_graph_lisi_hand_computed():
    # cell 0 has neighbours 1 (label a, w=1) and 2 (label b, w=1): Simpson 0.5 -> LISI 2
    # cell 3 is isolated -> LISI 1 by convention
    G = sp.csr_matrix(np.array([[0, 1, 1, 0], [1, 0, 0, 0], [1, 0, 0, 0], [0, 0, 0, 0]], float))
    lisi = graph_lisi(G, np.array(["a", "a", "b", "b"]))
    np.testing.assert_allclose(lisi, [2.0, 1.0, 1.0, 1.0])


def test_graph_connectivity():
    # type x: cells 0-1-2 connected; type y: 3 and 4 disconnected from each other
    G = sp.lil_matrix((5, 5))
    for i, j in [(0, 1), (1, 2), (3, 0), (4, 2)]:
        G[i, j] = G[j, i] = 1
    labels = np.array(["x", "x", "x", "y", "y"])
    assert graph_connectivity(G.tocsr(), labels) == pytest.approx((1.0 + 0.5) / 2)


def test_bbknn_takes_k_from_each_batch(separated):
    X, _, b = separated
    G, idx = bbknn_graph(X, b, neighbors_within_batch=4)
    assert idx.shape == (len(X), 8)
    for i in range(0, len(X), 37):
        assert (b[idx[i]] == "b0").sum() == 4 and (b[idx[i]] == "b1").sum() == 4
        assert idx[i, 0] == i  # sorted by distance, self first
    # forced cross-batch edges: BBKNN mixes batches that a plain kNN graph keeps apart
    assert ilisi(G, b) > ilisi(knn_graph_from_embedding(X, 8), b)
    assert (G != G.T).nnz == 0


def test_bbknn_rejects_tiny_batch():
    X = np.random.default_rng(0).normal(size=(10, 3))
    with pytest.raises(ValueError):
        bbknn_graph(X, np.array(["a"] * 8 + ["b"] * 2), neighbors_within_batch=3)


def test_leiden_recovers_cell_types(mixed):
    G = knn_graph_from_embedding(mixed[0], n_neighbors=15)
    res = leiden_nmi_ari(G, mixed[1], resolutions=(0.1, 0.5))
    assert res["nmi"] > 0.9 and res["ari"] > 0.9


def test_smoothing_erases_signal_only_when_neighbours_mixed(mixed, separated):
    # the per-cell score tracks batch ("condition") with noise
    rng = np.random.default_rng(1)
    for (X, ct, b), expect_drop in [(mixed, True), (separated, False)]:
        pos = b == "b1"
        score = pos * 1.0 + rng.normal(scale=0.7, size=len(b))
        r = smoothed_score_auroc(knn_graph_from_embedding(X, 15), score, pos, ct)
        if expect_drop:
            assert r["smoothed_auroc"] < r["raw_auroc"] - 0.1
        else:
            assert r["smoothed_auroc"] > 0.99


def test_scib_overall_weighting():
    o = scib_overall({"a": 1.0, "b": None}, {"c": 0.5, "d": 0.0})
    assert o["batch_correction"] == 1.0
    assert o["bio_conservation"] == 0.25
    assert o["overall"] == pytest.approx(0.6 * 0.25 + 0.4 * 1.0)
