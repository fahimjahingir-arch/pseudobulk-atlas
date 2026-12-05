import numpy as np
import pytest

from pbatlas.qc import (QCThresholds, compute_qc_metrics, doublet_benchmark, flag_low_quality,
                        mad, mad_outliers)


def test_qc_metrics_exact(tiny_adata):
    compute_qc_metrics(tiny_adata)
    o = tiny_adata.obs
    np.testing.assert_allclose(o["total_counts"], [20, 10, 5, 0, 10, 10])
    np.testing.assert_array_equal(o["n_genes_by_counts"], [3, 1, 5, 0, 3, 2])
    np.testing.assert_allclose(o["pct_counts_mt"], [25.0, 0.0, 20.0, 0.0, 0.0, 80.0])
    np.testing.assert_allclose(o["pct_counts_ribo"], [25.0, 100.0, 20.0, 0.0, 0.0, 0.0])
    assert tiny_adata.var["mt"].tolist() == [False, False, True, False, False]
    assert tiny_adata.var["ribo"].tolist() == [False, False, False, True, False]


def test_qc_metrics_dense_matches_sparse(tiny_adata):
    dense = tiny_adata.copy()
    dense.X = dense.X.toarray()
    compute_qc_metrics(tiny_adata)
    compute_qc_metrics(dense)
    for col in ["total_counts", "n_genes_by_counts", "pct_counts_mt"]:
        np.testing.assert_allclose(tiny_adata.obs[col], dense.obs[col])


def test_mad_and_outliers():
    x = np.array([1, 2, 3, 4, 100.0])
    assert mad(x) == 1.0
    assert mad_outliers(x, 3).tolist() == [False, False, False, False, True]
    assert mad_outliers(x, 3, "lower").sum() == 0
    assert mad_outliers(np.array([-100, 1, 2, 3, 4.0]), 3, "upper").sum() == 0
    with pytest.raises(ValueError):
        mad_outliers(x, 3, "sideways")


def test_zero_mad_flags_nothing():
    assert not mad_outliers(np.array([5, 5, 5, 5, 9.0]), 3).any()


def test_flag_low_quality_per_group(tiny_adata):
    thr = QCThresholds(nmads_counts=5, nmads_genes=5, nmads_mt=3, max_pct_mt=50, min_genes=2)
    flags = flag_low_quality(tiny_adata, thr, groupby="sample")
    # cell 5 has 80% mito (> 50 hard cap); cells 1 and 3 have < 2 genes
    assert flags["outlier_mt"].tolist() == [False, False, False, False, False, True]
    assert flags.loc["c1", "outlier_genes"] and flags.loc["c3", "outlier_genes"]
    assert flags["low_quality"].tolist() == [False, True, False, True, False, True]
    assert "low_quality" in tiny_adata.obs


def test_thresholds_from_dict_ignores_unknown_keys():
    thr = QCThresholds.from_dict({"nmads_mt": 2.5, "groupby": "sample"})
    assert thr.nmads_mt == 2.5 and thr.nmads_counts == 5.0


def test_doublet_benchmark_perfect_and_counts():
    truth = np.array([0, 0, 0, 1, 1], bool)
    scores = np.array([0.1, 0.2, 0.3, 0.8, 0.9])
    called = np.array([0, 0, 1, 1, 0], bool)
    b = doublet_benchmark(scores, called, truth)
    assert b["auroc"] == 1.0 and b["auprc"] == 1.0
    assert (b["tp"], b["fp"], b["fn"]) == (1, 1, 1)
    assert b["precision"] == 0.5 and b["recall"] == 0.5
    assert b["prevalence"] == pytest.approx(0.4)


def test_doublet_benchmark_needs_both_classes():
    with pytest.raises(ValueError):
        doublet_benchmark(np.ones(3), np.ones(3, bool), np.zeros(3, bool))
