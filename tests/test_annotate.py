import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from pbatlas.annotate import (OTHER, UNASSIGNED, agreement, assign_from_scores, cluster_vote,
                              map_celltypist_labels, marker_scores, score_annotation)


def test_assign_from_scores_margin_and_floor():
    s = pd.DataFrame({"A": [1.0, 0.50, -0.2, 0.9], "B": [0.2, 0.45, -0.1, 0.1]})
    lab = assign_from_scores(s, min_score=0.0, min_margin=0.1)
    # row 1: gap 0.05 < 0.1 -> unassigned; row 2: best score -0.1 <= 0 -> unassigned
    assert list(lab) == ["A", UNASSIGNED, UNASSIGNED, "A"]


def test_cluster_vote_majority_ignores_unassigned_and_breaks_ties():
    labels = ["A", "A", "B", UNASSIGNED, UNASSIGNED, UNASSIGNED, "B", "A"]
    clusters = [0, 0, 0, 1, 1, 2, 2, 2]
    out = cluster_vote(labels, clusters)
    # cluster 0 -> A; cluster 1 has no usable labels; cluster 2 ties A/B -> alphabetical A
    assert list(out) == ["A", "A", "A", UNASSIGNED, UNASSIGNED, "A", "A", "A"]


def test_map_celltypist_labels():
    out = map_celltypist_labels(["Classical monocytes", "Non-classical monocytes", "MAIT cells",
                                 "Macrophages", "pDC", "Tcm/Naive helper T cells"])
    assert list(out) == ["CD14+ Monocytes", "FCGR3A+ Monocytes", "CD8 T cells", OTHER,
                         "Dendritic cells", "CD4 T cells"]


def test_marker_scores_pick_planted_population():
    rng = np.random.default_rng(0)
    genes = ["MS4A1", "CD79A", "LYZ", "CD14"] + [f"g{i}" for i in range(80)]
    X = rng.poisson(1.0, size=(100, len(genes))).astype(np.float32)
    X[:50, 0:2] += 20  # B markers
    X[50:, 2:4] += 20  # monocyte markers
    a = ad.AnnData(X=sp.csr_matrix(np.log1p(X)), var=pd.DataFrame(index=genes),
                   obs=pd.DataFrame(index=[f"c{i}" for i in range(100)]))
    s = marker_scores(a, {"B": ["MS4A1", "CD79A"], "Mono": ["LYZ", "CD14"]})
    lab = assign_from_scores(s)
    assert (lab[:50] == "B").all() and (lab[50:] == "Mono").all()


def test_marker_scores_missing_set_raises():
    a = ad.AnnData(X=np.ones((3, 2), np.float32), var=pd.DataFrame(index=["x", "y"]))
    with pytest.raises(ValueError):
        marker_scores(a, {"B": ["MS4A1"]})


def test_score_annotation_counts_unplaced_as_wrong():
    space = ["A", "B"]
    r = score_annotation(["A", "B", UNASSIGNED, OTHER], ["A", "A", "B", "B"], space)
    assert r["accuracy"] == 0.25
    assert r["frac_unassigned_or_other"] == 0.5
    assert r["accuracy_on_placed"] == 0.5


def test_agreement_identical():
    r = agreement(["A", "B", "A"], ["A", "B", "A"])
    assert r["frac_identical"] == 1.0 and r["cohen_kappa"] == 1.0


def test_lenient_mapping_only_adds_macrophage_labels():
    labels = ["Intermediate macrophages", "Classical monocytes", "Fibroblasts"]
    assert list(map_celltypist_labels(labels)) == [OTHER, "CD14+ Monocytes", OTHER]
    assert list(map_celltypist_labels(labels, lenient=True)) == ["CD14+ Monocytes", "CD14+ Monocytes", OTHER]
