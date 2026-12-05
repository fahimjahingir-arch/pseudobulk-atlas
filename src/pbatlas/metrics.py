"""scIB-style integration metrics (Luecken et al. 2022), plus one dataset-specific check.

Batch removal (higher = better mixed): batch ASW, graph iLISI, graph connectivity.
Bio conservation (higher = better): cell-type ASW, graph cLISI, NMI/ARI of Leiden vs labels.
All graph metrics take a symmetric weighted connectivity matrix, so graph-only methods
(BBKNN) and embedding methods are scored on the same footing. ASW needs an embedding.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from sklearn.metrics import (adjusted_rand_score, normalized_mutual_info_score, roc_auc_score,
                             silhouette_samples, silhouette_score)


def _codes(labels) -> tuple[np.ndarray, int]:
    codes, uniq = pd.factorize(np.asarray(labels))
    return codes, len(uniq)


def celltype_asw(X: np.ndarray, labels) -> float:
    """Silhouette of cell-type labels, rescaled from [-1, 1] to [0, 1]."""
    return float((silhouette_score(X, np.asarray(labels)) + 1) / 2)


def batch_asw(X: np.ndarray, batches, labels) -> float:
    """scIB batch ASW: within each cell type, 1 - |silhouette of batch labels|, averaged over
    cells of that type, then over cell types. 1 = batches perfectly overlapping."""
    batches, labels = np.asarray(batches), np.asarray(labels)
    per_type = []
    for ct in pd.unique(labels):
        m = labels == ct
        if len(np.unique(batches[m])) < 2 or m.sum() < 3:
            continue
        s = silhouette_samples(X[m], batches[m])
        per_type.append(np.mean(1 - np.abs(s)))
    return float(np.mean(per_type)) if per_type else float("nan")


def _row_normalize(G: sp.spmatrix) -> sp.csr_matrix:
    G = sp.csr_matrix(G, dtype=np.float64)
    deg = np.asarray(G.sum(axis=1)).ravel()
    deg[deg == 0] = 1.0
    return sp.diags(1.0 / deg) @ G


def graph_lisi(G: sp.spmatrix, labels) -> np.ndarray:
    """Per-cell inverse Simpson index of ``labels`` over each cell's weighted graph neighbours.

    Simplification of scIB's graph LISI: neighbour weights are the row-normalized
    connectivities (self excluded) instead of a perplexity-calibrated Gaussian over
    shortest-path distances. Range 1 (all neighbours one label) .. n_labels (uniform).
    """
    codes, n = _codes(labels)
    P = _row_normalize(G)
    onehot = sp.csr_matrix((np.ones(len(codes)), (np.arange(len(codes)), codes)), shape=(len(codes), n))
    frac = np.asarray((P @ onehot).todense())
    simpson = (frac ** 2).sum(axis=1)
    isolated = np.asarray(G.sum(axis=1)).ravel() == 0
    simpson[isolated] = 1.0
    return 1.0 / simpson


def ilisi(G: sp.spmatrix, batches) -> float:
    """Median graph iLISI scaled to [0, 1]: 0 = no mixing, 1 = neighbours split evenly."""
    _, n = _codes(batches)
    return float((np.median(graph_lisi(G, batches)) - 1) / (n - 1))


def clisi(G: sp.spmatrix, labels) -> float:
    """Median graph cLISI scaled to [0, 1]: 1 = neighbours all share the cell's label."""
    _, n = _codes(labels)
    return float((n - np.median(graph_lisi(G, labels))) / (n - 1))


def graph_connectivity(G: sp.spmatrix, labels) -> float:
    """scIB graph connectivity: mean over cell types of the fraction of that type's cells in the
    largest connected component of the type-restricted subgraph."""
    G = sp.csr_matrix(G)
    labels = np.asarray(labels)
    out = []
    for ct in pd.unique(labels):
        idx = np.flatnonzero(labels == ct)
        _, comp = connected_components(G[idx][:, idx], directed=False)
        out.append(np.bincount(comp).max() / len(idx))
    return float(np.mean(out))


def leiden_nmi_ari(G: sp.spmatrix, labels, resolutions=(0.2, 0.4, 0.6, 0.8, 1.0, 1.2),
                   seed: int = 0) -> dict:
    """Leiden on the graph at several resolutions; keep the one with the best NMI to labels
    (as scIB does), and also report how strongly those clusters track a second labelling."""
    import igraph as ig
    import leidenalg

    G = sp.csr_matrix(G)
    src, dst = sp.triu(G, k=1).nonzero()
    w = np.asarray(G[src, dst]).ravel()
    graph = ig.Graph(n=G.shape[0], edges=list(zip(src.tolist(), dst.tolist())), directed=False)
    graph.es["weight"] = w.tolist()
    labels = np.asarray(labels)
    best = None
    for r in resolutions:
        part = leidenalg.find_partition(graph, leidenalg.RBConfigurationVertexPartition,
                                        weights="weight", resolution_parameter=r, seed=seed,
                                        n_iterations=2)
        cl = np.asarray(part.membership)
        nmi = normalized_mutual_info_score(labels, cl)
        if best is None or nmi > best["nmi"]:
            best = {"nmi": float(nmi), "ari": float(adjusted_rand_score(labels, cl)),
                    "resolution": r, "n_clusters": int(cl.max() + 1), "clusters": cl}
    return best


def smoothed_score_auroc(G: sp.spmatrix, score: np.ndarray, positive: np.ndarray, labels) -> dict:
    """How well a per-cell score separates two conditions, before and after averaging it over
    each cell's graph neighbours, within each cell type (mean over types).

    Graph-based downstream steps (clustering, smoothing, imputation) see neighbourhood averages.
    If integration mixes stimulated and control cells as neighbours, the smoothed score loses its
    ability to tell them apart: a direct readout of how much condition signal the graph erased.
    """
    score, positive, labels = np.asarray(score, float), np.asarray(positive, bool), np.asarray(labels)
    smoothed = _row_normalize(G) @ score
    raw_auc, sm_auc = [], []
    for ct in pd.unique(labels):
        m = labels == ct
        if positive[m].all() or (~positive[m]).all():
            continue
        raw_auc.append(roc_auc_score(positive[m], score[m]))
        sm_auc.append(roc_auc_score(positive[m], smoothed[m]))
    return {"raw_auroc": float(np.mean(raw_auc)), "smoothed_auroc": float(np.mean(sm_auc))}


def scib_overall(batch_scores: dict, bio_scores: dict, w_bio: float = 0.6) -> dict:
    """scIB aggregate: mean of available batch metrics, mean of bio metrics, 0.6/0.4 weighting."""
    b = np.nanmean([v for v in batch_scores.values() if v is not None])
    c = np.nanmean([v for v in bio_scores.values() if v is not None])
    return {"batch_correction": float(b), "bio_conservation": float(c),
            "overall": float(w_bio * c + (1 - w_bio) * b)}
