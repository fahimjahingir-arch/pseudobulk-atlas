"""Batch integration methods that all return a kNN graph and, where one exists, an embedding.

Every method writes into ``adata``:
- ``obsm[f"X_{name}"]`` (not for BBKNN, which only produces a graph)
- ``obsp[f"{name}_connectivities"]`` (UMAP fuzzy-simplicial weights, symmetric)

so the metrics in :mod:`pbatlas.metrics` can score graph and embedding outputs the same way.
"""

from __future__ import annotations

import time

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from sklearn.neighbors import NearestNeighbors


def _fuzzy_graph(knn_idx: np.ndarray, knn_dist: np.ndarray, seed: int = 0) -> sp.csr_matrix:
    """UMAP fuzzy-simplicial-set connectivities from precomputed kNN (self in column 0)."""
    from umap.umap_ import fuzzy_simplicial_set

    n, k = knn_idx.shape
    g, _, _ = fuzzy_simplicial_set(sp.coo_matrix((n, 1)), n_neighbors=k, random_state=seed,
                                   metric="euclidean", knn_indices=knn_idx, knn_dists=knn_dist)
    g = sp.csr_matrix(g)
    g.setdiag(0)
    g.eliminate_zeros()
    return g


def knn_graph_from_embedding(X: np.ndarray, n_neighbors: int = 16, seed: int = 0) -> sp.csr_matrix:
    """Exact Euclidean kNN (including self) -> UMAP connectivities."""
    nn = NearestNeighbors(n_neighbors=n_neighbors).fit(X)
    dist, idx = nn.kneighbors(X)
    return _fuzzy_graph(idx, dist.astype(np.float32), seed=seed)


def bbknn_graph(X: np.ndarray, batches: np.ndarray, neighbors_within_batch: int = 8,
                seed: int = 0) -> tuple[sp.csr_matrix, np.ndarray]:
    """Batch-balanced kNN (Polanski et al. 2020), re-implemented with exact sklearn kNN.

    Each cell takes its ``neighbors_within_batch`` nearest cells from *every* batch, and the
    union is turned into UMAP connectivities, as in the reference package. (The ``bbknn``
    package hard-imports ``annoy``, which has no Windows/Python 3.13 wheel.) No trimming.
    Returns the connectivity matrix and the raw (n, k * n_batches) neighbor index array.
    """
    batches = np.asarray(batches)
    levels = pd.unique(batches)
    n, k = X.shape[0], neighbors_within_batch
    idx = np.empty((n, k * len(levels)), dtype=np.int64)
    dist = np.empty((n, k * len(levels)), dtype=np.float32)
    for j, b in enumerate(levels):
        members = np.flatnonzero(batches == b)
        if len(members) < k:
            raise ValueError(f"batch {b!r} has {len(members)} cells < neighbors_within_batch={k}")
        nn = NearestNeighbors(n_neighbors=k).fit(X[members])
        d, i = nn.kneighbors(X)
        idx[:, j * k:(j + 1) * k] = members[i]
        dist[:, j * k:(j + 1) * k] = d
    # fuzzy_simplicial_set expects each row sorted by distance with self first
    order = np.argsort(dist, axis=1, kind="stable")
    idx = np.take_along_axis(idx, order, axis=1)
    dist = np.take_along_axis(dist, order, axis=1)
    return _fuzzy_graph(idx, dist, seed=seed), idx


def run_none(adata: ad.AnnData, n_pcs: int = 30, n_neighbors: int = 16, seed: int = 0) -> dict:
    t = time.perf_counter()
    X = np.asarray(adata.obsm["X_pca"][:, :n_pcs])
    adata.obsm["X_none"] = X
    adata.obsp["none_connectivities"] = knn_graph_from_embedding(X, n_neighbors, seed)
    return {"method": "none", "output": "embedding", "seconds": time.perf_counter() - t}


def run_harmony(adata: ad.AnnData, batch_key: str, n_pcs: int = 30, n_neighbors: int = 16,
                theta: float = 2.0, max_iter: int = 20, seed: int = 0) -> dict:
    import harmonypy

    t = time.perf_counter()
    X = np.asarray(adata.obsm["X_pca"][:, :n_pcs], dtype=np.float64)
    ho = harmonypy.run_harmony(X, adata.obs[[batch_key]], [batch_key], theta=theta,
                               max_iter_harmony=max_iter, random_state=seed, verbose=False,
                               device="cpu")
    Z = np.asarray(ho.Z_corr.cpu().numpy() if hasattr(ho.Z_corr, "cpu") else ho.Z_corr)
    if Z.shape[0] != adata.n_obs:  # older harmonypy returns (n_pcs, n_cells)
        Z = Z.T
    adata.obsm["X_harmony"] = Z.astype(np.float32)
    adata.obsp["harmony_connectivities"] = knn_graph_from_embedding(adata.obsm["X_harmony"],
                                                                    n_neighbors, seed)
    return {"method": "harmony", "output": "embedding", "seconds": time.perf_counter() - t}


def run_bbknn(adata: ad.AnnData, batch_key: str, n_pcs: int = 30, neighbors_within_batch: int = 8,
              seed: int = 0) -> dict:
    t = time.perf_counter()
    X = np.asarray(adata.obsm["X_pca"][:, :n_pcs])
    g, _ = bbknn_graph(X, adata.obs[batch_key].astype(str).values, neighbors_within_batch, seed)
    adata.obsp["bbknn_connectivities"] = g
    return {"method": "bbknn", "output": "graph", "seconds": time.perf_counter() - t}


def run_scvi(adata: ad.AnnData, batch_key: str, n_latent: int = 10, n_hidden: int = 128,
             n_layers: int = 1, max_epochs: int = 50, n_neighbors: int = 16, seed: int = 0,
             counts_layer: str = "counts", hvg_key: str = "highly_variable") -> dict:
    """scVI (Lopez et al. 2018) on raw HVG counts, CPU, fixed epoch budget."""
    import scvi
    import torch

    t = time.perf_counter()
    scvi.settings.seed = seed
    torch.set_num_threads(max(1, torch.get_num_threads()))
    sub = adata[:, adata.var[hvg_key].values].copy()
    scvi.model.SCVI.setup_anndata(sub, layer=counts_layer, batch_key=batch_key)
    model = scvi.model.SCVI(sub, n_latent=n_latent, n_hidden=n_hidden, n_layers=n_layers)
    model.train(max_epochs=max_epochs, accelerator="cpu", early_stopping=False,
                enable_progress_bar=False, train_size=0.9, batch_size=256)
    adata.obsm["X_scvi"] = model.get_latent_representation().astype(np.float32)
    adata.obsp["scvi_connectivities"] = knn_graph_from_embedding(adata.obsm["X_scvi"], n_neighbors, seed)
    hist = model.history
    elbo_val = hist.get("elbo_validation")
    return {"method": "scvi", "output": "embedding", "seconds": time.perf_counter() - t,
            "epochs": max_epochs,
            "final_elbo_train": float(hist["elbo_train"].iloc[-1, 0]),
            "final_elbo_validation": float(elbo_val.iloc[-1, 0]) if elbo_val is not None else None,
            "elbo_train_history": hist["elbo_train"].iloc[:, 0].astype(float).tolist()}


def umap_from_graph(adata: ad.AnnData, name: str, seed: int = 0) -> np.ndarray:
    """UMAP layout of a method's graph, without touching the default neighbors slot."""
    key = f"{name}_nbrs"
    adata.uns[key] = {"connectivities_key": f"{name}_connectivities",
                      "distances_key": f"{name}_connectivities",
                      "params": {"method": "umap", "n_neighbors": 16}}
    sc.tl.umap(adata, neighbors_key=key, random_state=seed)
    emb = adata.obsm["X_umap"].copy()
    del adata.uns[key]
    return emb
