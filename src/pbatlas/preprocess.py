"""Normalization, HVG selection and embedding. Raw counts are kept in ``layers['counts']``."""

from __future__ import annotations

import anndata as ad
import scanpy as sc


def normalize_and_embed(adata: ad.AnnData, n_top_genes: int = 2000, hvg_batch_key: str | None = "sample",
                        n_pcs: int = 30, n_neighbors: int = 15, leiden_resolution: float = 0.8,
                        seed: int = 0) -> ad.AnnData:
    """Library-size normalize + log1p, seurat_v3 HVGs on raw counts, PCA, kNN, UMAP, Leiden."""
    adata.layers["counts"] = adata.X.copy()
    # seurat_v3 HVG works on counts and is fit per batch, so a donor-specific gene can't dominate
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes, flavor="seurat_v3",
                                batch=f"obs.{hvg_batch_key}" if hvg_batch_key else None,
                                use="layers.counts")
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.tl.pca(adata, n_comps=n_pcs, mask="var.highly_variable", random_state=seed)
    sc.pp.neighbors(adata, n_neighbors=n_neighbors, n_pcs=n_pcs, random_state=seed)
    sc.tl.umap(adata, random_state=seed)
    sc.tl.leiden(adata, resolution=leiden_resolution, random_state=seed, flavor="igraph",
                 n_iterations=2, directed=False)
    return adata
