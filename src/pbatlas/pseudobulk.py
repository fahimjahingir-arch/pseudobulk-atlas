"""Pseudobulk aggregation of raw UMI counts.

Each pseudobulk sample is the sum of raw counts over all cells sharing a (donor, condition,
cell type) combination. Summing raw counts (not log-normalised values) keeps the data on the
count scale a negative-binomial model such as DESeq2 expects, and turns the donor, not the
cell, into the unit of replication.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np
import pandas as pd
import scipy.sparse as sp


def _indicator(codes: np.ndarray, n_groups: int) -> sp.csr_matrix:
    """(n_groups x n_cells) 0/1 matrix with a 1 where cell j belongs to group i."""
    n = codes.shape[0]
    return sp.csr_matrix((np.ones(n, dtype=np.float64), (codes, np.arange(n))), shape=(n_groups, n))


def aggregate_counts(
    adata,
    keys: Sequence[str],
    layer: str | None = "counts",
    min_cells: int = 10,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sum raw counts per unique combination of ``keys`` in ``adata.obs``.

    Returns ``(counts, meta)``: ``counts`` is samples x genes (int64), ``meta`` has one row per
    sample with the key columns plus ``n_cells``. Samples with fewer than ``min_cells`` cells
    are dropped, because a sum over a handful of cells is dominated by sampling noise.
    """
    keys = list(keys)
    if not keys:
        raise ValueError("need at least one grouping key")
    X = adata.layers[layer] if layer is not None else adata.X
    obs = adata.obs[keys].astype(str)
    sample_id = obs.agg("|".join, axis=1)
    codes, uniques = pd.factorize(sample_id, sort=True)
    M = _indicator(codes, len(uniques))
    summed = M @ (X if sp.issparse(X) else sp.csr_matrix(X))
    summed = summed.toarray() if sp.issparse(summed) else np.asarray(summed)

    rounded = np.rint(summed)
    if not np.allclose(summed, rounded):
        raise ValueError(f"layer {layer!r} does not hold integer counts; pseudobulk needs raw UMIs")

    n_cells = np.bincount(codes, minlength=len(uniques))
    meta = pd.DataFrame([u.split("|") for u in uniques], columns=keys, index=uniques)
    meta["n_cells"] = n_cells
    counts = pd.DataFrame(rounded.astype(np.int64), index=uniques, columns=adata.var_names)

    keep = meta["n_cells"].to_numpy() >= min_cells
    return counts.loc[keep], meta.loc[keep]


def complete_pairs(meta: pd.DataFrame, donor_key: str, condition_key: str,
                   levels: Sequence[str]) -> pd.Index:
    """Index of samples whose donor has a sample in every condition level.

    A paired design (``~ donor + condition``) only gains from donors observed in both arms;
    a donor that lost one arm to the ``min_cells`` filter contributes nothing to the contrast.
    """
    present = meta.groupby(donor_key)[condition_key].agg(lambda s: set(s))
    ok = present[present.apply(lambda s: set(levels) <= s)].index
    return meta.index[meta[donor_key].isin(ok)]


def filter_genes(counts: pd.DataFrame, min_count: int = 10, min_samples: int = 3) -> pd.DataFrame:
    """Keep genes with at least ``min_count`` reads in at least ``min_samples`` samples."""
    keep = (counts >= min_count).sum(axis=0) >= min_samples
    return counts.loc[:, keep]
