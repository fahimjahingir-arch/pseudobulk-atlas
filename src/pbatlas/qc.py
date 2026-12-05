"""Cell-level quality control: QC metrics, per-sample MAD outlier flags, and doublet scoring.

Thresholds are adaptive (median +/- k * MAD computed within each sample) rather than fixed
cut-offs, because library size and mitochondrial fraction shift between 10x runs and between
conditions (IFN-beta stimulation changes total RNA content).
"""

from __future__ import annotations

from dataclasses import dataclass

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.metrics import average_precision_score, roc_auc_score, roc_curve

MITO_PREFIX = "MT-"
RIBO_PREFIXES = ("RPS", "RPL")


def _row_sums(X) -> np.ndarray:
    return np.asarray(X.sum(axis=1)).ravel()


def compute_qc_metrics(adata: ad.AnnData, mito_prefix: str = MITO_PREFIX) -> ad.AnnData:
    """Add total_counts, n_genes_by_counts, pct_counts_mt, pct_counts_ribo, log1p_total_counts to obs.

    Works on raw counts in ``adata.X``; modifies ``adata`` in place and returns it.
    """
    X = adata.X
    names = adata.var_names.str.upper()
    adata.var["mt"] = names.str.startswith(mito_prefix.upper())
    adata.var["ribo"] = names.str.startswith(RIBO_PREFIXES)
    total = _row_sums(X)
    n_genes = np.asarray((X > 0).sum(axis=1)).ravel() if sp.issparse(X) else (X > 0).sum(axis=1)
    mt = _row_sums(X[:, adata.var["mt"].values])
    ribo = _row_sums(X[:, adata.var["ribo"].values])
    with np.errstate(divide="ignore", invalid="ignore"):
        adata.obs["total_counts"] = total
        adata.obs["n_genes_by_counts"] = np.asarray(n_genes).astype(int)
        adata.obs["pct_counts_mt"] = np.where(total > 0, 100.0 * mt / total, 0.0)
        adata.obs["pct_counts_ribo"] = np.where(total > 0, 100.0 * ribo / total, 0.0)
    adata.obs["log1p_total_counts"] = np.log1p(total)
    adata.obs["log1p_n_genes_by_counts"] = np.log1p(adata.obs["n_genes_by_counts"].values)
    return adata


def mad(x: np.ndarray) -> float:
    """Unscaled median absolute deviation."""
    x = np.asarray(x, dtype=float)
    return float(np.median(np.abs(x - np.median(x))))


def mad_outliers(x: np.ndarray, nmads: float, direction: str = "both") -> np.ndarray:
    """Boolean mask of values more than ``nmads`` MADs from the median.

    ``direction`` is one of "both", "lower", "upper". A zero MAD flags nothing (rather than
    everything that differs from the median), so tiny or degenerate groups are not wiped out.
    """
    if direction not in {"both", "lower", "upper"}:
        raise ValueError(f"direction must be both/lower/upper, got {direction!r}")
    x = np.asarray(x, dtype=float)
    med, m = np.median(x), mad(x)
    if m == 0:
        return np.zeros_like(x, dtype=bool)
    lo, hi = med - nmads * m, med + nmads * m
    if direction == "lower":
        return x < lo
    if direction == "upper":
        return x > hi
    return (x < lo) | (x > hi)


@dataclass
class QCThresholds:
    nmads_counts: float = 5.0
    nmads_genes: float = 5.0
    nmads_mt: float = 3.0
    max_pct_mt: float = 20.0  # hard ceiling on top of the adaptive one
    min_genes: int = 200
    min_cells_per_gene: int = 3

    @classmethod
    def from_dict(cls, d: dict | None) -> "QCThresholds":
        d = d or {}
        return cls(**{k: v for k, v in d.items() if k in cls.__dataclass_fields__})


def flag_low_quality(adata: ad.AnnData, thr: QCThresholds, groupby: str | None = "sample") -> pd.DataFrame:
    """Flag low-quality cells per group; writes boolean columns to obs and returns them.

    Columns: outlier_counts, outlier_genes, outlier_mt, low_quality (any of the three).
    """
    if "total_counts" not in adata.obs:
        compute_qc_metrics(adata)
    obs = adata.obs
    groups = obs[groupby].astype(str).values if groupby else np.zeros(adata.n_obs, dtype=str)
    flags = pd.DataFrame(False, index=obs.index,
                         columns=["outlier_counts", "outlier_genes", "outlier_mt"])
    for g in np.unique(groups):
        idx = groups == g
        sub = obs.loc[idx]
        flags.loc[idx, "outlier_counts"] = mad_outliers(sub["log1p_total_counts"], thr.nmads_counts)
        genes_out = mad_outliers(sub["log1p_n_genes_by_counts"], thr.nmads_genes)
        flags.loc[idx, "outlier_genes"] = genes_out | (sub["n_genes_by_counts"].values < thr.min_genes)
        mt = sub["pct_counts_mt"].values
        flags.loc[idx, "outlier_mt"] = mad_outliers(mt, thr.nmads_mt, "upper") | (mt > thr.max_pct_mt)
    flags["low_quality"] = flags.any(axis=1)
    for c in flags.columns:
        adata.obs[c] = flags[c].values
    return flags


def score_doublets(adata: ad.AnnData, batch_key: str = "condition", expected_rate: float = 0.06,
                   seed: int = 0, n_prin_comps: int = 30) -> ad.AnnData:
    """Run Scrublet (scanpy's implementation) on raw counts, separately per capture batch.

    Doublets only form within one droplet run, so simulation must happen per batch. Adds
    ``doublet_score`` and ``predicted_doublet`` to obs.
    """
    import scanpy as sc

    tmp = ad.AnnData(X=adata.X.copy(), obs=adata.obs[[batch_key]].copy(), var=pd.DataFrame(index=adata.var_names))
    sc.pp.scrublet(tmp, batch=f"obs.{batch_key}", expected_doublet_rate=expected_rate,
                   n_prin_comps=n_prin_comps, rng=seed, verbose=False)
    adata.obs["doublet_score"] = tmp.obs["doublet_score"].values
    adata.obs["predicted_doublet"] = tmp.obs["predicted_doublet"].astype(bool).values
    return adata


def doublet_benchmark(scores: np.ndarray, called: np.ndarray, truth: np.ndarray) -> dict:
    """Compare doublet scores/calls to a reference label (True = doublet).

    Returns AUROC, AUPRC (with the prevalence baseline), and precision/recall/F1 of the binary calls.
    """
    scores = np.asarray(scores, dtype=float)
    called = np.asarray(called, dtype=bool)
    truth = np.asarray(truth, dtype=bool)
    if truth.all() or not truth.any():
        raise ValueError("reference labels must contain both classes")
    tp = int((called & truth).sum())
    fp = int((called & ~truth).sum())
    fn = int((~called & truth).sum())
    precision = tp / (tp + fp) if tp + fp else 0.0
    recall = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return {
        "n": int(truth.size),
        "prevalence": float(truth.mean()),
        "auroc": float(roc_auc_score(truth, scores)),
        "auprc": float(average_precision_score(truth, scores)),
        "called_rate": float(called.mean()),
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "tp": tp, "fp": fp, "fn": fn,
    }


def roc_points(scores: np.ndarray, truth: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    fpr, tpr, _ = roc_curve(np.asarray(truth, dtype=bool), np.asarray(scores, dtype=float))
    return fpr, tpr
