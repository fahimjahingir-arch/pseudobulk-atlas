"""Cell-type annotation: marker-gene scoring vs CellTypist label transfer, with cluster voting.

Both methods are mapped into the same 8-label space used by Kang et al. (2018) so they can be
compared with each other and with the authors' labels. Cells a method cannot place confidently
are labelled ``unassigned``; CellTypist labels outside the PBMC types become ``other``.
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import accuracy_score, cohen_kappa_score, f1_score

UNASSIGNED = "unassigned"
OTHER = "other"

# Canonical PBMC markers. IFN-stimulated genes are deliberately avoided so that stimulation does
# not move cells between sets.
PBMC_MARKERS: dict[str, list[str]] = {
    "B cells": ["MS4A1", "CD79A", "CD79B", "CD19"],
    "CD4 T cells": ["CD3E", "IL7R", "CCR7", "CD4"],
    "CD8 T cells": ["CD3D", "CD8A", "CD8B"],
    "NK cells": ["GNLY", "NKG7", "KLRF1", "PRF1"],
    "CD14+ Monocytes": ["CD14", "LYZ", "S100A8", "S100A9"],
    "FCGR3A+ Monocytes": ["FCGR3A", "MS4A7", "CDKN1C", "RHOC"],
    "Dendritic cells": ["FCER1A", "CLEC10A", "CD1C"],
    "Megakaryocytes": ["PPBP", "PF4", "GP9", "ITGA2B"],
}

# CellTypist Immune_All_Low label -> author label. Anything not listed maps to OTHER.
CELLTYPIST_TO_AUTHOR: dict[str, str] = {
    **{k: "B cells" for k in [
        "B cells", "Naive B cells", "Memory B cells", "Age-associated B cells", "Transitional B cells",
        "Follicular B cells", "Germinal center B cells", "Proliferative germinal center B cells",
        "Cycling B cells", "Plasma cells", "Plasmablasts"]},
    **{k: "CD4 T cells" for k in [
        "Tcm/Naive helper T cells", "Tem/Effector helper T cells", "Tem/Effector helper T cells PD1+",
        "Regulatory T cells", "Treg(diff)", "Follicular helper T cells", "Type 1 helper T cells",
        "Type 17 helper T cells", "Memory CD4+ cytotoxic T cells"]},
    **{k: "CD8 T cells" for k in [
        "Tcm/Naive cytotoxic T cells", "Tem/Temra cytotoxic T cells", "Tem/Trm cytotoxic T cells",
        "Trm cytotoxic T cells", "CD8a/a", "CD8a/b(entry)", "MAIT cells"]},
    **{k: "NK cells" for k in [
        "NK cells", "CD16+ NK cells", "CD16- NK cells", "Cycling NK cells", "Transitional NK"]},
    **{k: "CD14+ Monocytes" for k in ["Classical monocytes", "Monocytes", "Cycling monocytes"]},
    "Non-classical monocytes": "FCGR3A+ Monocytes",
    **{k: "Dendritic cells" for k in [
        "DC", "DC1", "DC2", "DC3", "pDC", "Migratory DCs", "Transitional DC", "Cycling DCs"]},
    **{k: "Megakaryocytes" for k in ["Megakaryocytes/platelets", "Early MK"]},
}


# Post-hoc sensitivity variant, written after seeing that CellTypist calls most CD14+
# monocytes "Intermediate macrophages". Reported separately from the pre-specified mapping.
LENIENT_EXTRA: dict[str, str] = {
    "Intermediate macrophages": "CD14+ Monocytes",
    "Macrophages": "CD14+ Monocytes",
    "Mono-mac": "CD14+ Monocytes",
}


def map_celltypist_labels(labels, lenient: bool = False) -> np.ndarray:
    table = {**CELLTYPIST_TO_AUTHOR, **LENIENT_EXTRA} if lenient else CELLTYPIST_TO_AUTHOR
    return np.array([table.get(str(x), OTHER) for x in labels], dtype=object)


def marker_scores(adata: ad.AnnData, markers: dict[str, list[str]] = PBMC_MARKERS,
                  seed: int = 0) -> pd.DataFrame:
    """scanpy ``score_genes`` per cell type on log-normalized ``X`` (cells x types)."""
    cols = {}
    for ct, genes in markers.items():
        present = [g for g in genes if g in adata.var_names]
        if not present:
            raise ValueError(f"no marker genes for {ct!r} found in var_names")
        tmp = ad.AnnData(X=adata.X, obs=pd.DataFrame(index=adata.obs_names),
                         var=pd.DataFrame(index=adata.var_names))
        sc.tl.score_genes(tmp, present, score_name="s", random_state=seed)
        cols[ct] = tmp.obs["s"].values
    return pd.DataFrame(cols, index=adata.obs_names)


def assign_from_scores(scores: pd.DataFrame, min_score: float = 0.0, min_margin: float = 0.1) -> np.ndarray:
    """Argmax label, or ``unassigned`` when the best score is <= min_score or the gap to the
    runner-up is < min_margin."""
    vals = scores.to_numpy()
    order = np.argsort(-vals, axis=1)
    best = vals[np.arange(len(vals)), order[:, 0]]
    second = vals[np.arange(len(vals)), order[:, 1]] if vals.shape[1] > 1 else np.full(len(vals), -np.inf)
    labels = np.asarray(scores.columns)[order[:, 0]].astype(object)
    labels[(best <= min_score) | (best - second < min_margin)] = UNASSIGNED
    return labels


def cluster_vote(labels, clusters, ignore=(UNASSIGNED,)) -> np.ndarray:
    """Replace every cell's label with its cluster's most common label (ignoring ``ignore``).

    A cluster with no usable labels keeps ``unassigned``. Ties break alphabetically, so the
    result is deterministic.
    """
    labels = np.asarray(labels, dtype=object)
    clusters = np.asarray(clusters)
    out = np.empty(len(labels), dtype=object)
    for c in pd.unique(clusters):
        m = clusters == c
        vc = pd.Series(labels[m])
        vc = vc[~vc.isin(ignore)].value_counts()
        if vc.empty:
            out[m] = UNASSIGNED
        else:
            top = vc[vc == vc.max()].index
            out[m] = sorted(top)[0]
    return out


def run_celltypist(adata: ad.AnnData, model: str = "Immune_All_Low.pkl") -> pd.DataFrame:
    """Per-cell CellTypist prediction on log1p(CP10k) ``X``. Returns label, confidence, mapped label."""
    import celltypist

    pred = celltypist.annotate(adata, model=model, majority_voting=False)
    out = pred.predicted_labels.copy()
    out.columns = ["celltypist_label"]
    out["celltypist_conf"] = pred.probability_matrix.max(axis=1).values
    out["celltypist_mapped"] = map_celltypist_labels(out["celltypist_label"])
    return out.loc[adata.obs_names]


def score_annotation(pred, truth, label_space: list[str]) -> dict:
    """Accuracy (unassigned/other count as wrong), macro-F1 over the author label space,
    the unassigned+other fraction, and accuracy on the cells that did get a PBMC label."""
    pred = np.asarray(pred, dtype=object)
    truth = np.asarray(truth, dtype=object)
    placed = np.isin(pred, label_space)
    return {
        "n": int(len(pred)),
        "accuracy": float(accuracy_score(truth, pred)),
        "macro_f1": float(f1_score(truth, pred, labels=label_space, average="macro", zero_division=0)),
        "frac_unassigned_or_other": float(1 - placed.mean()),
        "accuracy_on_placed": float((pred[placed] == truth[placed]).mean()) if placed.any() else float("nan"),
    }


def agreement(a, b) -> dict:
    a = np.asarray(a, dtype=str)
    b = np.asarray(b, dtype=str)
    return {"frac_identical": float((a == b).mean()), "cohen_kappa": float(cohen_kappa_score(a, b))}
