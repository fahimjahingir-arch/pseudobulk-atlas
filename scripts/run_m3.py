"""M3 pipeline: marker scoring and CellTypist, per cell and with cluster voting on M2 graphs.

Usage: python scripts/run_m3.py --config configs/m3_annotation.yaml
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import time
from importlib.metadata import version
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from pbatlas.annotate import (OTHER, PBMC_MARKERS, UNASSIGNED, agreement, assign_from_scores,
                              cluster_vote, marker_scores, score_annotation)
from pbatlas.config import load_config
from pbatlas.integrate import knn_graph_from_embedding


def load_embedding(adata, name: str, cache_dir: Path) -> np.ndarray:
    if name == "none":
        return adata.obsm["X_pca"]
    X = np.load(cache_dir / f"m2_X_{name}.npy")
    if X.shape[0] != adata.n_obs:
        raise ValueError(f"{name} embedding has {X.shape[0]} rows, expected {adata.n_obs}")
    return X


def leiden_on(G, resolution: float, seed: int) -> np.ndarray:
    tmp = ad.AnnData(obs=pd.DataFrame(index=np.arange(G.shape[0]).astype(str)))
    sc.tl.leiden(tmp, adjacency=G, resolution=resolution, random_state=seed, flavor="igraph",
                 n_iterations=2, directed=False)
    return tmp.obs["leiden"].astype(str).values


def fig_confusions(preds: dict, truth, space: list[str], out: Path):
    cols = space + [UNASSIGNED, OTHER]
    fig, axes = plt.subplots(1, len(preds), figsize=(5.2 * len(preds), 5.4))
    for ax, (name, p) in zip(np.atleast_1d(axes), preds.items()):
        ct = pd.crosstab(pd.Categorical(truth, categories=space), pd.Categorical(p, categories=cols),
                         dropna=False)
        frac = ct.div(ct.sum(axis=1).replace(0, 1), axis=0)
        ax.imshow(frac.values, cmap="Blues", vmin=0, vmax=1)
        for i in range(frac.shape[0]):
            for j in range(frac.shape[1]):
                v = frac.values[i, j]
                if v >= 0.05:
                    ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=6,
                            color="white" if v > 0.6 else "black")
        ax.set_xticks(range(len(cols)), cols, rotation=60, ha="right", fontsize=7)
        ax.set_yticks(range(len(space)), space if ax is np.atleast_1d(axes)[0] else [""] * len(space), fontsize=7)
        ax.set_title(name, fontsize=9)
        ax.set_xlabel("predicted", fontsize=8)
    np.atleast_1d(axes)[0].set_ylabel("author label (row-normalized)", fontsize=8)
    fig.tight_layout()
    fig.savefig(out, dpi=100)
    plt.close(fig)


def fig_condition_recall(recall: pd.DataFrame, out: Path):
    fig, ax = plt.subplots(figsize=(10, 4))
    recall.plot.bar(ax=ax, width=0.8)
    ax.set_ylabel("recall vs author label")
    ax.set_ylim(0, 1.05)
    ax.legend(fontsize=7, ncol=2)
    ax.set_title("Per-cell annotation recall by cell type and condition")
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right", fontsize=8)
    fig.tight_layout()
    fig.savefig(out, dpi=100)
    plt.close(fig)


def main(config: str):
    t0 = time.time()
    cfg = load_config(config)
    seed = int(cfg.get("seed", 0))
    os.environ.setdefault("CELLTYPIST_FOLDER", cfg["paths"]["celltypist_dir"])
    res = Path(cfg["paths"]["results_dir"])
    res.mkdir(parents=True, exist_ok=True)
    cache = Path(cfg["paths"]["cache_dir"])

    adata = ad.read_h5ad(cfg["paths"]["clean_h5ad"])
    truth = adata.obs[cfg["label_key"]].astype(str).values
    cond = adata.obs[cfg["condition_key"]].astype(str).values
    space = sorted(PBMC_MARKERS)
    assert set(np.unique(truth)) <= set(space), "author labels outside the marker label space"

    # 1) marker scoring (per cell)
    scores = marker_scores(adata, seed=seed)
    preds = {"marker/cell": assign_from_scores(scores, cfg["markers"]["min_score"], cfg["markers"]["min_margin"])}

    # 2) CellTypist (per cell); imported lazily so the module works without it
    import celltypist
    from celltypist import models
    models.download_models(model=[cfg["celltypist"]["model"]], force_update=False)
    ct_pred = celltypist.annotate(adata, model=cfg["celltypist"]["model"], majority_voting=False)
    ct = ct_pred.predicted_labels.loc[adata.obs_names, "predicted_labels"].astype(str).values
    ct_conf = ct_pred.probability_matrix.loc[adata.obs_names].max(axis=1).values
    from pbatlas.annotate import map_celltypist_labels
    preds["celltypist/cell"] = map_celltypist_labels(ct)
    preds["celltypist-lenient/cell"] = map_celltypist_labels(ct, lenient=True)  # post-hoc

    # 3) cluster majority voting on each graph
    clusters = {}
    for g in cfg["voting"]["graphs"]:
        G = knn_graph_from_embedding(load_embedding(adata, g, cache), cfg["voting"]["n_neighbors"], seed)
        clusters[g] = leiden_on(G, cfg["voting"]["leiden_resolution"], seed)
        preds[f"marker/vote-{g}"] = cluster_vote(preds["marker/cell"], clusters[g])
        preds[f"celltypist/vote-{g}"] = cluster_vote(preds["celltypist/cell"], clusters[g], ignore=(UNASSIGNED, OTHER))
    preds["celltypist-lenient/vote-harmony"] = cluster_vote(preds["celltypist-lenient/cell"], clusters["harmony"],
                                                            ignore=(UNASSIGNED, OTHER))

    # scores: overall and per condition
    rows = []
    for name, p in preds.items():
        for c in ["all", "ctrl", "stim"]:
            m = np.ones(len(p), bool) if c == "all" else cond == c
            rows.append({"method": name, "condition": c, **score_annotation(p[m], truth[m], space)})
    metrics = pd.DataFrame(rows)
    metrics.round(4).to_csv(res / "annotation_metrics.csv", index=False)

    # per-type recall by condition for the two per-cell methods
    recall = {}
    for name in ["marker/cell", "celltypist/cell"]:
        for c in ["ctrl", "stim"]:
            m = cond == c
            recall[f"{name} {c}"] = pd.Series(preds[name][m] == truth[m]).groupby(truth[m]).mean()
    recall = pd.DataFrame(recall)
    recall.index.name = "author_cell_type"
    recall.round(4).to_csv(res / "recall_by_type_condition.csv")
    fig_condition_recall(recall, res / "recall_by_type_condition.png")

    # per-type recall for every method (both conditions pooled): which types does voting absorb?
    all_rec = pd.DataFrame({name: pd.Series(p == truth).groupby(truth).mean() for name, p in preds.items()})
    all_rec.insert(0, "n_cells", pd.Series(truth).value_counts())
    all_rec.index.name = "author_cell_type"
    all_rec.round(4).to_csv(res / "recall_by_type_all_methods.csv")

    # CellTypist: confidence and the raw labels it chose, by author type and condition
    lowc = cfg["celltypist"]["low_confidence"]
    conf = (pd.DataFrame({"t": truth, "c": cond, "conf": ct_conf})
            .groupby(["t", "c"])["conf"].agg(median="median", frac_low=lambda s: float((s < lowc).mean()))
            .unstack("c"))
    conf.columns = [f"{a}_{b}" for a, b in conf.columns]
    conf.index.name = "author_cell_type"
    conf.round(4).to_csv(res / "celltypist_confidence.csv")
    raw = (pd.DataFrame({"author": truth, "condition": cond, "celltypist_label": ct})
           .groupby(["author", "condition"])["celltypist_label"].value_counts(normalize=True)
           .rename("frac").reset_index())
    raw = raw[raw["frac"] >= 0.02]
    raw.round(4).to_csv(res / "celltypist_raw_labels.csv", index=False)

    fig_confusions({k: preds[k] for k in ["marker/cell", "marker/vote-harmony",
                                          "celltypist/cell", "celltypist/vote-harmony"]},
                   truth, space, res / "confusion_matrices.png")

    summary = {
        "n_cells": int(adata.n_obs),
        "reference": "author_cell_type (Kang et al. 2018 cluster labels; a reference, not ground truth)",
        "marker_sets": PBMC_MARKERS,
        "n_clusters_per_graph": {g: int(len(set(c))) for g, c in clusters.items()},
        "metrics": metrics.round(4).to_dict(orient="records"),
        "agreement_marker_vs_celltypist": {
            "per_cell": agreement(preds["marker/cell"], preds["celltypist/cell"]),
            "vote_harmony": agreement(preds["marker/vote-harmony"], preds["celltypist/vote-harmony"]),
        },
        "celltypist": {
            "model": cfg["celltypist"]["model"],
            "median_confidence": {c: float(np.median(ct_conf[cond == c])) for c in ["ctrl", "stim"]},
            f"frac_conf_below_{lowc}": {c: float((ct_conf[cond == c] < lowc).mean()) for c in ["ctrl", "stim"]},
            "n_distinct_raw_labels": int(len(set(ct))),
            "frac_mapped_to_other": {c: float((preds["celltypist/cell"][cond == c] == OTHER).mean())
                                     for c in ["ctrl", "stim"]},
        },
        "environment": {"python": platform.python_version(),
                        **{p: version(p) for p in ["scanpy", "anndata", "celltypist", "scikit-learn"]}},
        "runtime_seconds": round(time.time() - t0, 1),
    }
    (res / "m3_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    show = metrics[metrics["condition"] != "all"].pivot(index="method", columns="condition",
                                                         values=["accuracy", "frac_unassigned_or_other"])
    print(metrics[metrics["condition"] == "all"].round(3).to_string(index=False))
    print(show.round(3).to_string())
    print(json.dumps({k: summary[k] for k in ["agreement_marker_vs_celltypist", "celltypist",
                                              "n_clusters_per_graph", "runtime_seconds"]}, indent=2))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/m3_annotation.yaml")
    main(ap.parse_args().config)
