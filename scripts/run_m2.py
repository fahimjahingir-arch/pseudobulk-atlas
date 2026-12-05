"""M2: integration benchmark (none / Harmony / BBKNN / scVI) with scIB-style metrics.

Usage: python scripts/run_m2.py --config configs/m2_integration.yaml [--subsample N]
"""

from __future__ import annotations

import argparse
import json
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
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

from pbatlas.config import load_config
from pbatlas.integrate import run_bbknn, run_harmony, run_none, run_scvi, umap_from_graph
from pbatlas.metrics import (batch_asw, celltype_asw, clisi, graph_connectivity, ilisi,
                             leiden_nmi_ari, scib_overall, smoothed_score_auroc)

RUNNERS = {"none": run_none, "harmony": run_harmony, "bbknn": run_bbknn, "scvi": run_scvi}


def score_method(adata, name: str, cfg: dict, isg: np.ndarray, seed: int) -> dict:
    bk, lk = cfg["batch_key"], cfg["label_key"]
    G = adata.obsp[f"{name}_connectivities"]
    batches, labels = adata.obs[bk].astype(str).values, adata.obs[lk].astype(str).values
    has_emb = f"X_{name}" in adata.obsm
    X = adata.obsm[f"X_{name}"] if has_emb else None
    t = time.perf_counter()
    batch_scores = {
        "batch_asw": batch_asw(X, batches, labels) if has_emb else None,
        "ilisi": ilisi(G, batches),
        "graph_connectivity": graph_connectivity(G, labels),
    }
    lei = leiden_nmi_ari(G, labels, resolutions=tuple(cfg["leiden_resolutions"]), seed=seed)
    bio_scores = {
        "celltype_asw": celltype_asw(X, labels) if has_emb else None,
        "clisi": clisi(G, labels),
        "nmi": lei["nmi"],
        "ari": lei["ari"],
    }
    agg = scib_overall(batch_scores, bio_scores)
    cl = lei["clusters"]
    isg_res = smoothed_score_auroc(G, isg, (adata.obs[bk] == "stim").values, labels)
    ct = pd.crosstab(cl, batches)
    purity = ct.div(ct.sum(axis=1), axis=0).max(axis=1)
    return {
        "method": name, **batch_scores, **bio_scores, **agg,
        "leiden_resolution": lei["resolution"], "n_clusters": lei["n_clusters"],
        # how much the selected clusters track condition rather than cell type
        "nmi_clusters_vs_condition": float(normalized_mutual_info_score(batches, cl)),
        "frac_cells_in_condition_pure_clusters": float(pd.Series(cl).map(purity >= 0.95).mean()),
        "isg_raw_auroc": isg_res["raw_auroc"], "isg_smoothed_auroc": isg_res["smoothed_auroc"],
        "metric_seconds": time.perf_counter() - t,
    }, cl


def fig_umaps(layouts: dict, adata, cfg, out: Path):
    names = list(layouts)
    fig, axes = plt.subplots(len(names), 2, figsize=(11, 4.6 * len(names)))
    bk, lk = cfg["batch_key"], cfg["label_key"]
    for r, name in enumerate(names):
        adata.obsm["X_umap"] = layouts[name]
        for c, key in enumerate([bk, lk]):
            sc.pl.umap(adata, color=key, ax=axes[r, c], show=False, frameon=False, size=2,
                       legend_fontsize=7, title=f"{name}: {key}",
                       legend_loc="right margin")
    fig.tight_layout()
    fig.savefig(out, dpi=72)
    plt.close(fig)


def fig_tradeoff(df: pd.DataFrame, out: Path):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.3))
    for _, r in df.iterrows():
        a1.scatter(r["batch_correction"], r["bio_conservation"], s=60)
        a1.annotate(r["method"], (r["batch_correction"], r["bio_conservation"]),
                    textcoords="offset points", xytext=(6, 4))
    a1.set_xlabel("batch correction (mean of batch metrics)")
    a1.set_ylabel("bio conservation (mean of label metrics)")
    a1.set_title("scIB-style trade-off (batch = condition lane)")
    x = np.arange(len(df))
    a2.bar(x - 0.2, df["isg_raw_auroc"], 0.4, label="per-cell ISG score")
    a2.bar(x + 0.2, df["isg_smoothed_auroc"], 0.4, label="graph-smoothed ISG score")
    a2.axhline(0.5, color="k", lw=0.8, ls=":")
    a2.set_xticks(x, df["method"])
    a2.set_ylim(0.4, 1.02)
    a2.set_ylabel("AUROC stim vs ctrl (mean over cell types)")
    a2.set_title("IFN-beta signal left in each graph")
    a2.legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    plt.close(fig)


def fig_scvi_elbo(hist: list, out: Path):
    fig, ax = plt.subplots(figsize=(5, 3.2))
    ax.plot(np.arange(1, len(hist) + 1), hist)
    ax.set_xlabel("epoch")
    ax.set_ylabel("train ELBO loss")
    ax.set_title("scVI training (CPU)")
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    plt.close(fig)


def markdown_table(df: pd.DataFrame) -> str:
    cols = ["method", "batch_asw", "ilisi", "graph_connectivity", "celltype_asw", "clisi", "nmi",
            "ari", "batch_correction", "bio_conservation", "overall", "nmi_clusters_vs_condition",
            "isg_smoothed_auroc", "seconds"]
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df[cols].iterrows():
        cells = [r["method"]] + ["n/a" if pd.isna(v) else f"{v:.3f}" if c != "seconds" else f"{v:.0f}"
                                 for c, v in r.items() if c != "method"]
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


def main(config: str, subsample: int | None):
    t0 = time.time()
    cfg = load_config(config)
    seed = int(cfg.get("seed", 0))
    res = Path(cfg["paths"]["results_dir"] + ("_smoke" if subsample else ""))
    res.mkdir(parents=True, exist_ok=True)
    adata = ad.read_h5ad(cfg["paths"]["clean_h5ad"])
    if subsample:
        sc.pp.subsample(adata, n_obs=subsample, random_state=seed)
    adata.obs[cfg["batch_key"]] = adata.obs[cfg["batch_key"]].astype("category")

    genes = [g for g in cfg["isg_genes"] if g in adata.var_names]
    sc.tl.score_genes(adata, genes, score_name="isg_score", random_state=seed)
    isg = adata.obs["isg_score"].values

    rows, runs, layouts, clusters = [], {}, {}, {}
    for name, params in cfg["methods"].items():
        kwargs = {**(params or {}), "seed": seed}
        if name != "scvi":       # PCA-based methods
            kwargs["n_pcs"] = cfg["n_pcs"]
        if name != "bbknn":      # BBKNN's degree is set by neighbors_within_batch
            kwargs["n_neighbors"] = cfg["n_neighbors"]
        if name != "none":
            kwargs["batch_key"] = cfg["batch_key"]
        print(f"[m2] running {name} ...", flush=True)
        info = RUNNERS[name](adata, **kwargs)
        runs[name] = info
        row, cl = score_method(adata, name, cfg, isg, seed)
        row["seconds"] = info["seconds"]
        rows.append(row)
        clusters[name] = cl
        layouts[name] = umap_from_graph(adata, name, seed=seed)
        print(f"[m2] {name}: {info['seconds']:.1f}s fit, overall={row['overall']:.3f}", flush=True)

    df = pd.DataFrame(rows)
    df.round(4).to_csv(res / "integration_metrics.csv", index=False)
    (res / "integration_table.md").write_text(markdown_table(df), encoding="utf-8")
    fig_umaps(layouts, adata, cfg, res / "umap_grid.png")
    fig_tradeoff(df, res / "tradeoff.png")
    if "scvi" in runs:
        fig_scvi_elbo(runs["scvi"]["elbo_train_history"], res / "scvi_elbo.png")

    # per-cell-type condition mixing (iLISI by type) to see where each method mixes most
    from pbatlas.metrics import graph_lisi
    lab = adata.obs[cfg["label_key"]].astype(str)
    per_type = pd.DataFrame({name: pd.Series(graph_lisi(adata.obsp[f"{name}_connectivities"],
                                                        adata.obs[cfg["batch_key"]].astype(str).values) - 1,
                                             index=adata.obs_names).groupby(lab.values).median()
                             for name in cfg["methods"]})
    per_type.index.name = "cell_type"
    per_type.round(4).to_csv(res / "ilisi_by_celltype.csv")

    # agreement of each method's clusters with the unintegrated clusters
    agree = {m: float(adjusted_rand_score(clusters["none"], cl)) for m, cl in clusters.items()}

    for k in ("X_none", "X_harmony", "X_scvi"):
        if k in adata.obsm:
            np.save(Path(cfg["paths"]["cache_dir"]) / f"m2_{k}{'_smoke' if subsample else ''}.npy", adata.obsm[k])

    summary = {
        "n_cells": int(adata.n_obs), "batch_key": cfg["batch_key"], "label_key": cfg["label_key"],
        "isg_genes_used": genes,
        "runs": {k: {kk: vv for kk, vv in v.items() if kk != "elbo_train_history"} for k, v in runs.items()},
        "ari_clusters_vs_unintegrated_clusters": agree,
        "metrics": df.drop(columns=["metric_seconds"]).round(4).to_dict(orient="records"),
        "environment": {"python": platform.python_version(), "platform": platform.platform(),
                        **{p: version(p) for p in ["scanpy", "anndata", "harmonypy", "scvi-tools",
                                                    "torch", "umap-learn", "scikit-learn"]}},
        "runtime_seconds": round(time.time() - t0, 1),
    }
    (res / "m2_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(markdown_table(df))
    print(f"[m2] done in {summary['runtime_seconds']}s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/m2_integration.yaml")
    ap.add_argument("--subsample", type=int, default=None, help="smoke-test on N cells")
    a = ap.parse_args()
    main(a.config, a.subsample)
