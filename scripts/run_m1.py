"""M1 pipeline: load -> QC metrics -> MAD flags -> Scrublet vs demuxlet -> filter -> embed.

Usage: python scripts/run_m1.py --config configs/m1_qc.yaml
"""

from __future__ import annotations

import argparse
import json
import platform
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

from pbatlas.config import load_config
from pbatlas.io import download_kang2018, load_kang2018
from pbatlas.preprocess import normalize_and_embed
from pbatlas.qc import (QCThresholds, compute_qc_metrics, doublet_benchmark, flag_low_quality,
                        roc_points, score_doublets)


def per_sample_table(adata) -> pd.DataFrame:
    g = adata.obs.groupby("sample", observed=True)
    return pd.DataFrame({
        "donor": g["donor"].first(),
        "condition": g["condition"].first(),
        "n_cells": g.size(),
        "median_counts": g["total_counts"].median(),
        "median_genes": g["n_genes_by_counts"].median(),
        "median_pct_mt": g["pct_counts_mt"].median().round(3),
        "frac_demux_doublet": g["demux_class"].apply(lambda s: (s == "doublet").mean()).round(4),
        "frac_low_quality": g["low_quality"].mean().round(4),
    })


def fig_qc(adata, out: Path):
    obs = adata.obs.sort_values(["condition", "donor"])
    order = list(dict.fromkeys(obs["sample"].astype(str)))
    fig, axes = plt.subplots(3, 1, figsize=(10, 8), sharex=True)
    for ax, col, lab in zip(axes, ["log1p_total_counts", "log1p_n_genes_by_counts", "pct_counts_mt"],
                            ["log1p(UMIs)", "log1p(genes)", "% mito"]):
        data = [obs.loc[obs["sample"].astype(str) == s, col].values for s in order]
        ax.violinplot(data, showmedians=True, widths=0.8)
        ax.set_ylabel(lab)
    axes[-1].set_xticks(range(1, len(order) + 1), order, rotation=60, ha="right", fontsize=8)
    fig.suptitle("Per-sample QC distributions (donor_condition)")
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    plt.close(fig)


def fig_doublets(obs: pd.DataFrame, bench_by: dict, out: Path):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4))
    for cls, color in [("singlet", "tab:blue"), ("doublet", "tab:red"), ("ambs", "tab:gray")]:
        s = obs.loc[obs["demux_class"] == cls, "doublet_score"]
        a1.hist(s, bins=60, range=(0, 1), density=True, histtype="step", lw=1.5, color=color,
                label=f"demuxlet {cls} (n={len(s)})")
    a1.set_xlabel("Scrublet doublet score")
    a1.set_ylabel("density")
    a1.legend(fontsize=8)
    a1.set_title("Scrublet score by genotype-based label")
    for name, (fpr, tpr, auc) in bench_by.items():
        a2.plot(fpr, tpr, label=f"{name}: AUROC={auc:.3f}")
    a2.plot([0, 1], [0, 1], "k:", lw=0.8)
    a2.set_xlabel("FPR")
    a2.set_ylabel("TPR")
    a2.set_title("Scrublet vs demuxlet doublets")
    a2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    plt.close(fig)


def fig_umap(adata, out: Path):
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    for ax, key in zip(axes.ravel(), ["condition", "donor", "author_cell_type", "leiden"]):
        sc.pl.umap(adata, color=key, ax=ax, show=False, frameon=False, size=3,
                   legend_fontsize=7, title=key)
    fig.tight_layout()
    fig.savefig(out, dpi=80)
    plt.close(fig)


def main(config: str):
    t0 = time.time()
    cfg = load_config(config)
    seed = int(cfg.get("seed", 0))
    raw_dir = Path(cfg["paths"]["raw_dir"])
    cache_dir = Path(cfg["paths"]["cache_dir"])
    res = Path(cfg["paths"]["results_dir"])
    res.mkdir(parents=True, exist_ok=True)
    cache_dir.mkdir(parents=True, exist_ok=True)

    download_kang2018(raw_dir)
    adata = load_kang2018(raw_dir)
    n_loaded = adata.n_obs
    compute_qc_metrics(adata)
    thr = QCThresholds.from_dict(cfg["qc"])
    flags = flag_low_quality(adata, thr, groupby=cfg["qc"].get("groupby", "sample"))

    # Scrublet on all loaded cells so every demuxlet-labelled cell gets a score
    dcfg = cfg["doublets"]
    score_doublets(adata, batch_key=dcfg["batch_key"], expected_rate=dcfg["expected_rate"],
                   seed=seed, n_prin_comps=dcfg["n_prin_comps"])

    obs = adata.obs
    lab = obs["demux_class"].isin(["singlet", "doublet"]).values
    truth = (obs["demux_class"] == "doublet").values
    bench = {"all": doublet_benchmark(obs["doublet_score"][lab], obs["predicted_doublet"][lab], truth[lab])}
    curves = {}
    fpr, tpr = roc_points(obs["doublet_score"][lab], truth[lab])
    curves["all"] = (fpr, tpr, bench["all"]["auroc"])
    for cond in obs["condition"].cat.categories:
        m = lab & (obs["condition"] == cond).values
        bench[str(cond)] = doublet_benchmark(obs["doublet_score"][m], obs["predicted_doublet"][m], truth[m])
        fpr, tpr = roc_points(obs["doublet_score"][m], truth[m])
        curves[str(cond)] = (fpr, tpr, bench[str(cond)]["auroc"])
    # Scrublet's automatic threshold assumes a bimodal simulated-score histogram. As an
    # alternative operating point, call the top `expected_rate` fraction of each lane.
    fixed = np.zeros(adata.n_obs, dtype=bool)
    for cond in obs["condition"].cat.categories:
        m = (obs["condition"] == cond).values
        cut = np.quantile(obs.loc[m, "doublet_score"], 1 - dcfg["expected_rate"])
        fixed[m] = obs.loc[m, "doublet_score"].values > cut
    adata.obs["doublet_fixed_rate"] = fixed
    bench["fixed_rate_operating_point"] = {"rate": dcfg["expected_rate"]}
    for cond in ["all"] + [str(c) for c in obs["condition"].cat.categories]:
        m = lab if cond == "all" else lab & (obs["condition"] == cond).values
        b = doublet_benchmark(obs["doublet_score"][m], fixed[m], truth[m])
        bench["fixed_rate_operating_point"][cond] = {k: b[k] for k in ["called_rate", "precision", "recall", "f1"]}
    bench["scrublet_auto_threshold_min_called_score_per_lane"] = {
        str(k): float(v) for k, v in
        obs.loc[obs["predicted_doublet"]].groupby("condition", observed=True)["doublet_score"].min().items()
    }
    # does the "too many UMIs" QC rule already catch doublets?
    hi_counts = flags["outlier_counts"].values & (obs["log1p_total_counts"] > obs.groupby("sample", observed=True)["log1p_total_counts"].transform("median")).values
    bench["qc_high_count_rule_as_doublet_caller"] = {
        "recall": float((hi_counts[lab] & truth[lab]).sum() / truth[lab].sum()),
        "called_rate": float(hi_counts[lab].mean()),
    }
    # demuxlet only sees doublets between two *different* donors; expected share of
    # same-donor doublets under random pairing = sum(p_i^2) of donor proportions per lane
    hom = {}
    for cond in obs["condition"].cat.categories:
        p = obs.loc[(obs["condition"] == cond) & (obs["demux_class"] == "singlet"), "donor"].value_counts(normalize=True)
        hom[str(cond)] = float((p ** 2).sum())
    bench["expected_same_donor_doublet_fraction"] = hom

    # recall of the per-lane fixed-rate calls, by author cell type (a doublet gets its dominant type)
    strat = (obs.loc[lab & truth].groupby("author_cell_type", observed=True)[["predicted_doublet", "doublet_fixed_rate"]]
             .agg(["size", "mean"]))
    strat.columns = ["n_demux_doublets", "recall_auto_threshold", "_n", "recall_fixed_rate"]
    strat = strat.drop(columns="_n")
    strat.round(4).to_csv(res / "scrublet_recall_by_celltype.csv")

    per_sample_table(adata).to_csv(res / "per_sample_qc.csv")
    fig_qc(adata, res / "qc_violins.png")
    fig_doublets(obs, curves, res / "doublet_benchmark.png")

    # filtering: low quality, either detector's doublets, and demuxlet-ambiguous droplets
    removed = {
        "low_quality": int(obs["low_quality"].sum()),
        "demux_doublet_or_ambiguous": int((obs["demux_class"] != "singlet").sum()),
        "scrublet_doublet": int(obs["predicted_doublet"].sum()),
    }
    keep = (~obs["low_quality"]) & (obs["demux_class"] == "singlet") & (~obs["predicted_doublet"])
    clean = adata[keep.values].copy()
    sc.pp.filter_genes(clean, min_cells=thr.min_cells_per_gene)

    ecfg = cfg["embedding"]
    normalize_and_embed(clean, n_top_genes=ecfg["n_top_genes"], hvg_batch_key=ecfg["hvg_batch_key"],
                        n_pcs=ecfg["n_pcs"], n_neighbors=ecfg["n_neighbors"],
                        leiden_resolution=ecfg["leiden_resolution"], seed=seed)
    fig_umap(clean, res / "umap_overview.png")
    agree = {
        "ari_leiden_vs_author": float(adjusted_rand_score(clean.obs["author_cell_type"], clean.obs["leiden"])),
        "nmi_leiden_vs_author": float(normalized_mutual_info_score(clean.obs["author_cell_type"], clean.obs["leiden"])),
        "n_leiden_clusters": int(clean.obs["leiden"].nunique()),
        # share of cells sitting in clusters that are >=95% one condition: how much the IFN-beta
        # response, not cell identity, drives the unintegrated graph
        "frac_cells_in_condition_pure_clusters": float(
            clean.obs["leiden"].map(pd.crosstab(clean.obs["leiden"], clean.obs["condition"])
                                    .pipe(lambda t: t.div(t.sum(axis=1), axis=0).max(axis=1) >= 0.95))
            .astype(bool).mean()),
    }
    pd.crosstab(clean.obs["leiden"], clean.obs["author_cell_type"]).to_csv(res / "leiden_vs_author_crosstab.csv")
    clean.write_h5ad(cache_dir / "kang2018_m1_clean.h5ad", compression="gzip")

    summary = {
        "dataset": adata.uns["dataset"],
        "n_cells_with_author_metadata": int(n_loaded),
        "n_genes": int(adata.n_vars),
        "n_donors": int(adata.obs["donor"].nunique()),
        "n_samples": int(adata.obs["sample"].nunique()),
        "cells_per_condition": adata.obs["condition"].value_counts().to_dict(),
        "qc_flags": {c: int(flags[c].sum()) for c in flags.columns},
        "mito": {
            "n_mt_genes": int(adata.var["mt"].sum()),
            "total_mt_counts": float(adata.X[:, adata.var["mt"].values].sum()),
            "frac_cells_with_any_mt_count": float((adata.obs["pct_counts_mt"] > 0).mean()),
            "informative": bool((adata.obs["pct_counts_mt"] > 0).mean() > 0.01),
        },
        "removed_by_reason_overlapping": removed,
        "n_cells_after_filtering": int(clean.n_obs),
        "n_genes_after_filtering": int(clean.n_vars),
        "doublet_benchmark": bench,
        "clustering_agreement": agree,
        "config": cfg,
        "versions": {"python": platform.python_version(), "scanpy": sc.__version__,
                     "numpy": np.__version__, "pandas": pd.__version__},
        "runtime_s": round(time.time() - t0, 1),
    }
    with open(res / "m1_summary.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, default=str)
    print(json.dumps({k: summary[k] for k in ["n_cells_with_author_metadata", "qc_flags",
                                              "n_cells_after_filtering", "doublet_benchmark",
                                              "clustering_agreement", "runtime_s"]}, indent=2, default=str))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/m1_qc.yaml")
    main(ap.parse_args().config)
