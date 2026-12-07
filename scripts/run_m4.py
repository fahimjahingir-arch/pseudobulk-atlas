"""M4 pipeline: per-cell Wilcoxon vs pseudobulk DESeq2, real contrast plus donor-level nulls.

Usage: python scripts/run_m4.py --config configs/m4_de.yaml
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
from joblib import Parallel, delayed
from scipy.stats import spearmanr

from pbatlas.config import load_config
from pbatlas.de import (balanced_splits, deseq2_de, flip_condition, mock_condition,
                        n_significant, wilcoxon_de)
from pbatlas.pseudobulk import aggregate_counts, complete_pairs, filter_genes


def eligible_types(adata, cfg) -> dict[str, list[str]]:
    """Cell type -> donors with >= min_cells cells in both conditions."""
    pb = cfg["pseudobulk"]
    test, ref = cfg["levels"]
    out = {}
    for ct in sorted(adata.obs[cfg["label_key"]].unique()):
        sub = adata.obs[adata.obs[cfg["label_key"]] == ct]
        n = sub.groupby([cfg["donor_key"], cfg["condition_key"]], observed=True).size().unstack(fill_value=0)
        ok = n.index[(n.get(test, 0) >= pb["min_cells"]) & (n.get(ref, 0) >= pb["min_cells"])]
        out[ct] = sorted(map(str, ok))
    return out


def gene_set(sub, cfg, keys) -> pd.Index:
    pb = cfg["pseudobulk"]
    counts, _ = aggregate_counts(sub, keys, min_cells=pb["min_cells"])
    return filter_genes(counts, pb["gene_min_count"], pb["gene_min_samples"]).columns


def summarise(res: pd.DataFrame, alpha: float) -> dict:
    p = res["pval"].dropna()
    return {"n_sig": n_significant(res, alpha), "n_tested": int(len(p)),
            "frac_p_lt_alpha": float((p < alpha).mean()) if len(p) else float("nan")}


def run_pair(sub, cfg, cond_col: str, test: str, ref: str, design: str, paired: bool):
    """Run both tests on one cell-type subset whose contrast lives in obs[cond_col]."""
    keys = [cfg["donor_key"], cond_col]
    pb = cfg["pseudobulk"]
    counts, meta = aggregate_counts(sub, keys, min_cells=pb["min_cells"])
    if paired:
        keep = complete_pairs(meta, cfg["donor_key"], cond_col, [test, ref])
        counts, meta = counts.loc[keep], meta.loc[keep]
    counts = filter_genes(counts, pb["gene_min_count"], pb["gene_min_samples"])
    meta = meta.drop(columns="n_cells")
    pbres = deseq2_de(counts, meta, design, cond_col, test, ref, n_cpus=1)
    cells = sub[sub.obs[cfg["donor_key"]].astype(str).isin(meta[cfg["donor_key"]])]
    wx = wilcoxon_de(cells, cond_col, test, ref, genes=counts.columns)
    return wx, pbres, int(cells.n_obs), int(len(meta))


def null_job(sub, cfg, design_name: str, split: tuple[str, ...], ct: str) -> dict:
    sub = sub.copy()
    if design_name == "between_donor":
        sub = sub[sub.obs[cfg["condition_key"]] == cfg["levels"][1]].copy()
        sub.obs["contrast"] = mock_condition(sub.obs, cfg["donor_key"], split).to_numpy()
        wx, pbres, n_cells, n_samples = run_pair(sub, cfg, "contrast", "A", "B", "~contrast", False)
    else:
        sub.obs["contrast"] = flip_condition(sub.obs, cfg["donor_key"], cfg["condition_key"], split,
                                             tuple(cfg["levels"])).to_numpy()
        wx, pbres, n_cells, n_samples = run_pair(sub, cfg, "contrast", *cfg["levels"],
                                                 cfg["design"].replace(cfg["condition_key"], "contrast"),
                                                 True)
    alpha = cfg["alpha"]
    rows = []
    for method, res in (("wilcoxon", wx), ("pseudobulk_deseq2", pbres)):
        rows.append({"cell_type": ct, "design": design_name, "split": "+".join(split), "method": method,
                     "n_cells": n_cells, "n_samples": n_samples, **summarise(res, alpha)})
    # keep raw p-values of one split per design for the QQ figure
    pvals = {"wilcoxon": wx["pval"].dropna().to_numpy(),
             "pseudobulk_deseq2": pbres["pval"].dropna().to_numpy()}
    return {"rows": rows, "pvals": pvals}


def fig_real(summary: pd.DataFrame, out: Path):
    piv = summary.pivot(index="cell_type", columns="method", values="n_sig")
    piv = piv.loc[summary.groupby("cell_type")["n_cells"].first().sort_values(ascending=False).index]
    ax = piv.plot.bar(figsize=(8, 4), color={"wilcoxon": "#d95f02", "pseudobulk_deseq2": "#1b9e77"})
    ax.set_ylabel("genes at FDR < 0.05 (stim vs ctrl)")
    ax.set_xlabel("")
    ax.set_title("IFN-beta response: per-cell Wilcoxon vs paired pseudobulk DESeq2")
    plt.xticks(rotation=30, ha="right")
    plt.tight_layout()
    plt.savefig(out, dpi=130)
    plt.close()


def fig_null(null_df: pd.DataFrame, out: Path):
    designs = list(null_df["design"].unique())
    fig, axes = plt.subplots(1, len(designs), figsize=(6.5 * len(designs), 4.5), squeeze=False)
    for ax, d in zip(axes[0], designs):
        sub = null_df[null_df["design"] == d]
        cts = sub.groupby("cell_type")["n_cells"].median().sort_values(ascending=False).index
        for k, (method, col) in enumerate((("wilcoxon", "#d95f02"), ("pseudobulk_deseq2", "#1b9e77"))):
            data = [sub[(sub.cell_type == ct) & (sub.method == method)]["n_sig"].to_numpy() + 1 for ct in cts]
            pos = np.arange(len(cts)) + (k - 0.5) * 0.35
            bp = ax.boxplot(data, positions=pos, widths=0.3, patch_artist=True, showfliers=True)
            for patch in bp["boxes"]:
                patch.set_facecolor(col)
            ax.plot([], [], color=col, lw=6, label=method)
        ax.set_yscale("log")
        ax.set_xticks(np.arange(len(cts)))
        ax.set_xticklabels(cts, rotation=30, ha="right")
        ax.set_ylabel("false discoveries at FDR < 0.05  (+1, log)")
        ax.set_title(f"null: {d.replace('_', '-')} (all balanced donor splits)")
        ax.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(out, dpi=130)
    plt.close()


def fig_qq(pvals: dict, out: Path):
    fig, axes = plt.subplots(1, len(pvals), figsize=(4.5 * len(pvals), 4.2), squeeze=False)
    for ax, (title, by_method) in zip(axes[0], pvals.items()):
        for method, col in (("wilcoxon", "#d95f02"), ("pseudobulk_deseq2", "#1b9e77")):
            p = np.sort(np.clip(by_method[method], 1e-300, 1))
            exp = (np.arange(1, len(p) + 1) - 0.5) / len(p)
            ax.plot(-np.log10(exp), -np.log10(p), ".", ms=2, color=col, label=method)
        lim = ax.get_xlim()[1]
        ax.plot([0, lim], [0, lim], "k--", lw=0.8)
        ax.set_xlabel("expected -log10 p")
        ax.set_ylabel("observed -log10 p")
        ax.set_title(title, fontsize=9)
        ax.legend(fontsize=7, markerscale=4)
    plt.tight_layout()
    plt.savefig(out, dpi=130)
    plt.close()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/m4_de.yaml")
    args = ap.parse_args()
    cfg = load_config(args.config)
    out = Path(cfg["paths"]["results_dir"])
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    alpha = cfg["alpha"]
    test, ref = cfg["levels"]

    adata = ad.read_h5ad(cfg["paths"]["clean_h5ad"])
    donors_ok = eligible_types(adata, cfg)
    types = [ct for ct, d in donors_ok.items() if len(d) >= cfg["pseudobulk"]["min_donors"]]
    skipped = {ct: len(d) for ct, d in donors_ok.items() if ct not in types}
    print("eligible:", types, "skipped (complete donors):", skipped)

    # ---- real contrast -------------------------------------------------------------------
    real_rows, tables = [], {}
    for ct in types:
        t = time.time()
        sub = adata[adata.obs[cfg["label_key"]] == ct].copy()
        wx, pbres, n_cells, n_samples = run_pair(sub, cfg, cfg["condition_key"], test, ref,
                                                 cfg["design"], True)
        both = wx.join(pbres, lsuffix="_wilcoxon", rsuffix="_pseudobulk")
        tables[ct] = both
        sig_w = set(both.index[both["padj_wilcoxon"].fillna(1) < alpha])
        sig_p = set(both.index[both["padj_pseudobulk"].fillna(1) < alpha])
        ok = both[["log2fc_wilcoxon", "log2fc_pseudobulk"]].dropna()
        rho = spearmanr(ok.iloc[:, 0], ok.iloc[:, 1]).statistic
        for method, res in (("wilcoxon", wx), ("pseudobulk_deseq2", pbres)):
            real_rows.append({"cell_type": ct, "method": method, "n_cells": n_cells,
                              "n_samples": n_samples, **summarise(res, alpha)})
        real_rows[-1].update({"overlap": len(sig_w & sig_p), "only_wilcoxon": len(sig_w - sig_p),
                              "only_pseudobulk": len(sig_p - sig_w), "spearman_log2fc": float(rho)})
        both.round(6).to_csv(out / f"de_{ct.replace(' ', '_').replace('+', 'p')}.csv.gz")
        print(f"{ct}: wx {len(sig_w)} pb {len(sig_p)} overlap {len(sig_w & sig_p)} rho {rho:.2f} "
              f"({time.time() - t:.1f}s)")
    real = pd.DataFrame(real_rows)
    real.to_csv(out / "real_summary.csv", index=False)
    fig_real(real, out / "real_n_sig.png")

    # ---- donor-level nulls -------------------------------------------------------------
    jobs = []
    for design in cfg["permutation_null"]["designs"]:
        for ct in types:
            sub = adata[adata.obs[cfg["label_key"]] == ct].copy()
            donors = donors_ok[ct]
            if len(donors) % 2:
                donors = donors[:-1]   # balanced halves need an even count; drop the last id
            sub = sub[sub.obs[cfg["donor_key"]].astype(str).isin(donors)].copy()
            for split in balanced_splits(donors)[: cfg["permutation_null"]["max_splits"]]:
                jobs.append((sub, design, split, ct))
    print(f"running {len(jobs)} null jobs on {cfg['permutation_null']['n_jobs']} workers")
    t = time.time()
    results = Parallel(n_jobs=cfg["permutation_null"]["n_jobs"], verbose=0)(
        delayed(null_job)(sub, cfg, d, s, ct) for sub, d, s, ct in jobs)
    print(f"nulls done in {time.time() - t:.0f}s")
    null_df = pd.DataFrame([r for res in results for r in res["rows"]])
    null_df.to_csv(out / "null_runs.csv", index=False)
    agg = (null_df.groupby(["design", "cell_type", "method"])
           .agg(n_splits=("n_sig", "size"), median_cells=("n_cells", "median"),
                median_n_sig=("n_sig", "median"), mean_n_sig=("n_sig", "mean"),
                max_n_sig=("n_sig", "max"), frac_splits_any_sig=("n_sig", lambda s: float((s > 0).mean())),
                mean_frac_p_lt_alpha=("frac_p_lt_alpha", "mean"))
           .reset_index())
    agg.to_csv(out / "null_summary.csv", index=False)
    fig_null(null_df, out / "null_false_discoveries.png")

    # QQ for the first split of the largest two cell types, both designs
    qq = {}
    big = real.groupby("cell_type")["n_cells"].first().sort_values(ascending=False).index[:2]
    for (sub, d, s, ct), res in zip(jobs, results):
        key = f"{ct}, {d.replace('_', '-')} null"
        if ct in big and key not in qq:
            qq[key] = res["pvals"]
    fig_qq(qq, out / "null_qq.png")

    meta = {"runtime_s": round(time.time() - t0, 1), "cell_types": types, "skipped_types": skipped,
            "n_null_jobs": len(jobs), "python": platform.python_version(), "platform": platform.platform(),
            "versions": {p: version(p) for p in ("scanpy", "pydeseq2", "anndata", "numpy")},
            # local paths are left out so no user directory ends up in committed results
            "config": {k: v for k, v in cfg.items() if k != "paths"}}
    (out / "run_meta.json").write_text(json.dumps(meta, indent=2, default=str))
    print(agg.to_string())
    print(f"done in {meta['runtime_s']}s")


if __name__ == "__main__":
    main()
