"""M5 pipeline: GSEA preranked on pseudobulk vs per-cell DE statistics, real contrast + donor null.

For each cell type, genes are ranked by (a) the pydeseq2 Wald statistic from the paired
pseudobulk model and (b) the per-cell Wilcoxon z-score, and both rankings go through the same
GSEA preranked run. A between-donor null (ctrl cells only, donors split 4 vs 4) is then pushed
through the whole chain, DE -> ranking -> GSEA, to see whether pseudoreplication also inflates
pathway-level calls.

Usage: python scripts/run_m5.py --config configs/m5_enrichment.yaml
"""

from __future__ import annotations

import argparse
import json
import platform
import sys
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

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_m4 import eligible_types, run_pair  # noqa: E402  (shared M4 DE steps)

from pbatlas.config import load_config  # noqa: E402
from pbatlas.de import balanced_splits, mock_condition  # noqa: E402
from pbatlas.enrich import fetch_file, n_enriched, prerank, read_gmt, set_rank  # noqa: E402

METHODS = {"wilcoxon": "#d95f02", "pseudobulk_deseq2": "#1b9e77"}


def short(term: str) -> str:
    return term.replace("HALLMARK_", "").replace("_", " ").title()


def summarise_enrichment(res: pd.DataFrame, fdrs, focus) -> dict:
    row = {f"n_fdr_lt_{f}": n_enriched(res, f) for f in fdrs}
    row["n_sets"] = int(len(res))
    row["top_term"] = res["term"].iloc[0] if len(res) else None
    for t in focus:
        hit = res[res["term"] == t]
        key = short(t).lower().replace(" ", "_")
        row[f"{key}_nes"] = float(hit["nes"].iloc[0]) if len(hit) else np.nan
        row[f"{key}_fdr"] = float(hit["fdr"].iloc[0]) if len(hit) else np.nan
        row[f"{key}_rank"] = set_rank(res, t)
    return row


def null_job(sub, de_cfg, pr_cfg, sets, split, ct, fdrs, focus, seed):
    sub = sub[sub.obs[de_cfg["condition_key"]] == de_cfg["levels"][1]].copy()
    sub.obs["contrast"] = mock_condition(sub.obs, de_cfg["donor_key"], split).to_numpy()
    wx, pbres, n_cells, n_samples = run_pair(sub, de_cfg, "contrast", "A", "B", "~contrast", False)
    rows, sig_genes, nes = [], {}, {}
    for method, de in (("wilcoxon", wx), ("pseudobulk_deseq2", pbres)):
        res = prerank(de["stat"], sets, permutations=pr_cfg["permutations"], seed=seed,
                      min_size=pr_cfg["min_size"], max_size=pr_cfg["max_size"],
                      weight=pr_cfg["weight"], threads=1)
        rows.append({"cell_type": ct, "split": "+".join(split), "method": method, "n_cells": n_cells,
                     "n_samples": n_samples, "n_de_genes": int((de["padj"].fillna(1) < 0.05).sum()),
                     **summarise_enrichment(res, fdrs, focus)})
        sig_genes[method] = list(de.index[de["padj"].fillna(1) < 0.05])
        nes[method] = res.set_index("term")[["nes", "fdr"]]
    return {"rows": rows, "sig_genes": sig_genes, "nes": nes}


def fig_heatmap(real: pd.DataFrame, focus, out: Path):
    hm = real[real["collection"] == "hallmark"]
    # order terms by mean pseudobulk NES, keep the 20 with the largest |NES| anywhere
    pb = hm[hm.method == "pseudobulk_deseq2"].pivot(index="term", columns="cell_type", values="nes")
    wx = hm[hm.method == "wilcoxon"].pivot(index="term", columns="cell_type", values="nes")
    keep = pd.concat([pb.abs().max(axis=1), wx.abs().max(axis=1)], axis=1).max(axis=1)
    terms = pb.loc[keep.sort_values(ascending=False).index[:20]].mean(axis=1).sort_values().index
    fdr_pb = hm[hm.method == "pseudobulk_deseq2"].pivot(index="term", columns="cell_type", values="fdr")
    fdr_wx = hm[hm.method == "wilcoxon"].pivot(index="term", columns="cell_type", values="fdr")
    cts = list(pb.columns)
    fig, axes = plt.subplots(1, 2, figsize=(13, 7), sharey=True)
    vmax = 4
    for ax, (name, m, f) in zip(axes, (("pseudobulk DESeq2 (Wald stat)", pb, fdr_pb),
                                       ("per-cell Wilcoxon (z-score)", wx, fdr_wx))):
        mat = m.reindex(index=terms, columns=cts).to_numpy()
        im = ax.imshow(mat, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
        ff = f.reindex(index=terms, columns=cts).to_numpy()
        for i, j in zip(*np.where(ff < 0.05)):
            ax.text(j, i, "*", ha="center", va="center", fontsize=9)
        ax.set_xticks(range(len(cts)))
        ax.set_xticklabels(cts, rotation=35, ha="right", fontsize=8)
        ax.set_title(name, fontsize=10)
    axes[0].set_yticks(range(len(terms)))
    axes[0].set_yticklabels([short(t) for t in terms], fontsize=8)
    fig.colorbar(im, ax=axes, shrink=0.6, label="NES (stim vs ctrl)  * GSEA FDR < 0.05")
    fig.suptitle("Hallmark GSEA preranked, IFN-beta vs ctrl", fontsize=11)
    plt.savefig(out, dpi=130, bbox_inches="tight")
    plt.close()


def fig_nes_scatter(real: pd.DataFrame, focus, out: Path):
    sub = real[real.collection == "reactome"]
    piv = sub.pivot_table(index=["cell_type", "term"], columns="method", values="nes").dropna()
    cts = sorted(piv.index.get_level_values(0).unique())
    fig, axes = plt.subplots(2, (len(cts) + 1) // 2, figsize=(3.2 * ((len(cts) + 1) // 2), 6.4),
                             squeeze=False)
    for ax, ct in zip(axes.ravel(), cts):
        d = piv.loc[ct]
        rho = spearmanr(d["pseudobulk_deseq2"], d["wilcoxon"]).statistic
        ax.plot(d["pseudobulk_deseq2"], d["wilcoxon"], ".", ms=2, alpha=0.5, color="#444")
        lim = np.nanmax(np.abs(d.to_numpy())) * 1.05
        ax.plot([-lim, lim], [-lim, lim], "r--", lw=0.7)
        ax.set_title(f"{ct}\nSpearman {rho:.2f}", fontsize=8)
        ax.tick_params(labelsize=7)
    for ax in axes.ravel()[len(cts):]:
        ax.axis("off")
    fig.supxlabel("NES, pseudobulk Wald ranking")
    fig.supylabel("NES, per-cell Wilcoxon ranking")
    fig.suptitle("Reactome pathways: the two rankings largely agree on the real contrast", fontsize=10)
    plt.tight_layout()
    plt.savefig(out, dpi=130)
    plt.close()


def fig_null(null_df: pd.DataFrame, real_sum: pd.DataFrame, fdr: float, out: Path):
    col = f"n_fdr_lt_{fdr}"
    cts = null_df.groupby("cell_type")["n_cells"].median().sort_values(ascending=False).index
    fig, ax = plt.subplots(figsize=(8, 4.2))
    for k, (method, c) in enumerate(METHODS.items()):
        data = [null_df[(null_df.cell_type == ct) & (null_df.method == method)][col].to_numpy()
                for ct in cts]
        pos = np.arange(len(cts)) + (k - 0.5) * 0.35
        bp = ax.boxplot(data, positions=pos, widths=0.3, patch_artist=True)
        for patch in bp["boxes"]:
            patch.set_facecolor(c)
        ax.plot([], [], color=c, lw=6, label=f"{method} ranking")
    real_h = real_sum[real_sum.collection == "hallmark"]
    for k, (method, c) in enumerate(METHODS.items()):
        r = real_h[real_h.method == method].set_index("cell_type").reindex(cts)[col]
        ax.plot(np.arange(len(cts)) + (k - 0.5) * 0.35, r, "D", color=c, mec="k", ms=5,
                label=f"{method}, real stim vs ctrl")
    ax.set_xticks(range(len(cts)))
    ax.set_xticklabels(cts, rotation=30, ha="right")
    ax.set_ylabel(f"Hallmark sets at GSEA FDR < {fdr}")
    ax.set_title("Pathway calls under the between-donor null (35 splits) vs the real contrast")
    ax.legend(fontsize=7, ncol=2)
    plt.tight_layout()
    plt.savefig(out, dpi=130)
    plt.close()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/m5_enrichment.yaml")
    ap.add_argument("--null-only", action="store_true",
                    help="reuse results/m5/real_summary.csv and run only the donor null")
    args = ap.parse_args()
    cfg = load_config(args.config)
    de_cfg = load_config(cfg["de_config"])
    pr = cfg["prerank"]
    fdrs, focus, seed = cfg["fdr"], cfg["focus_terms"], cfg["seed"]
    out = Path(cfg["paths"]["results_dir"])
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    gs_dir = Path(cfg["paths"]["geneset_dir"])
    collections, sha = {}, {}
    for name, spec in cfg["gene_sets"].items():
        sha[name] = fetch_file(spec["url"], gs_dir / spec["file"])
        collections[name] = read_gmt(gs_dir / spec["file"])
        print(f"{name}: {len(collections[name])} sets")

    adata = ad.read_h5ad(cfg["paths"]["clean_h5ad"])
    donors_ok = eligible_types(adata, de_cfg)
    types = [ct for ct, d in donors_ok.items() if len(d) >= de_cfg["pseudobulk"]["min_donors"]]
    test, ref = de_cfg["levels"]

    if args.null_only:
        real_sum = pd.read_csv(out / "real_summary.csv")
    else:
        real_sum = run_real(adata, types, de_cfg, cfg, collections, out)
    run_null(adata, types, donors_ok, de_cfg, cfg, collections, real_sum, out)
    meta = {"runtime_s_this_invocation": round(time.time() - t0, 1), "null_only": args.null_only,
            "cell_types": types, "gene_set_sha256": sha,
            "n_sets_raw": {k: len(v) for k, v in collections.items()},
            "python": platform.python_version(), "platform": platform.platform(),
            "versions": {p: version(p) for p in ("gseapy", "pydeseq2", "scanpy", "pandas")},
            "config": {k: v for k, v in cfg.items() if k != "paths"}}
    (out / "run_meta.json").write_text(json.dumps(meta, indent=2, default=str))
    print(f"done in {meta['runtime_s_this_invocation']}s")


def run_real(adata, types, de_cfg, cfg, collections, out: Path) -> pd.DataFrame:
    """Real stim vs ctrl contrast: DE statistics -> GSEA preranked for both rankings."""
    pr, fdrs, focus, seed = cfg["prerank"], cfg["fdr"], cfg["focus_terms"], cfg["seed"]
    test, ref = de_cfg["levels"]
    t0 = time.time()
    real_rows, sum_rows, n_genes, secs = [], [], {}, {}
    for ct in types:
        t = time.time()
        sub = adata[adata.obs[de_cfg["label_key"]] == ct].copy()
        wx, pbres, n_cells, _ = run_pair(sub, de_cfg, de_cfg["condition_key"], test, ref,
                                         de_cfg["design"], True)
        n_genes[ct] = int(len(pbres))
        for method, de in (("wilcoxon", wx), ("pseudobulk_deseq2", pbres)):
            for coll, sets in collections.items():
                res = prerank(de["stat"], sets, permutations=pr["permutations"], seed=seed,
                              min_size=pr["min_size"], max_size=pr["max_size"],
                              weight=pr["weight"], threads=pr["threads"])
                res.insert(0, "collection", coll)
                res.insert(0, "method", method)
                res.insert(0, "cell_type", ct)
                real_rows.append(res)
                sum_rows.append({"cell_type": ct, "method": method, "collection": coll,
                                 "n_cells": n_cells, **summarise_enrichment(res, fdrs, focus)})
        secs[ct] = round(time.time() - t, 1)
        print(f"{ct}: done ({secs[ct]:.0f}s)")
    real = pd.concat(real_rows, ignore_index=True)
    # keep leading-edge genes only where a set is called, to keep the file small
    real.loc[real["fdr"].fillna(1) >= 0.25, "lead_genes"] = ""
    real.round(5).to_csv(out / "real_enrichment.csv.gz", index=False)
    real_sum = pd.DataFrame(sum_rows)

    # agreement between rankings, per cell type and collection
    agree = []
    for (ct, coll), d in real.groupby(["cell_type", "collection"]):
        piv = d.pivot(index="term", columns="method", values=["nes", "fdr"])
        nes = piv["nes"].dropna()
        sig = {m: set(piv.index[piv["fdr"][m].fillna(1) < 0.05]) for m in METHODS}
        inter = sig["wilcoxon"] & sig["pseudobulk_deseq2"]
        union = sig["wilcoxon"] | sig["pseudobulk_deseq2"]
        agree.append({"cell_type": ct, "collection": coll,
                      "spearman_nes": float(spearmanr(nes["wilcoxon"], nes["pseudobulk_deseq2"]).statistic),
                      "n_sig_both": len(inter), "only_wilcoxon": len(sig["wilcoxon"] - inter),
                      "only_pseudobulk": len(sig["pseudobulk_deseq2"] - inter),
                      "jaccard_fdr_0.05": len(inter) / len(union) if union else np.nan})
    agree = pd.DataFrame(agree)
    real_sum.to_csv(out / "real_summary.csv", index=False)
    agree.to_csv(out / "real_agreement.csv", index=False)
    fig_heatmap(real, focus, out / "hallmark_nes_heatmap.png")
    fig_nes_scatter(real, focus, out / "reactome_nes_scatter.png")
    print(real_sum[real_sum.collection == "hallmark"].to_string())
    print(agree.to_string())
    (out / "run_meta_real.json").write_text(json.dumps(
        {"runtime_s": round(time.time() - t0, 1), "seconds_per_cell_type": secs,
         "n_genes_tested": n_genes}, indent=2))
    return real_sum


def run_null(adata, types, donors_ok, de_cfg, cfg, collections, real_sum, out: Path):
    """Between-donor null pushed through DE -> ranking -> GSEA (Hallmark)."""
    pr, fdrs, focus, seed = cfg["prerank"], cfg["fdr"], cfg["focus_terms"], cfg["seed"]
    nc = cfg["permutation_null"]
    sets = collections[nc["collection"]]
    jobs = []
    for ct in types:
        donors = donors_ok[ct]
        if len(donors) % 2:
            donors = donors[:-1]
        sub = adata[(adata.obs[de_cfg["label_key"]] == ct)
                    & adata.obs[de_cfg["donor_key"]].astype(str).isin(donors)].copy()
        for split in balanced_splits(donors)[: nc["max_splits"]]:
            jobs.append((sub, split, ct))
    print(f"running {len(jobs)} null jobs on {nc['n_jobs']} workers")
    t = time.time()
    results = Parallel(n_jobs=nc["n_jobs"])(
        delayed(null_job)(sub, de_cfg, pr, sets, split, ct, fdrs, focus, seed)
        for sub, split, ct in jobs)
    print(f"nulls done in {time.time() - t:.0f}s")
    null_df = pd.DataFrame([r for res in results for r in res["rows"]])
    null_df.to_csv(out / "null_runs.csv", index=False)

    agg_spec = {"n_splits": ("split", "size"), "median_de_genes": ("n_de_genes", "median")}
    for f in fdrs:
        c = f"n_fdr_lt_{f}"
        agg_spec.update({f"median_sets_fdr_{f}": (c, "median"), f"max_sets_fdr_{f}": (c, "max"),
                         f"frac_splits_any_fdr_{f}": (c, lambda s: float((s > 0).mean()))})
    null_sum = null_df.groupby(["cell_type", "method"]).agg(**agg_spec).reset_index()
    null_sum.to_csv(out / "null_summary.csv", index=False)

    # which Hallmark sets recur under the null, and which genes pseudobulk calls repeatedly
    term_rows, gene_rows = [], []
    for (sub, split, ct), res in zip(jobs, results):
        for method in METHODS:
            d = res["nes"][method]
            for term in d.index[d["fdr"].fillna(1) < 0.05]:
                term_rows.append({"cell_type": ct, "method": method, "term": term,
                                  "nes": float(d.loc[term, "nes"]), "split": "+".join(split)})
            for g in res["sig_genes"][method]:
                gene_rows.append({"cell_type": ct, "method": method, "gene": g})
    n_split = null_df.groupby(["cell_type"])["split"].nunique()
    terms = pd.DataFrame(term_rows, columns=["cell_type", "method", "term", "nes", "split"])
    term_rec = (terms.groupby(["cell_type", "method", "term"])
                .agg(n_splits_fdr_0_05=("split", "size"), median_abs_nes=("nes", lambda s: s.abs().median()))
                .reset_index())
    term_rec["frac_splits"] = term_rec["n_splits_fdr_0_05"] / term_rec["cell_type"].map(n_split)
    term_rec.sort_values(["method", "n_splits_fdr_0_05"], ascending=[True, False]).to_csv(
        out / "null_term_recurrence.csv", index=False)
    genes = pd.DataFrame(gene_rows, columns=["cell_type", "method", "gene"])
    gene_rec = (genes.groupby(["cell_type", "method", "gene"]).size().rename("n_splits_padj_0_05")
                .reset_index())
    gene_rec["frac_splits"] = gene_rec["n_splits_padj_0_05"] / gene_rec["cell_type"].map(n_split)
    gene_rec = gene_rec.sort_values(["method", "cell_type", "n_splits_padj_0_05"],
                                    ascending=[True, True, False])
    gene_rec[gene_rec.method == "pseudobulk_deseq2"].to_csv(out / "null_gene_recurrence_pseudobulk.csv",
                                                           index=False)
    # Wilcoxon calls thousands of genes per split; keep its top 50 per cell type
    gene_rec[gene_rec.method == "wilcoxon"].groupby("cell_type").head(50).to_csv(
        out / "null_gene_recurrence_wilcoxon_top50.csv", index=False)
    fig_null(null_df, real_sum, fdrs[1], out / "null_pathway_calls.png")

    print(null_sum.to_string())
    print(term_rec.sort_values("n_splits_fdr_0_05", ascending=False).head(30).to_string())
    print(f"null stage done in {time.time() - t:.0f}s")


if __name__ == "__main__":
    main()
