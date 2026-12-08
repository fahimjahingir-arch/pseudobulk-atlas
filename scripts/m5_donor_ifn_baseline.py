"""M5 follow-up: do the control samples of these lupus donors differ in interferon state?

The between-donor null (ctrl cells only) keeps calling interferon Hallmark sets. One explanation
is that donors differ in baseline interferon activity, which is common in lupus. This script
scores each donor's control pseudobulk for the Hallmark IFN-alpha set (mean log2 CPM of the set's
genes minus the mean over all tested genes) and compares the spread across donors with the
within-donor IFN-beta effect.

Usage: python scripts/m5_donor_ifn_baseline.py --config configs/m5_enrichment.yaml
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_m4 import eligible_types  # noqa: E402

from pbatlas.config import load_config  # noqa: E402
from pbatlas.enrich import read_gmt  # noqa: E402
from pbatlas.pseudobulk import aggregate_counts, filter_genes  # noqa: E402

TERM = "HALLMARK_INTERFERON_ALPHA_RESPONSE"


def set_score(counts: pd.DataFrame, genes: list[str]) -> pd.Series:
    """Per-sample mean log2(CPM + 1) of ``genes`` minus the mean over all genes."""
    cpm = counts.div(counts.sum(axis=1), axis=0) * 1e6
    lg = np.log2(cpm + 1)
    g = [x for x in genes if x in lg.columns]
    return lg[g].mean(axis=1) - lg.mean(axis=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/m5_enrichment.yaml")
    args = ap.parse_args()
    cfg = load_config(args.config)
    de_cfg = load_config(cfg["de_config"])
    out = Path(cfg["paths"]["results_dir"])
    spec = cfg["gene_sets"]["hallmark"]
    genes = read_gmt(Path(cfg["paths"]["geneset_dir"]) / spec["file"])[TERM]

    adata = ad.read_h5ad(cfg["paths"]["clean_h5ad"])
    donors_ok = eligible_types(adata, de_cfg)
    pb = de_cfg["pseudobulk"]
    test, ref = de_cfg["levels"]
    rows, per_donor = [], []
    for ct, donors in donors_ok.items():
        if len(donors) < pb["min_donors"]:
            continue
        sub = adata[(adata.obs[de_cfg["label_key"]] == ct)
                    & adata.obs[de_cfg["donor_key"]].astype(str).isin(donors)]
        counts, meta = aggregate_counts(sub, [de_cfg["donor_key"], de_cfg["condition_key"]],
                                        min_cells=pb["min_cells"])
        counts = filter_genes(counts, pb["gene_min_count"], pb["gene_min_samples"])
        s = set_score(counts, genes)
        df = meta.assign(score=s).pivot(index=de_cfg["donor_key"], columns=de_cfg["condition_key"],
                                        values="score").dropna()
        effect = df[test] - df[ref]
        rows.append({"cell_type": ct, "n_donors": len(df),
                     "n_set_genes_tested": int(sum(g in counts.columns for g in genes)),
                     "ctrl_score_min": df[ref].min(), "ctrl_score_max": df[ref].max(),
                     "ctrl_score_range": df[ref].max() - df[ref].min(),
                     "ctrl_score_sd": df[ref].std(ddof=1),
                     "stim_minus_ctrl_median": effect.median(), "stim_minus_ctrl_min": effect.min(),
                     "ctrl_range_over_median_effect": (df[ref].max() - df[ref].min()) / effect.median(),
                     "ctrl_high_donor": str(df[ref].idxmax()), "ctrl_low_donor": str(df[ref].idxmin())})
        per_donor.append(df.round(4).assign(cell_type=ct).reset_index())
    pd.concat(per_donor, ignore_index=True).to_csv(out / "donor_ifn_scores.csv", index=False)
    res = pd.DataFrame(rows).round(4)
    res.to_csv(out / "donor_ifn_baseline.csv", index=False)
    print(res.to_string())

    # does each null split's IFN-alpha NES follow how unevenly it splits baseline IFN state?
    scores = pd.concat(per_donor, ignore_index=True)
    scores[de_cfg["donor_key"]] = scores[de_cfg["donor_key"]].astype(str)
    null = pd.read_csv(out / "null_runs.csv")
    link = []
    for (ct, method), d in null.groupby(["cell_type", "method"]):
        base = scores[scores.cell_type == ct].set_index(de_cfg["donor_key"])[ref]
        gap = d["split"].map(lambda sp: base[base.index.isin(sp.split("+"))].mean()
                             - base[~base.index.isin(sp.split("+"))].mean())
        nes = d["interferon_alpha_response_nes"]
        sig = d["interferon_alpha_response_fdr"] < 0.05
        link.append({"cell_type": ct, "method": method, "n_splits": len(d),
                     "spearman_gap_vs_nes": spearmanr(gap, nes).statistic,
                     "frac_splits_ifna_fdr_0.05": sig.mean(),
                     "median_abs_gap_when_called": gap[sig].abs().median(),
                     "median_abs_gap_when_not": gap[~sig].abs().median()})
    link = pd.DataFrame(link).round(4)
    link.to_csv(out / "null_ifn_vs_donor_baseline.csv", index=False)
    print(link.to_string())


if __name__ == "__main__":
    main()
