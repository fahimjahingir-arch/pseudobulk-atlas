"""M5b: does the interferon response hold up when donors, not cells, are the unit?

    python scripts/run_m5b.py --config configs/m5_enrichment.yaml

M5a ranked genes from a pooled comparison and ran GSEA on it, which treats the cells of one donor
as independent. This run tests the same gene sets across the 8 paired donors instead, and reports
the gap between the two as the result.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import anndata as ad
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_m4 import eligible_types  # noqa: E402

from pbatlas import donorlevel as DL  # noqa: E402
from pbatlas.config import load_config  # noqa: E402
from pbatlas.enrich import read_gmt, restrict_sets  # noqa: E402
from pbatlas.pseudobulk import aggregate_counts, filter_genes  # noqa: E402


def pooled_calls(results_dir: Path, cell_type: str, collection: str,
                 fdr: float) -> list[str]:
    """Terms GSEA called for this cell type at this FDR, from M5a's committed output."""
    path = results_dir / "real_enrichment.csv.gz"
    if not path.is_file():
        return []
    df = pd.read_csv(path)
    hit = df[(df["cell_type"] == cell_type) & (df["collection"] == collection)
             & (df["method"] == "pseudobulk_deseq2")]
    col = "FDR q-val" if "FDR q-val" in hit.columns else "fdr"
    return hit.loc[hit[col] < fdr, "Term" if "Term" in hit.columns else "term"].tolist()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default="configs/m5_enrichment.yaml")
    ap.add_argument("--collection", default="hallmark")
    ap.add_argument("--fdr", type=float, default=0.25)
    args = ap.parse_args()
    cfg = load_config(args.config)
    de_cfg = load_config(cfg["de_config"])
    out = Path(cfg["paths"]["results_dir"]); out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    spec = cfg["gene_sets"][args.collection]
    sets = read_gmt(Path(cfg["paths"]["geneset_dir"]) / spec["file"])
    adata = ad.read_h5ad(cfg["paths"]["clean_h5ad"])
    donors_ok = eligible_types(adata, de_cfg)
    pb = de_cfg["pseudobulk"]
    test, ref = de_cfg["levels"]

    per_type, summary = [], []
    for ct, donors in donors_ok.items():
        if len(donors) < pb["min_donors"]:
            continue
        sub = adata[(adata.obs[de_cfg["label_key"]] == ct)
                    & adata.obs[de_cfg["donor_key"]].astype(str).isin(donors)]
        counts, meta = aggregate_counts(sub, [de_cfg["donor_key"], de_cfg["condition_key"]],
                                        min_cells=pb["min_cells"])
        counts = filter_genes(counts, pb["gene_min_count"], pb["gene_min_samples"])
        usable = restrict_sets(sets, list(counts.columns),
                               spec.get("min_size", 10), spec.get("max_size", 500))
        res = DL.test_all_sets(counts, meta, usable, donor_key=de_cfg["donor_key"],
                               condition_key=de_cfg["condition_key"], test=test, ref=ref)
        if res.empty:
            continue
        res.insert(0, "cell_type", ct)
        per_type.append(res)

        pooled = pooled_calls(out, ct, args.collection, args.fdr)
        cmp = DL.compare_with_pooled(res, pooled, fdr=args.fdr)
        n_donors = int(res["n_donors"].max())
        summary.append({"cell_type": ct, "n_cells": int(sub.n_obs), "n_donors": n_donors,
                        "p_floor": DL.p_floor(n_donors), "n_sets_tested": int(len(res)),
                        "n_fdr_signed_rank": int((res["fdr_signed_rank"] < args.fdr).sum()),
                        "n_fdr_ttest": int((res["fdr_ttest"] < args.fdr).sum()),
                        "top_term": res.iloc[0]["term"],
                        "top_median_diff": round(float(res.iloc[0]["median_diff"]), 4),
                        **cmp})

    if not per_type:
        raise SystemExit("no cell type had enough paired donors")
    full = pd.concat(per_type, ignore_index=True)
    full.to_csv(out / "m5b_donor_level.csv.gz", index=False, compression="gzip")
    summ = pd.DataFrame(summary)
    summ.to_csv(out / "m5b_summary.csv", index=False)

    show = ["cell_type", "n_cells", "n_donors", "n_sets_tested", "n_fdr_ttest",
            "n_pooled", "n_both", "n_pooled_only"]
    print(summ[show].to_string(index=False))
    print(f"\nsigned-rank p floor at n={int(summ['n_donors'].max())}: "
          f"{DL.p_floor(int(summ['n_donors'].max())):.4f}")
    print("\ntop donor-level term per cell type:")
    print(summ[["cell_type", "top_term", "top_median_diff"]].to_string(index=False))

    (out / "m5b_meta.json").write_text(json.dumps({
        "question": "Does the interferon response survive when donors, not cells, are the unit?",
        "collection": args.collection, "fdr": args.fdr,
        "n_cell_types": int(len(summ)), "seconds": round(time.time() - t0, 1),
        "caveat": ("set_score is relative to the all-gene mean, so a real response induces a small "
                   "opposite shift in unrelated sets that is detectable at this n. Rank by median "
                   "difference, not by FDR."),
    }, indent=2) + "\n", encoding="utf-8")
    print(f"\nwrote {out}/m5b_summary.csv and m5b_donor_level.csv.gz")


if __name__ == "__main__":
    main()
