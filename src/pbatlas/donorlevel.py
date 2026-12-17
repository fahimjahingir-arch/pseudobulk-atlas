"""Donor-level paired testing of pathway activity.

M5a ranked genes from a pooled comparison and ran GSEA on that ranking. That treats the cells of
one donor as independent observations, which they are not: with 8 donors measured under both
conditions, the experiment has 8 independent units, not 24,000. The pooled test answers "do
interferon genes move in these cells", the donor-level test answers "do they move in these
people", and only the second generalises to a ninth donor.

This module does the second. For each cell type and gene set it scores every donor-condition
pseudobulk, takes the paired difference within each donor, and tests whether that difference is
consistently non-zero across donors. With n = 8 the signed-rank test's smallest attainable
two-sided p-value is 2/256 = 0.0078, so the floor is reported rather than discovered.

The point is not that the donor-level test is better. It is that the gap between the two is the
measurement: a set that survives both is supported by the design, and one that only survives
pooling was supported by cell count.

**Read the effect size, not the FDR.** :func:`set_score` is relative - it subtracts the mean over
all tested genes - so when one set moves, the background it is measured against moves too, and
every other set picks up a small opposite shift. That shift is tiny but highly consistent across
donors, and a consistent tiny shift is detectable: unrelated sets reach FDR < 0.05 as well. What
separates a real response from this compositional echo is magnitude, roughly an order of magnitude
in the median difference. A ranking by p-value alone will put the echo among the discoveries.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np
import pandas as pd
from scipy import stats

#: Smallest two-sided p the exact Wilcoxon signed-rank test can return, by n. Below n = 6 no
#: result can reach 0.05, so those cell types are reported as underpowered rather than as null.
SIGNED_RANK_P_FLOOR = {5: 0.0625, 6: 0.03125, 7: 0.015625, 8: 0.0078125, 9: 0.00390625}


def p_floor(n: int) -> float:
    """The exact test's resolution at this many pairs; 2/2**n, capped at 1."""
    return min(1.0, 2.0 / (2 ** n)) if n > 0 else 1.0


def set_score(counts: pd.DataFrame, genes: Sequence[str]) -> pd.Series:
    """Per-sample mean log2(CPM + 1) over ``genes``, minus the mean over all tested genes.

    The same scoring M5's donor interferon baseline used, kept identical on purpose so the two
    analyses cannot disagree because they measured activity differently.
    """
    cpm = counts.div(counts.sum(axis=1), axis=0) * 1e6
    lg = np.log2(cpm + 1)
    present = [g for g in genes if g in lg.columns]
    if not present:
        return pd.Series(np.nan, index=counts.index)
    return lg[present].mean(axis=1) - lg.mean(axis=1)


def paired_differences(scores: pd.Series, meta: pd.DataFrame, *, donor_key: str,
                       condition_key: str, test: str, ref: str) -> pd.Series:
    """One difference per donor, dropping donors that lack either condition.

    Dropping is explicit because an unpaired donor silently averaged into a paired test is the
    mistake this whole module exists to avoid at the cell level.
    """
    wide = (meta.assign(score=scores.to_numpy())
                .pivot(index=donor_key, columns=condition_key, values="score"))
    for level in (test, ref):
        if level not in wide.columns:
            return pd.Series(dtype=float)
    return (wide[test] - wide[ref]).dropna()


def test_set(diffs: pd.Series) -> dict:
    """Paired signed-rank and t-test on one set's donor differences.

    Both are reported. The signed-rank test makes no distributional assumption but is coarse at
    this n; the t-test is finer but assumes approximate normality of the differences. Agreement
    between them is worth more than either alone, and disagreement is worth reporting.
    """
    n = int(len(diffs))
    out = {"n_donors": n, "median_diff": float(np.median(diffs)) if n else np.nan,
           "mean_diff": float(np.mean(diffs)) if n else np.nan,
           "n_positive": int((diffs > 0).sum()), "p_floor": p_floor(n)}
    if n < 3 or np.allclose(diffs, 0):
        out.update(p_signed_rank=np.nan, p_ttest=np.nan, t_stat=np.nan)
        return out
    out["p_signed_rank"] = float(stats.wilcoxon(diffs, zero_method="wilcox",
                                                alternative="two-sided").pvalue)
    t = stats.ttest_1samp(diffs, 0.0)
    out["p_ttest"] = float(t.pvalue)
    out["t_stat"] = float(t.statistic)
    return out


def benjamini_hochberg(p: Sequence[float]) -> np.ndarray:
    """BH-adjusted p-values, with NaNs carried through rather than treated as 1."""
    p = np.asarray(p, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    if not ok.any():
        return out
    vals = p[ok]
    order = np.argsort(vals)
    ranked = vals[order]
    m = len(ranked)
    adj = ranked * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0, 1)
    res = np.empty(m)
    res[order] = adj
    out[ok] = res
    return out


def test_all_sets(counts: pd.DataFrame, meta: pd.DataFrame,
                  gene_sets: Mapping[str, Sequence[str]], *, donor_key: str,
                  condition_key: str, test: str, ref: str,
                  min_genes: int = 10) -> pd.DataFrame:
    """Every gene set with enough measured genes, tested across donors and BH-corrected."""
    rows = []
    for name, genes in gene_sets.items():
        present = [g for g in genes if g in counts.columns]
        if len(present) < min_genes:
            continue
        diffs = paired_differences(set_score(counts, present), meta, donor_key=donor_key,
                                   condition_key=condition_key, test=test, ref=ref)
        rows.append({"term": name, "n_genes_tested": len(present), **test_set(diffs)})
    if not rows:
        return pd.DataFrame(columns=["term", "n_genes_tested", "n_donors"])
    df = pd.DataFrame(rows)
    df["fdr_signed_rank"] = benjamini_hochberg(df["p_signed_rank"])
    df["fdr_ttest"] = benjamini_hochberg(df["p_ttest"])
    return df.sort_values("p_ttest", na_position="last").reset_index(drop=True)


def compare_with_pooled(donor: pd.DataFrame, pooled_terms: Sequence[str], *,
                        fdr: float = 0.25, column: str = "fdr_ttest") -> dict:
    """How the donor-level calls relate to the pooled GSEA calls for the same cell type.

    ``pooled_terms`` are the terms GSEA called at the same FDR. The counts that matter are the
    ones in both, and the ones only pooling found - the second is what cell-level pooling buys
    and the design does not support.
    """
    called = set(donor.loc[donor[column] < fdr, "term"])
    pooled = set(pooled_terms)
    return {"n_donor_level": len(called), "n_pooled": len(pooled),
            "n_both": len(called & pooled), "n_pooled_only": len(pooled - called),
            "n_donor_only": len(called - pooled),
            "pooled_only_examples": sorted(pooled - called)[:5]}
