"""Differential expression: per-cell Wilcoxon vs pseudobulk DESeq2, plus donor-level null designs.

The per-cell test treats every cell as an independent replicate. Cells from one donor share
that donor's genotype, age and sample handling, so they are pseudoreplicates. The test then
mistakes donor-to-donor variation for a condition effect, and its p-values shrink as the
number of cells grows. The pseudobulk test sums cells within each donor and models donor
variation explicitly.
"""

from __future__ import annotations

import warnings
from itertools import combinations
from typing import Sequence

import numpy as np
import pandas as pd
import scanpy as sc

DE_COLUMNS = ["log2fc", "stat", "pval", "padj"]


def wilcoxon_de(adata, condition_key: str, test: str, ref: str,
                genes: Sequence[str] | None = None) -> pd.DataFrame:
    """Cell-level Wilcoxon rank-sum test of ``test`` vs ``ref`` on log-normalised ``adata.X``.

    Returns a gene-indexed frame with ``log2fc`` (scanpy's estimate from the log1p means),
    ``stat`` (the rank-sum z-score), ``pval`` and Benjamini–Hochberg ``padj``.
    """
    sub = adata[adata.obs[condition_key].isin([test, ref])]
    if genes is not None:
        sub = sub[:, list(genes)]
    sub = sub.copy()
    sub.obs[condition_key] = sub.obs[condition_key].astype(str).astype("category")
    for lvl in (test, ref):
        if (sub.obs[condition_key] == lvl).sum() < 2:
            raise ValueError(f"need >= 2 cells in group {lvl!r}")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sc.tl.rank_genes_groups(sub, condition_key, groups=[test], reference=ref,
                                method="wilcoxon", tie_correct=True, n_genes=sub.n_vars,
                                key_added="_wx")
    df = sc.get.rank_genes_groups_df(sub, group=test, key="_wx").set_index("names")
    out = df.rename(columns={"logfoldchanges": "log2fc", "scores": "stat", "pvals": "pval",
                            "pvals_adj": "padj"})
    return out[DE_COLUMNS].reindex(sub.var_names)


def deseq2_de(counts: pd.DataFrame, meta: pd.DataFrame, design: str, factor: str,
              test: str, ref: str, n_cpus: int = 4) -> pd.DataFrame:
    """pydeseq2 Wald test for ``factor``: ``test`` vs ``ref`` under ``design``.

    ``stat`` is the Wald statistic (log2 fold change / its standard error).
    ``padj`` is NaN where DESeq2's independent filtering or Cook's-distance outlier handling
    removed the gene; callers should treat NaN as "not significant".
    """
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats

    inference = DefaultInference(n_cpus=n_cpus)
    meta = meta.copy()
    for col in meta.columns:
        if meta[col].dtype == object or str(meta[col].dtype) == "category":
            meta[col] = meta[col].astype(str)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dds = DeseqDataSet(counts=counts, metadata=meta, design=design, refit_cooks=True,
                           inference=inference, quiet=True)
        dds.deseq2()
        ds = DeseqStats(dds, contrast=[factor, test, ref], inference=inference, quiet=True)
        ds.summary()
    res = ds.results_df.rename(columns={"log2FoldChange": "log2fc", "pvalue": "pval"})
    return res[DE_COLUMNS].reindex(counts.columns)


def n_significant(res: pd.DataFrame, alpha: float = 0.05) -> int:
    """Number of genes with adjusted p below ``alpha`` (NaN counts as not significant)."""
    return int((res["padj"].fillna(1.0) < alpha).sum())


def balanced_splits(donors: Sequence[str]) -> list[tuple[str, ...]]:
    """All distinct ways to split ``donors`` into two equal halves.

    Each split is returned once, as the half containing the first donor, so a split and its
    mirror image (which give the same test up to the sign of the fold change) are not double
    counted. For 8 donors this is C(7, 3) = 35 splits.
    """
    donors = sorted(donors)
    n = len(donors)
    if n < 2 or n % 2:
        raise ValueError("need an even number of donors >= 2")
    first, rest = donors[0], donors[1:]
    return [(first, *c) for c in combinations(rest, n // 2 - 1)]


def mock_condition(obs: pd.DataFrame, donor_key: str, group_a: Sequence[str],
                   a: str = "A", b: str = "B") -> pd.Series:
    """Between-donor null: label each donor's cells ``a`` or ``b`` by membership in ``group_a``."""
    return pd.Series(np.where(obs[donor_key].astype(str).isin(group_a), a, b), index=obs.index)


def flip_condition(obs: pd.DataFrame, donor_key: str, condition_key: str,
                   flipped: Sequence[str], levels: tuple[str, str]) -> pd.Series:
    """Within-donor null: swap the two condition labels for donors in ``flipped``.

    With half the donors flipped, a real condition effect enters the "stim" arm from half the
    donors and the "ctrl" arm from the other half, so in a paired analysis it cancels in
    expectation. Pairing is preserved: every donor still has one sample per arm.
    """
    x, y = levels
    cond = obs[condition_key].astype(str)
    is_flip = obs[donor_key].astype(str).isin(flipped)
    swapped = cond.map({x: y, y: x}).fillna(cond)
    return pd.Series(np.where(is_flip, swapped, cond), index=obs.index)
