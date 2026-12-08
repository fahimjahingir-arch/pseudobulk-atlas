"""Gene-set enrichment on DE statistics: GSEA preranked (gseapy) plus helpers.

Preranked GSEA walks down a list of genes sorted by a DE statistic and asks whether the members
of a gene set sit unusually close to the top or bottom. Its p-values come from permuting gene-set
membership, so they ask "is this set more extreme than a random set of the same size *in this
ranking*?". They say nothing about whether the ranking itself is trustworthy. A ranking built
from a pseudoreplicated per-cell test therefore produces confident pathway hits for whatever
donor-level programmes happen to differ between groups.
"""

from __future__ import annotations

import io
import zipfile
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np
import pandas as pd

ENRICH_COLUMNS = ["term", "es", "nes", "pval", "fdr", "set_size", "lead_genes"]


def fetch_file(url: str, dest: str | Path) -> str:
    """Download ``url`` to ``dest`` unless it already exists; return the file's sha256."""
    import hashlib
    import urllib.request

    dest = Path(dest)
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_suffix(dest.suffix + ".part")
        with urllib.request.urlopen(url, timeout=120) as r, open(tmp, "wb") as fh:
            fh.write(r.read())
        tmp.replace(dest)
    return hashlib.sha256(dest.read_bytes()).hexdigest()


def read_gmt(path: str | Path) -> dict[str, list[str]]:
    """Parse a GMT file (name, description, genes...) into ``{name: genes}``.

    Accepts a plain ``.gmt`` or a ``.zip`` holding exactly one ``.gmt`` (Reactome ships it that
    way). Duplicate genes within a set are dropped, keeping first-seen order.
    """
    path = Path(path)
    if path.suffix == ".zip":
        with zipfile.ZipFile(path) as zf:
            names = [n for n in zf.namelist() if n.endswith(".gmt")]
            if len(names) != 1:
                raise ValueError(f"expected one .gmt in {path.name}, found {names}")
            text = zf.read(names[0]).decode("utf-8")
    else:
        text = path.read_text(encoding="utf-8")
    sets: dict[str, list[str]] = {}
    for line in io.StringIO(text):
        parts = line.rstrip("\n\r").split("\t")
        if len(parts) < 3:
            continue
        genes = [g for g in parts[2:] if g]
        sets[parts[0]] = list(dict.fromkeys(genes))
    return sets


def restrict_sets(gene_sets: Mapping[str, Sequence[str]], universe: Sequence[str],
                  min_size: int = 15, max_size: int = 500) -> dict[str, list[str]]:
    """Intersect every set with the tested genes and keep sets of ``min_size..max_size``.

    Restricting to the tested universe first matters: a set's size, and so its null
    distribution, should count only genes that could appear in the ranking.
    """
    u = set(universe)
    out = {}
    for name, genes in gene_sets.items():
        kept = [g for g in genes if g in u]
        if min_size <= len(kept) <= max_size:
            out[name] = kept
    return out


def make_ranking(stat: pd.Series) -> pd.Series:
    """Clean a gene -> statistic series into a strictly ordered prerank list.

    Drops NaN/inf, collapses duplicate gene names (keeping the most extreme value) and sorts
    descending. Exact ties are broken by gene name so the ranking, and therefore the enrichment
    result, is deterministic.
    """
    s = pd.Series(stat, dtype=float).replace([np.inf, -np.inf], np.nan).dropna()
    s.index = s.index.astype(str)
    if s.index.has_duplicates:
        s = s.groupby(level=0).agg(lambda v: v.iloc[np.argmax(np.abs(v.to_numpy()))])
    df = pd.DataFrame({"gene": s.index, "stat": s.to_numpy()})
    df = df.sort_values(["stat", "gene"], ascending=[False, True], kind="mergesort")
    return pd.Series(df["stat"].to_numpy(), index=pd.Index(df["gene"].to_numpy(), name="gene"),
                     name="stat")


def prerank(ranking: pd.Series, gene_sets: Mapping[str, Sequence[str]], permutations: int = 1000,
            seed: int = 0, min_size: int = 15, max_size: int = 500, weight: float = 1.0,
            threads: int = 1) -> pd.DataFrame:
    """GSEA preranked via gseapy; returns a tidy frame sorted by NES (descending).

    Columns: ``term, es, nes, pval, fdr, set_size, lead_genes``. ``set_size`` counts only genes
    present in the ranking. ``fdr`` is GSEA's own FDR q-value (computed separately for positive
    and negative NES), not Benjamini–Hochberg.
    """
    import gseapy as gp

    rnk = make_ranking(ranking)
    sets = restrict_sets(gene_sets, rnk.index, min_size, max_size)
    if not sets:
        return pd.DataFrame(columns=ENRICH_COLUMNS)
    res = gp.prerank(rnk=rnk, gene_sets=sets, permutation_num=permutations, seed=seed,
                     min_size=min_size, max_size=max_size, weight=weight, threads=threads,
                     outdir=None, no_plot=True, verbose=False)
    df = res.res2d.rename(columns={"Term": "term", "ES": "es", "NES": "nes", "NOM p-val": "pval",
                                   "FDR q-val": "fdr", "Lead_genes": "lead_genes"})
    for col in ("es", "nes", "pval", "fdr"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df["set_size"] = df["term"].map(lambda t: len(sets[t]))
    return (df[ENRICH_COLUMNS].sort_values("nes", ascending=False, kind="mergesort")
            .reset_index(drop=True))


def n_enriched(res: pd.DataFrame, fdr: float = 0.25) -> int:
    """Number of gene sets with GSEA FDR q below ``fdr`` (NaN counts as not enriched)."""
    return int((res["fdr"].fillna(1.0) < fdr).sum())


def set_rank(res: pd.DataFrame, term: str) -> float:
    """1-based rank of ``term`` by NES (1 = most positively enriched); NaN if not tested."""
    hit = np.flatnonzero(res["term"].to_numpy() == term)
    return float(hit[0] + 1) if len(hit) else float("nan")
