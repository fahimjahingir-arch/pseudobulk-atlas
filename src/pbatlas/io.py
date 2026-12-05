"""Download and load the Kang et al. (2018) IFN-beta PBMC dataset (GEO GSE96583, batch 2).

Batch 2 is eight lupus patients' PBMCs pooled in one 10x run per condition (control and
IFN-beta stimulated, 6 h). Donor identity and doublet status come from demuxlet, which uses
natural genetic variation, so we get an independent, genotype-based doublet label to
benchmark expression-based doublet detection against.
"""

from __future__ import annotations

import gzip
import urllib.request
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

GEO = "https://ftp.ncbi.nlm.nih.gov/geo"
KANG2018_FILES = {
    "GSM2560248_2.1.mtx.gz": f"{GEO}/samples/GSM2560nnn/GSM2560248/suppl/GSM2560248_2.1.mtx.gz",
    "GSM2560248_barcodes.tsv.gz": f"{GEO}/samples/GSM2560nnn/GSM2560248/suppl/GSM2560248_barcodes.tsv.gz",
    "GSM2560249_2.2.mtx.gz": f"{GEO}/samples/GSM2560nnn/GSM2560249/suppl/GSM2560249_2.2.mtx.gz",
    "GSM2560249_barcodes.tsv.gz": f"{GEO}/samples/GSM2560nnn/GSM2560249/suppl/GSM2560249_barcodes.tsv.gz",
    "GSE96583_batch2.genes.tsv.gz": f"{GEO}/series/GSE96nnn/GSE96583/suppl/GSE96583_batch2.genes.tsv.gz",
    "GSE96583_batch2.total.tsne.df.tsv.gz": f"{GEO}/series/GSE96nnn/GSE96583/suppl/GSE96583_batch2.total.tsne.df.tsv.gz",
}
# condition -> (matrix file, barcode file)
KANG2018_SAMPLES = {
    "ctrl": ("GSM2560248_2.1.mtx.gz", "GSM2560248_barcodes.tsv.gz"),
    "stim": ("GSM2560249_2.2.mtx.gz", "GSM2560249_barcodes.tsv.gz"),
}


def download_kang2018(raw_dir: str | Path, overwrite: bool = False) -> Path:
    """Fetch the six GEO files into ``raw_dir`` (skips files that already exist)."""
    raw_dir = Path(raw_dir)
    raw_dir.mkdir(parents=True, exist_ok=True)
    for name, url in KANG2018_FILES.items():
        dest = raw_dir / name
        if dest.exists() and not overwrite:
            continue
        tmp = dest.with_suffix(dest.suffix + ".part")
        urllib.request.urlretrieve(url, tmp)
        tmp.replace(dest)
    return raw_dir


def _read_lines(path: Path) -> list[str]:
    with gzip.open(path, "rt") as fh:
        return [line.rstrip("\n") for line in fh if line.strip()]


def _read_sample(raw_dir: Path, mtx_name: str, bc_name: str, condition: str) -> ad.AnnData:
    # GEO matrices are genes x cells; AnnData wants cells x genes
    counts = sp.csr_matrix(scipy.io.mmread(raw_dir / mtx_name).T, dtype=np.float32)
    barcodes = _read_lines(raw_dir / bc_name)
    if counts.shape[0] != len(barcodes):
        raise ValueError(f"{mtx_name}: {counts.shape[0]} cells but {len(barcodes)} barcodes")
    obs = pd.DataFrame(index=pd.Index(barcodes, name="barcode"))
    obs["condition"] = condition
    a = ad.AnnData(X=counts, obs=obs)
    # the two runs reuse the same barcode whitelist, so make names unique per condition
    a.obs_names = [f"{bc}_{condition}" for bc in barcodes]
    return a


def repair_barcodes(meta_names: pd.Index, matrix_names: pd.Index) -> tuple[pd.Index, int]:
    """Fix metadata barcodes like ``AAAC-11_stim`` whose 10x GEM suffix was doubled.

    In GSE96583 batch 2, 313 stimulated cells in the author table carry ``-11`` where the matrix
    has ``-1``. A name is rewritten only if it is absent from the matrix, its repaired form is
    present, and no other metadata row already uses the repaired form (so nothing can collide).
    """
    names = pd.Index(meta_names).astype(str)
    matrix = set(matrix_names)
    taken = set(names)
    out, n = [], 0
    for name in names:
        bc, _, cond = name.rpartition("_")
        if name not in matrix and bc.endswith("-11"):
            fixed = f"{bc[:-1]}_{cond}"
            if fixed in matrix and fixed not in taken:
                out.append(fixed)
                taken.add(fixed)
                n += 1
                continue
        out.append(name)
    return pd.Index(out), n


def load_kang2018(raw_dir: str | Path) -> ad.AnnData:
    """Return raw counts (cells x genes) with demuxlet donor/doublet annotations in ``obs``.

    obs columns: condition, donor, sample (donor_condition), demux_class (singlet/doublet/ambs),
    author_cell_type, author_cluster. Cells missing from the author metadata are dropped.
    """
    raw_dir = Path(raw_dir)
    genes = pd.read_csv(raw_dir / "GSE96583_batch2.genes.tsv.gz", sep="\t", header=None,
                        names=["gene_id", "symbol"])
    parts = [_read_sample(raw_dir, m, b, c) for c, (m, b) in KANG2018_SAMPLES.items()]
    for p in parts:
        if p.n_vars != len(genes):
            raise ValueError(f"matrix has {p.n_vars} genes but genes file lists {len(genes)}")
    adata = ad.concat(parts, axis=0, join="outer", merge="same")
    adata.var_names = pd.Index(genes["symbol"].astype(str))
    adata.var["gene_id"] = genes["gene_id"].values
    adata.var_names_make_unique()

    # GEO's header has one fewer field than the rows, so pandas makes the barcode the index
    meta = pd.read_csv(raw_dir / "GSE96583_batch2.total.tsne.df.tsv.gz", sep="\t")
    if "Unnamed: 0" in meta.columns:  # same table re-saved with a blank index header
        meta = meta.set_index("Unnamed: 0")
    meta.index = [f"{bc}_{st}" for bc, st in zip(meta.index, meta["stim"])]
    meta.index, n_repaired = repair_barcodes(meta.index, adata.obs_names)
    keep = adata.obs_names.intersection(meta.index)
    adata = adata[keep].copy()
    m = meta.loc[adata.obs_names]
    adata.obs["donor"] = m["ind"].astype(str).values
    adata.obs["demux_class"] = m["multiplets"].astype(str).values
    adata.obs["author_cell_type"] = m["cell"].astype(str).values
    adata.obs["author_cluster"] = m["cluster"].astype(str).values
    adata.obs["sample"] = adata.obs["donor"] + "_" + adata.obs["condition"]
    for col in ["condition", "donor", "demux_class", "author_cell_type", "author_cluster", "sample"]:
        adata.obs[col] = adata.obs[col].astype("category")
    adata.uns["dataset"] = {
        "name": "Kang et al. 2018, GSE96583 batch 2",
        "citation": "Kang HM et al. Multiplexed droplet single-cell RNA-sequencing using natural "
                    "genetic variation. Nat Biotechnol 36, 89-94 (2018). doi:10.1038/nbt.4042",
        "n_cells_in_matrices": int(sum(p.n_obs for p in parts)),
        "n_metadata_rows": int(len(meta)),
        "n_barcodes_repaired": int(n_repaired),
    }
    return adata
