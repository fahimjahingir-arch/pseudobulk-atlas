import gzip

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from pbatlas.io import KANG2018_SAMPLES, load_kang2018


def _write_gz_lines(path, lines):
    with gzip.open(path, "wt") as fh:
        fh.write("\n".join(lines) + "\n")


def _write_fake_geo(d, rng):
    genes = [("ENSG1", "CD3E"), ("ENSG2", "MT-CO1"), ("ENSG3", "LYZ"), ("ENSG4", "LYZ")]
    _write_gz_lines(d / "GSE96583_batch2.genes.tsv.gz", [f"{a}\t{b}" for a, b in genes])
    # both conditions share barcode names, like the real 10x runs
    bcs = ["AAAC-1", "AAAG-1", "AAAT-1"]
    meta_rows = []
    for cond, (mtx, bcf) in KANG2018_SAMPLES.items():
        m = sp.random(len(genes), len(bcs), density=0.7, random_state=rng, format="coo") * 10
        m.data = np.round(m.data)
        with gzip.open(d / mtx, "wb") as fh:
            scipy.io.mmwrite(fh, m)
        _write_gz_lines(d / bcf, bcs)
        # author metadata omits the last barcode (filtered by the authors)
        for i, bc in enumerate(bcs[:2]):
            meta_rows.append({"bc": bc, "tsne1": 0.0, "tsne2": 0.0, "ind": 101 + i, "stim": cond,
                              "cluster": 1, "cell": "B cells", "multiplets": "singlet" if i == 0 else "doublet"})
    # mimic GEO's layout: the header lacks the barcode column, rows start with the barcode
    cols = ["tsne1", "tsne2", "ind", "stim", "cluster", "cell", "multiplets"]
    lines = ["\t".join(cols)] + ["\t".join([r["bc"]] + [str(r[c]) for c in cols]) for r in meta_rows]
    _write_gz_lines(d / "GSE96583_batch2.total.tsne.df.tsv.gz", lines)


def test_load_kang2018_fake(tmp_path):
    _write_fake_geo(tmp_path, np.random.default_rng(0))
    a = load_kang2018(tmp_path)
    assert a.shape == (4, 4)  # 2 annotated cells x 2 conditions, 4 genes
    assert a.obs_names.is_unique
    assert set(a.obs["condition"]) == {"ctrl", "stim"}
    assert list(a.var_names) == ["CD3E", "MT-CO1", "LYZ", "LYZ-1"]
    assert a.obs.loc["AAAG-1_stim", "demux_class"] == "doublet"
    assert a.obs.loc["AAAC-1_ctrl", "sample"] == "101_ctrl"
    assert a.uns["dataset"]["n_cells_in_matrices"] == 6


def test_load_kang2018_counts_orientation(tmp_path):
    _write_fake_geo(tmp_path, np.random.default_rng(1))
    with gzip.open(tmp_path / KANG2018_SAMPLES["ctrl"][0], "rb") as fh:
        raw = scipy.io.mmread(fh).toarray()  # genes x cells
    a = load_kang2018(tmp_path)
    np.testing.assert_allclose(a["AAAC-1_ctrl"].X.toarray().ravel(), raw[:, 0])


def test_repair_barcodes_only_unambiguous():
    from pbatlas.io import repair_barcodes

    matrix = pd.Index(["A-1_stim", "B-1_stim", "C-1_stim", "D-11_stim"])
    meta = pd.Index(["A-11_stim", "B-1_stim", "B-11_stim", "D-11_stim", "E-11_stim"])
    fixed, n = repair_barcodes(meta, matrix)
    # A repaired; B-11 would collide with existing B-1; D-11 already matches; E has no target
    assert list(fixed) == ["A-1_stim", "B-1_stim", "B-11_stim", "D-11_stim", "E-11_stim"]
    assert n == 1
