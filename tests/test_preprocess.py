import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from pbatlas.preprocess import normalize_and_embed


def test_normalize_and_embed_two_populations():
    rng = np.random.default_rng(0)
    n, g = 120, 60
    lam = np.full((n, g), 1.0)
    lam[: n // 2, :10] = 15.0  # population A marker genes
    lam[n // 2:, 10:20] = 15.0  # population B marker genes
    X = sp.csr_matrix(rng.poisson(lam).astype(np.float32))
    obs = pd.DataFrame({"sample": np.tile(["s1", "s2"], n // 2),
                        "truth": ["A"] * (n // 2) + ["B"] * (n // 2)}, index=[f"c{i}" for i in range(n)])
    a = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=[f"g{i}" for i in range(g)]))
    raw = a.X.copy()
    normalize_and_embed(a, n_top_genes=30, hvg_batch_key="sample", n_pcs=10, n_neighbors=10,
                        leiden_resolution=0.3)
    assert (a.layers["counts"] != raw).nnz == 0  # raw counts preserved
    assert a.obsm["X_umap"].shape == (n, 2)
    assert a.var["highly_variable"].sum() == 30
    ct = pd.crosstab(a.obs["leiden"], a.obs["truth"])
    # each Leiden cluster should be (almost) pure for one population
    assert (ct.max(axis=1) / ct.sum(axis=1)).min() > 0.95
