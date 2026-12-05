import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp


@pytest.fixture
def tiny_adata():
    """6 cells x 5 genes with hand-computable QC metrics."""
    X = np.array([
        [10, 0, 5, 5, 0],   # total 20, 3 genes, mt=5 (25%), ribo=5
        [0, 0, 0, 10, 0],   # total 10, 1 gene, mt=0, ribo=10
        [1, 1, 1, 1, 1],    # total 5, 5 genes, mt=1 (20%), ribo=1
        [0, 0, 0, 0, 0],    # empty droplet
        [4, 4, 0, 0, 2],
        [2, 0, 8, 0, 0],    # mt 80%
    ], dtype=np.float32)
    var = pd.DataFrame(index=["CD3E", "LYZ", "MT-CO1", "RPL13", "MS4A1"])
    obs = pd.DataFrame({"sample": ["a", "a", "a", "b", "b", "b"]}, index=[f"c{i}" for i in range(6)])
    return ad.AnnData(X=sp.csr_matrix(X), obs=obs, var=var)
