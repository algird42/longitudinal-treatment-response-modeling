"""Pseudo-bulk aggregation of single-cell / spatial count matrices."""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp


def aggregate_counts(X, groups: pd.Series, genes: pd.Index) -> pd.DataFrame:
    """Sum raw counts per group. Returns genes x groups (int)."""
    codes, uniq = pd.factorize(groups, sort=True)
    G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
    Xc = X if sp.issparse(X) else sp.csr_matrix(X)
    summed = np.asarray((G @ Xc).todense())
    return pd.DataFrame(summed.T, index=genes, columns=uniq)


def log_cpm(counts: pd.DataFrame, prior: float = 1.0) -> pd.DataFrame:
    lib = counts.sum(axis=0)
    return np.log2(counts.div(lib, axis=1) * 1e6 + prior)
