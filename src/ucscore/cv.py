"""Patient-grouped repeated cross-validation producing out-of-fold scores for every learner."""
from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.model_selection import StratifiedGroupKFold

from .scores import gene_mes_correlation


def _one_fold(X, y, g, tr, te, learners):
    assert not set(g[tr]) & set(g[te]), "patient leakage"
    Xtr = X.iloc[:, tr]
    rho = gene_mes_correlation(Xtr, y[tr])
    out = {}
    for name, make in learners.items():
        m = make().fit(Xtr, y[tr], rho=rho, groups=g[tr])
        out[name] = m.score(X.iloc[:, te]).values
    return te, out


def oof_scores(X: pd.DataFrame, samples: pd.DataFrame, learners: dict[str, Callable[[], object]],
               n_splits: int = 5, n_repeats: int = 10, seed: int = 0, y_col: str = "mes",
               group_col: str = "patient", n_jobs: int = -1) -> pd.DataFrame:
    """Return samples x learners mean out-of-fold score (averaged over repeats).

    Gene selection happens inside every training fold (no leakage). Patients never straddle folds.
    """
    y = samples[y_col].values
    g = samples[group_col].values
    splits = []
    for r in range(n_repeats):
        skf = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed + r)
        splits += list(skf.split(X.T, y, g))
    res = Parallel(n_jobs=n_jobs)(delayed(_one_fold)(X, y, g, tr, te, learners) for tr, te in splits)
    acc = {k: np.zeros(len(samples)) for k in learners}
    cnt = np.zeros(len(samples))
    for te, out in res:
        for k, v in out.items():
            acc[k][te] += v
        cnt[te] += 1
    return pd.DataFrame({k: v / cnt for k, v in acc.items()}, index=samples.index)
