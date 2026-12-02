"""Metrics for an ordinal label and patient-clustered bootstrap confidence intervals."""
from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score


def ordinal_cindex(score, y) -> float:
    """P(score_i > score_j | y_i > y_j) over pairs with different labels; ties in score count 0.5."""
    s = np.asarray(score, float)
    y = np.asarray(y, float)
    ok = ~(np.isnan(s) | np.isnan(y))
    s, y = s[ok], y[ok]
    dy = y[:, None] - y[None, :]
    ds = s[:, None] - s[None, :]
    m = dy > 0
    if m.sum() == 0:
        return np.nan
    return float(((ds[m] > 0) + 0.5 * (ds[m] == 0)).mean())


def auc_binary(score, ybin) -> float:
    s = np.asarray(score, float)
    yb = np.asarray(ybin)
    ok = ~np.isnan(s)
    if len(np.unique(yb[ok])) < 2:
        return np.nan
    return float(roc_auc_score(yb[ok], s[ok]))


def rho(score, y) -> float:
    return float(spearmanr(score, y, nan_policy="omit").statistic)


METRICS: dict[str, Callable] = {
    "spearman": lambda s, y: rho(s, y),
    "cindex": lambda s, y: ordinal_cindex(s, y),
    "auc_mes_ge2": lambda s, y: auc_binary(s, np.asarray(y) >= 2),
}


def cluster_bootstrap(df: pd.DataFrame, fn: Callable[[pd.DataFrame], float], cluster: str = "patient",
                      n: int = 2000, seed: int = 0) -> tuple[float, float, float]:
    """Point estimate and percentile 95% CI, resampling whole patients."""
    rng = np.random.default_rng(seed)
    groups = {k: v.index.values for k, v in df.groupby(cluster)}
    keys = np.array(list(groups))
    est = fn(df)
    boots = []
    for _ in range(n):
        pick = rng.choice(keys, size=len(keys), replace=True)
        idx = np.concatenate([groups[k] for k in pick])
        b = df.loc[idx]
        v = fn(b.reset_index(drop=True))
        if not np.isnan(v):
            boots.append(v)
    lo, hi = np.percentile(boots, [2.5, 97.5]) if boots else (np.nan, np.nan)
    return float(est), float(lo), float(hi)


def summarise(df: pd.DataFrame, score_col: str, y_col: str = "mes", cluster: str = "patient",
              n_boot: int = 2000, seed: int = 0) -> dict:
    out = {}
    for name, f in METRICS.items():
        est, lo, hi = cluster_bootstrap(df, lambda d, f=f: f(d[score_col].values, d[y_col].values),
                                        cluster, n_boot, seed)
        out[name] = est
        out[f"{name}_lo"] = lo
        out[f"{name}_hi"] = hi
    out["n_samples"] = int(df[score_col].notna().sum())
    out["n_patients"] = int(df.loc[df[score_col].notna(), cluster].nunique())
    return out
