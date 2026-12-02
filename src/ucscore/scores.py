"""Score families. All learners take a genes x samples frame (log scale) and a label vector.

Rank-based scores (`RankScore`, `KTSP`) only use within-sample gene orderings, so they can be applied
to any platform that measures the selected genes without cross-platform normalisation.
`ENet` needs per-dataset standardisation and is the expected-to-transfer-worst upper bound.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr
from sklearn.linear_model import ElasticNetCV
from sklearn.model_selection import GroupKFold


def gene_mes_correlation(X: pd.DataFrame, y: np.ndarray) -> pd.Series:
    """Spearman rho of every gene with the ordinal label (vectorised)."""
    R = np.apply_along_axis(rankdata, 1, X.values)
    ry = rankdata(y)
    R = R - R.mean(1, keepdims=True)
    ry = ry - ry.mean()
    num = R @ ry
    den = np.sqrt((R**2).sum(1) * (ry**2).sum())
    with np.errstate(invalid="ignore", divide="ignore"):
        rho = num / den
    return pd.Series(rho, index=X.index).fillna(0.0)


def within_sample_ranks(X: pd.DataFrame) -> pd.DataFrame:
    """Rank of each gene inside each sample, scaled to (0, 1]."""
    r = X.rank(axis=0, method="average")
    return r / r.count(axis=0)


@dataclass
class RankScore:
    """singscore-like: mean within-sample rank of up genes minus mean rank of down genes."""

    n_up: int = 50
    n_down: int = 50
    up: list[str] = field(default_factory=list)
    down: list[str] = field(default_factory=list)

    def fit(self, X: pd.DataFrame, y: np.ndarray, rho: pd.Series | None = None, groups=None) -> RankScore:
        rho = gene_mes_correlation(X, y) if rho is None else rho
        s = rho.sort_values()
        self.up = list(s.index[::-1][: self.n_up])
        self.down = list(s.index[: self.n_down]) if self.n_down else []
        return self

    def score(self, X: pd.DataFrame) -> pd.Series:
        R = within_sample_ranks(X)
        up = [g for g in self.up if g in R.index]
        down = [g for g in self.down if g in R.index]
        s = R.loc[up].mean(0)
        if down:
            s = s - R.loc[down].mean(0)
        return s


@dataclass
class FixedGeneSet:
    """Unsupervised baseline: mean within-sample rank of a fixed gene list (e.g. neutrophil markers)."""

    genes: list[str]

    def fit(self, X, y, rho=None, groups=None):
        return self

    def score(self, X: pd.DataFrame) -> pd.Series:
        R = within_sample_ranks(X)
        g = [x for x in self.genes if x in R.index]
        return R.loc[g].mean(0) if g else pd.Series(np.nan, index=X.columns)


@dataclass
class SingleGene:
    gene: str

    def fit(self, X, y, rho=None, groups=None):
        return self

    def score(self, X: pd.DataFrame) -> pd.Series:
        if self.gene not in X.index:
            return pd.Series(np.nan, index=X.columns)
        return within_sample_ranks(X).loc[self.gene]


@dataclass
class BestSingleGene:
    """Data-driven 1-gene baseline: the gene with the highest |rho| in the training fold."""

    gene: str | None = None
    sign: float = 1.0

    def fit(self, X, y, rho=None, groups=None):
        rho = gene_mes_correlation(X, y) if rho is None else rho
        self.gene = rho.abs().idxmax()
        self.sign = float(np.sign(rho[self.gene]))
        return self

    def score(self, X):
        if self.gene not in X.index:
            return pd.Series(np.nan, index=X.columns)
        return self.sign * within_sample_ranks(X).loc[self.gene]


@dataclass
class KTSP:
    """k disjoint top-scoring pairs for MES>=2 vs MES<=1. Score = fraction of pairs voting 'severe'."""

    k: int = 7
    n_candidates: int = 300
    pairs: list[tuple[str, str]] = field(default_factory=list)

    def fit(self, X: pd.DataFrame, y: np.ndarray, rho: pd.Series | None = None, groups=None) -> KTSP:
        yb = np.asarray(y) >= 2
        if yb.all() or (~yb).all():
            raise ValueError("k-TSP needs both classes")
        rho = gene_mes_correlation(X, y) if rho is None else rho
        cand = list(rho.abs().sort_values(ascending=False).index[: self.n_candidates])
        V = X.loc[cand].values
        # P(g_i < g_j) per class, for all candidate pairs
        less = V[:, None, :] < V[None, :, :]
        p1 = less[:, :, yb].mean(2)
        p0 = less[:, :, ~yb].mean(2)
        delta = p1 - p0  # >0: g_i < g_j more often in severe
        iu = np.triu_indices(len(cand), 1)
        order = np.argsort(-np.abs(delta[iu]))
        used: set[int] = set()
        self.pairs = []
        for o in order:
            i, j = iu[0][o], iu[1][o]
            if i in used or j in used:
                continue
            a, b = (cand[i], cand[j]) if delta[i, j] > 0 else (cand[j], cand[i])
            self.pairs.append((a, b))  # severe vote when a < b
            used |= {i, j}
            if len(self.pairs) == self.k:
                break
        return self

    def score(self, X: pd.DataFrame) -> pd.Series:
        votes = []
        for a, b in self.pairs:
            if a in X.index and b in X.index:
                votes.append((X.loc[a] < X.loc[b]).astype(float))
        if not votes:
            return pd.Series(np.nan, index=X.columns)
        return pd.concat(votes, axis=1).mean(1)


def zscore_rows(X: pd.DataFrame) -> pd.DataFrame:
    sd = X.std(axis=1).replace(0, np.nan)
    return X.sub(X.mean(axis=1), axis=0).div(sd, axis=0).fillna(0.0)


@dataclass
class ENet:
    """Elastic-net regression of MES on per-dataset z-scored genes (MES treated as interval-scaled)."""

    n_candidates: int = 1000
    seed: int = 0
    genes: list[str] = field(default_factory=list)
    model: ElasticNetCV | None = None

    def fit(self, X: pd.DataFrame, y: np.ndarray, rho: pd.Series | None = None, groups=None) -> ENet:
        rho = gene_mes_correlation(X, y) if rho is None else rho
        self.genes = list(rho.abs().sort_values(ascending=False).index[: self.n_candidates])
        Z = zscore_rows(X.loc[self.genes]).T.values
        # inner CV grouped by patient when groups are given (repeated visits must not leak)
        cv = list(GroupKFold(5).split(Z, y, groups)) if groups is not None else 5
        self.model = ElasticNetCV(l1_ratio=[0.2, 0.8], cv=cv, alphas=15, random_state=self.seed,
                                  max_iter=3000, tol=1e-3, selection="random").fit(Z, y)
        return self

    def score(self, X: pd.DataFrame) -> pd.Series:
        Xg = X.reindex(self.genes)
        Z = zscore_rows(Xg).fillna(0.0)  # genes missing on the target platform contribute 0
        return pd.Series(self.model.predict(Z.T.values), index=X.columns)

    @property
    def n_nonzero(self) -> int:
        return int((self.model.coef_ != 0).sum())


def spearman(a, b) -> float:
    return float(spearmanr(a, b, nan_policy="omit").statistic)


@dataclass
class Restricted:
    """Wrap a learner so that it only ever sees a fixed gene universe (e.g. the CosMx 1000-plex panel)."""

    base: object
    universe: list[str]

    def fit(self, X: pd.DataFrame, y, rho: pd.Series | None = None, groups=None) -> Restricted:
        Xr = X.loc[X.index.intersection(self.universe)]
        self.base.fit(Xr, y, rho=None if rho is None else rho.loc[Xr.index], groups=groups)
        return self

    def score(self, X: pd.DataFrame) -> pd.Series:
        return self.base.score(X.loc[X.index.intersection(self.universe)])
