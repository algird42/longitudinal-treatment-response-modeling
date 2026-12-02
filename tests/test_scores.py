import numpy as np
import pandas as pd
import pytest

from ucscore.cv import oof_scores
from ucscore.metrics import ordinal_cindex
from ucscore.scores import KTSP, RankScore, gene_mes_correlation


def toy(n_pat=20, visits=3, n_genes=60, seed=0):
    rng = np.random.default_rng(seed)
    rows, _cols = [], []
    for p in range(n_pat):
        for v in range(visits):
            rows.append(dict(sample=f"s{p}_{v}", patient=f"p{p}", mes=int(rng.integers(0, 4))))
    S = pd.DataFrame(rows).set_index("sample")
    X = pd.DataFrame(rng.normal(size=(n_genes, len(S))), index=[f"g{i}" for i in range(n_genes)], columns=S.index)
    for i in range(0, 10, 2):
        X.loc[f"g{i}"] += S.mes.values * (2.0 if i == 0 else 1.0)  # informative up genes
        X.loc[f"g{i + 1}"] -= S.mes.values * (2.0 if i == 0 else 1.0)  # informative down genes
    return X, S


def test_cindex_perfect_and_reversed():
    y = np.array([0, 1, 2, 3])
    assert ordinal_cindex(y, y) == 1.0
    assert ordinal_cindex(-y, y) == 0.0
    assert ordinal_cindex(np.zeros(4), y) == 0.5


def test_gene_correlation_finds_signal():
    X, S = toy()
    r = gene_mes_correlation(X, S.mes.values)
    assert r.idxmax() == "g0" and r.idxmin() == "g1"


def test_rank_score_is_platform_invariant():
    X, S = toy()
    m = RankScore(2, 2).fit(X, S.mes.values)
    # a monotone per-sample transformation (another platform/normalisation) must not change the score
    X2 = np.exp(X) * 3 + 7
    pd.testing.assert_series_equal(m.score(X), m.score(X2))


def test_ktsp_votes_in_unit_interval():
    X, S = toy()
    m = KTSP(k=3, n_candidates=20).fit(X, S.mes.values)
    s = m.score(X)
    assert ((s >= 0) & (s <= 1)).all()
    assert ordinal_cindex(s, S.mes) > 0.8


def test_oof_has_no_patient_leakage_and_learns():
    X, S = toy()
    oof = oof_scores(X, S, {"rs": lambda: RankScore(2, 2)}, n_splits=4, n_repeats=2, seed=1)
    assert oof.rs.notna().all()
    assert ordinal_cindex(oof.rs, S.mes) > 0.8


def test_ktsp_needs_both_classes():
    X, _S = toy()
    with pytest.raises(ValueError):
        KTSP().fit(X, np.zeros(X.shape[1]))
