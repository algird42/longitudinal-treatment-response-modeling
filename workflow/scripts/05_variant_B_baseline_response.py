"""Variant B: can the W0 (pre-treatment) biopsy predict endoscopic response to vedolizumab?

Primary endpoint: response (MES 0-1) at the first post-induction endoscopy (W6 or W12), vedolizumab-treated
GEMINI patients. Secondary: W52 response. Drug-specificity check: the same predictors on infliximab W0.

Predictors, all fixed before looking at response labels except the last one:
  - MES at W0
  - severity score from variant A (out-of-fold, so the W0 sample never trained the score)
  - neutrophil marker score
  - literature signature from Mennillo 2024 CosMx (responders: REG1A, OLFM4, AGR2, SPINK1 up;
    non-responders: MMP1, MMP2, THBS1 up)
  - data-driven: L2 logistic regression on top-k genes chosen inside each LOO fold (nested LOOCV),
    with a label-permutation test

Outputs: results/B/*.csv, fig_*.png
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

from ucscore.config import load_config, rpath
from ucscore.scores import FixedGeneSet

cfg = load_config()
D = rpath(cfg["data"]["derived"])
OUT = rpath(cfg["results"]) / "B"
OUT.mkdir(parents=True, exist_ok=True)
SEED = cfg["seed"]
rng = np.random.default_rng(SEED)

X = pd.read_parquet(D / "bulk_expr.parquet")
S = pd.read_parquet(D / "bulk_samples.parquet").set_index("gsm")
oof = pd.read_csv(rpath(cfg["results"]) / "A" / "oof_scores.csv", index_col=0)


def patient_labels(s: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for p, q in s.groupby("patient"):
        e = q[q.visit == "early"].sort_values("week").visit_response.dropna()
        late = q[q.visit == "late"].sort_values("week").visit_response.dropna()
        w0 = q[q.visit == "baseline"]
        rows.append(dict(patient=p, cohort=q.cohort.iloc[0], regimen=q.regimen.iloc[0],
                         w0_gsm=w0.index[0] if len(w0) else None,
                         w0_mes=w0.mes.iloc[0] if len(w0) else np.nan,
                         early=e.iloc[0] if len(e) else None, late=late.iloc[-1] if len(late) else None))
    return pd.DataFrame(rows).set_index("patient")


lab = patient_labels(S)
lab = lab[lab.w0_gsm.notna()]
lit = FixedGeneSet(["REG1A", "OLFM4", "AGR2", "SPINK1"])
lit_nr = FixedGeneSet(["MMP1", "MMP2", "THBS1"])
neut = FixedGeneSet(cfg["baselines"]["neutrophil_markers"])
Xw0 = X[lab.w0_gsm.values]
Xw0.columns = lab.index
pred = pd.DataFrame(index=lab.index)
pred["w0_mes"] = lab.w0_mes
pred["severity_score_A"] = oof.reindex(lab.w0_gsm.values)["rank_score"].values
pred["neutrophil_markers"] = neut.score(Xw0)
pred["mennillo_responder_minus_nr"] = lit.score(Xw0) - lit_nr.score(Xw0)


def nested_loo_auc(Xg: pd.DataFrame, y: np.ndarray, k: int = 50, C: float = 0.1) -> tuple[float, np.ndarray]:
    """Gene selection (t-test top k) and L2 logistic fit inside each leave-one-out fold."""
    n = len(y)
    p = np.zeros(n)
    V = Xg.values
    for i in range(n):
        tr = np.arange(n) != i
        t = ttest_ind(V[:, tr][:, y[tr] == 1], V[:, tr][:, y[tr] == 0], axis=1).statistic
        top = np.argsort(-np.abs(np.nan_to_num(t)))[:k]
        Z = V[top][:, tr].T
        mu, sd = Z.mean(0), Z.std(0) + 1e-9
        m = LogisticRegression(C=C, max_iter=2000).fit((Z - mu) / sd, y[tr])
        p[i] = m.predict_proba(((V[top][:, i] - mu) / sd)[None, :])[0, 1]
    return float(roc_auc_score(y, p)), p


def boot_auc(y, s, n=2000):
    y, s = np.asarray(y), np.asarray(s, float)
    v = []
    for _ in range(n):
        i = rng.integers(0, len(y), len(y))
        if len(np.unique(y[i])) == 2:
            v.append(roc_auc_score(y[i], s[i]))
    return np.percentile(v, [2.5, 97.5])


endpoints = {
    "VDZ_early (W6/W12)": (lab.cohort == "VDZ") & lab.early.notna(),
    "VDZ_late (W52)": (lab.cohort == "VDZ") & lab.late.notna(),
    "IFX_early (W4-6)": (lab.cohort == "IFX") & lab.early.notna(),
}
rows = []
N_PERM = 200
for ep, mask in endpoints.items():
    col = "late" if "late" in ep else "early"
    y = (lab.loc[mask, col] == "R").astype(int).values
    pts = lab.index[mask]
    # higher predictor value should mean *response*; severity-type predictors are sign-flipped
    for name in pred.columns:
        s = pred.loc[pts, name].values
        sign = 1 if name.startswith("mennillo") else -1
        auc = roc_auc_score(y, sign * s)
        lo, hi = boot_auc(y, sign * s)
        rows.append(dict(endpoint=ep, predictor=name, n=len(y), n_responders=int(y.sum()), auc=auc,
                         auc_lo=lo, auc_hi=hi, perm_p=np.nan, direction="higher=responder" if sign > 0 else
                         "lower=responder"))
    expr = X.loc[:, lab.loc[pts, "w0_gsm"].values]
    expr = expr[expr.var(1) > 0.1]
    auc, p = nested_loo_auc(expr, y)
    null = [nested_loo_auc(expr, rng.permutation(y))[0] for _ in range(N_PERM)]
    lo, hi = boot_auc(y, p)
    rows.append(dict(endpoint=ep, predictor="data_driven_L2_logistic_top50 (nested LOO)", n=len(y),
                     n_responders=int(y.sum()), auc=auc, auc_lo=lo, auc_hi=hi,
                     perm_p=(1 + np.sum(np.array(null) >= auc)) / (1 + N_PERM), direction="model"))
    print(ep, "done", len(y), int(y.sum()))

res = pd.DataFrame(rows)
res.to_csv(OUT / "baseline_response_auc.csv", index=False, float_format="%.4f")
print(res.round(3).to_string())
lab.join(pred.drop(columns="w0_mes")).to_csv(OUT / "patient_table.csv", float_format="%.4f")

# what AUC could we even detect? width of the CI at AUC=0.5 for the primary endpoint
y = (lab.loc[endpoints["VDZ_early (W6/W12)"], "early"] == "R").astype(int).values
null_w = [roc_auc_score(y, rng.normal(size=len(y))) for _ in range(5000)]
pd.DataFrame({"quantity": ["null AUC 2.5%", "null AUC 97.5%"],
              "value": np.percentile(null_w, [2.5, 97.5])}).to_csv(OUT / "null_auc_range.csv", index=False,
                                                                     float_format="%.3f")

fig, ax = plt.subplots(figsize=(7, 3.8))
r = res[res.endpoint.str.startswith("VDZ_early")].reset_index(drop=True)
yy = np.arange(len(r))[::-1]
ax.errorbar(r.auc, yy, xerr=[r.auc - r.auc_lo, r.auc_hi - r.auc], fmt="o", color="#e76f51", capsize=2)
ax.axvspan(*np.percentile(null_w, [2.5, 97.5]), color="grey", alpha=0.15, label="95% range of AUC under no signal")
ax.axvline(0.5, color="grey", lw=0.8, ls=":")
ax.set_yticks(yy, r.predictor)
ax.set_xlabel("AUC for W6/W12 response (vedolizumab, 95% CI)")
ax.legend(loc="lower right", fontsize=8)
fig.tight_layout()
fig.savefig(OUT / "fig_baseline_auc.png", dpi=150)
