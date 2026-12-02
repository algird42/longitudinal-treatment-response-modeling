"""Variant A, bulk part (GSE73661): train/evaluate severity scores against MES.

Outputs (results/A/):
  cv_metrics.csv            pooled patient-grouped CV, every learner, 95% patient-bootstrap CI
  drug_shift.csv            train GEMINI (VDZ/placebo) -> test IFX and reverse
  visit_confound.csv        does the score differ by visit at the same MES?
  longitudinal.csv          within-patient change of score vs change of MES
  residual_activity.csv     MES 0 after treatment vs healthy controls
  final_models.json         gene lists / pairs of models trained on all UC biopsies (used for transfer)
  oof_scores.csv            out-of-fold scores (aggregated results, no expression values)
  fig_*.png
"""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu

from ucscore.config import load_config, rpath
from ucscore.cv import oof_scores
from ucscore.metrics import cluster_bootstrap, ordinal_cindex, rho, summarise
from ucscore.scores import (
    KTSP,
    BestSingleGene,
    ENet,
    FixedGeneSet,
    RankScore,
    Restricted,
    SingleGene,
    gene_mes_correlation,
)

cfg = load_config()
D = rpath(cfg["data"]["derived"])
OUT = rpath(cfg["results"]) / "A"
OUT.mkdir(parents=True, exist_ok=True)
SEED = cfg["seed"]
NB = cfg["cv"]["bootstrap"]
sc = cfg["score"]

X = pd.read_parquet(D / "bulk_expr.parquet")
S = pd.read_parquet(D / "bulk_samples.parquet").set_index("gsm")
panel = set(pd.read_parquet(D / "cosmx_pb_counts.parquet").index)
sc_genes = set(pd.read_parquet(D / "scrna_pb_counts.parquet").index)
panel_bulk = sorted(panel & set(X.index))
print(f"CosMx panel genes measured in bulk: {len(panel_bulk)} / {len(panel)}")

uc = S[S.mes.notna()].copy()
Xuc = X[uc.index]


def learners(restrict: list[str] | None = None) -> dict:
    """Factory dict. `restrict` limits training genes (CosMx panel ablation)."""

    wrap = (lambda m: Restricted(m, restrict)) if restrict else (lambda m: m)
    return {
        "rank_score": lambda: wrap(RankScore(sc["n_up"], sc["n_down"])),
        "ktsp": lambda: wrap(KTSP(sc["ktsp_k"], sc["ktsp_candidates"])),
        "enet": lambda: wrap(ENet(sc["enet_candidates"], SEED)),
        "best_single_gene": lambda: wrap(BestSingleGene()),
    }


fixed = {f"gene_{g}": (lambda g=g: SingleGene(g)) for g in cfg["baselines"]["single_genes"]}
fixed["neutrophil_markers"] = lambda: FixedGeneSet(cfg["baselines"]["neutrophil_markers"])

# ---------------------------------------------------------------- 1. pooled CV
L = {**learners(), **{f"{k}_panel": v for k, v in learners(panel_bulk).items()}, **fixed}
oof = oof_scores(Xuc, uc, L, cfg["cv"]["n_splits"], cfg["cv"]["n_repeats"], SEED)
oof = oof.join(uc[["patient", "cohort", "visit", "mes", "week", "visit_response"]])
rows = []
for k in L:
    m = summarise(oof, k, n_boot=NB, seed=SEED)
    m["learner"] = k
    rows.append(m)
cvm = pd.DataFrame(rows).set_index("learner").sort_values("cindex", ascending=False)
cvm.to_csv(OUT / "cv_metrics.csv", float_format="%.4f")
print(cvm[["cindex", "cindex_lo", "cindex_hi", "spearman", "auc_mes_ge2"]].round(3))

# ---------------------------------------------------------------- 2. drug shift
gem = uc.cohort.isin(["VDZ", "placebo"])
shift_rows = []
for train_mask, tr_name, te_name in [(gem, "GEMINI(VDZ+pbo)", "IFX"), (~gem, "IFX", "GEMINI(VDZ+pbo)")]:
    tr, te = uc[train_mask], uc[~train_mask]
    r = gene_mes_correlation(Xuc[tr.index], tr.mes.values)
    for k, make in {**learners(), **fixed}.items():
        m = make().fit(Xuc[tr.index], tr.mes.values, rho=r, groups=tr.patient.values)
        s = m.score(Xuc[te.index])
        d = te[["patient", "mes"]].assign(s=s.values)
        est, lo, hi = cluster_bootstrap(d, lambda q: ordinal_cindex(q.s, q.mes), n=NB, seed=SEED)
        # same test samples scored by the pooled CV (both cohorts in training) as reference
        ref = ordinal_cindex(oof.loc[te.index, k], te.mes)
        shift_rows.append(dict(learner=k, train=tr_name, test=te_name, n_test=len(te),
                               cindex=est, cindex_lo=lo, cindex_hi=hi, cindex_pooled_cv=ref,
                               drop=ref - est))
shift = pd.DataFrame(shift_rows)
shift.to_csv(OUT / "drug_shift.csv", index=False, float_format="%.4f")
print(shift.round(3).to_string())

# ---------------------------------------------------------------- 3. visit confound
main = "rank_score"
vc_rows = []
for k in ["rank_score", "ktsp", "enet", "neutrophil_markers", "gene_S100A8"]:
    d = oof[["patient", "mes", "visit", k]].rename(columns={k: "s"}).copy()
    d["post"] = (d.visit != "baseline").astype(int)
    d["s_z"] = (d.s - d.s.mean()) / d.s.std()
    fit = smf.ols("s_z ~ mes + post", d).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(d.patient)[0]})
    severe = d[d.mes >= 2]
    p = mannwhitneyu(severe.s[severe.post == 0], severe.s[severe.post == 1]).pvalue
    vc_rows.append(dict(learner=k, beta_mes=fit.params["mes"], beta_post=fit.params["post"],
                        beta_post_lo=fit.conf_int().loc["post", 0], beta_post_hi=fit.conf_int().loc["post", 1],
                        p_post=fit.pvalues["post"], mwu_p_mes23_baseline_vs_post=p,
                        n_mes23_post=int((severe.post == 1).sum())))
vc = pd.DataFrame(vc_rows)
vc.to_csv(OUT / "visit_confound.csv", index=False, float_format="%.4g")
print(vc.round(3).to_string())

# ---------------------------------------------------------------- 4. longitudinal
lg_rows = []
pairs = []
for k in ["rank_score", "ktsp", "enet", "neutrophil_markers", "gene_S100A8"]:
    base = oof[oof.visit == "baseline"].set_index("patient")
    post = oof[oof.visit.isin(["early", "late"])].copy()
    post = post[post.patient.isin(base.index)]
    post["d_score"] = post[k].values - base.loc[post.patient, k].values
    post["d_mes"] = post.mes.values - base.loc[post.patient, "mes"].values
    est, lo, hi = cluster_bootstrap(post, lambda q: rho(q.d_score, q.d_mes), n=NB, seed=SEED)
    # mixed model: within-patient association (random intercept per patient)
    d = oof[["patient", "mes", k]].rename(columns={k: "s"})
    d["s_z"] = (d.s - d.s.mean()) / d.s.std()
    d["mes_pm"] = d.groupby("patient").mes.transform("mean")
    d["mes_wp"] = d.mes - d.mes_pm
    mm = smf.mixedlm("s_z ~ mes_wp + mes_pm", d, groups=d.patient).fit(reml=True)
    lg_rows.append(dict(learner=k, n_pairs=len(post), n_patients=post.patient.nunique(),
                        rho_delta=est, rho_delta_lo=lo, rho_delta_hi=hi,
                        within_patient_beta=mm.params["mes_wp"], within_patient_p=mm.pvalues["mes_wp"],
                        between_patient_beta=mm.params["mes_pm"]))
    if k == main:
        pairs = post
lg = pd.DataFrame(lg_rows)
lg.to_csv(OUT / "longitudinal.csv", index=False, float_format="%.4g")
print(lg.round(3).to_string())

# ---------------------------------------------------------------- final models (all UC) + controls
r_all = gene_mes_correlation(Xuc, uc.mes.values)
final = {
    "rank_score": RankScore(sc["n_up"], sc["n_down"]).fit(Xuc, uc.mes.values, rho=r_all),
    "ktsp": KTSP(sc["ktsp_k"], sc["ktsp_candidates"]).fit(Xuc, uc.mes.values, rho=r_all),
    "enet": ENet(sc["enet_candidates"], SEED).fit(Xuc, uc.mes.values, rho=r_all, groups=uc.patient.values),
}
Xp = Xuc.loc[panel_bulk]
r_p = r_all.loc[panel_bulk]
final_panel = {
    "rank_score_panel": RankScore(sc["n_up"], sc["n_down"]).fit(Xp, uc.mes.values, rho=r_p),
    "ktsp_panel": KTSP(sc["ktsp_k"], sc["ktsp_candidates"]).fit(Xp, uc.mes.values, rho=r_p),
    "enet_panel": ENet(sc["enet_candidates"], SEED).fit(Xp, uc.mes.values, rho=r_p, groups=uc.patient.values),
}
models_json = {
    "rank_score": {"up": final["rank_score"].up, "down": final["rank_score"].down},
    "ktsp": {"pairs": final["ktsp"].pairs},
    "enet": {"genes": final["enet"].genes, "coef": final["enet"].model.coef_.tolist(),
             "intercept": float(final["enet"].model.intercept_), "n_nonzero": final["enet"].n_nonzero},
    "rank_score_panel": {"up": final_panel["rank_score_panel"].up, "down": final_panel["rank_score_panel"].down},
    "ktsp_panel": {"pairs": final_panel["ktsp_panel"].pairs},
    "enet_panel": {"genes": final_panel["enet_panel"].genes,
                   "coef": final_panel["enet_panel"].model.coef_.tolist(),
                   "intercept": float(final_panel["enet_panel"].model.intercept_)},
    "panel_genes_in_bulk": len(panel_bulk),
    "scrna_overlap_rank_score": len(set(final["rank_score"].up + final["rank_score"].down) & sc_genes),
}
(OUT / "final_models.json").write_text(json.dumps(models_json, indent=1))
pd.to_pickle({**final, **final_panel}, D / "final_models.pkl")

# ---------------------------------------------------------------- 5. residual activity
ctrl = S[S.cohort == "control"]
res_rows = []
for k in ["rank_score", "ktsp", "enet"]:
    # score controls together with all biopsies: enet z-scores genes within the scored set
    c = final[k].score(X)[ctrl.index]
    healed = oof[(oof.mes == 0) & (oof.visit != "baseline")][k]
    m1 = oof[(oof.mes == 1) & (oof.visit != "baseline")][k]
    sev = oof[oof.mes >= 2][k]
    res_rows.append(dict(learner=k, controls_median=c.median(), mes0_post_median=healed.median(),
                         mes1_post_median=m1.median(), mes23_median=sev.median(),
                         n_controls=len(c), n_mes0_post=len(healed),
                         p_mes0_vs_controls=mannwhitneyu(healed, c).pvalue,
                         auc_mes0_vs_controls=float(mannwhitneyu(healed, c).statistic / (len(healed) * len(c)))))
res = pd.DataFrame(res_rows)
res.to_csv(OUT / "residual_activity.csv", index=False, float_format="%.4g")
print(res.round(3).to_string())

oof_out = oof.copy()
oof_out["controls_final_rank_score"] = np.nan
oof_out.to_csv(OUT / "oof_scores.csv", float_format="%.4f")
ctrl_scores = pd.DataFrame({k: final[k].score(X)[ctrl.index] for k in final}).join(ctrl[["patient"]])
ctrl_scores.to_csv(OUT / "control_scores.csv", float_format="%.4f")

# ---------------------------------------------------------------- figures
order = cvm.index.tolist()
fig, ax = plt.subplots(figsize=(6.5, 0.32 * len(order) + 1))
yy = np.arange(len(order))[::-1]
ax.errorbar(cvm.cindex, yy, xerr=[cvm.cindex - cvm.cindex_lo, cvm.cindex_hi - cvm.cindex], fmt="o",
            color="#3b6ea8", ecolor="#9db7d5", capsize=2)
ax.set_yticks(yy, order)
ax.axvline(0.5, color="grey", lw=0.8, ls=":")
ax.set_xlabel("Ordinal C-index vs MES (patient-grouped CV, 95% CI)")
ax.set_title("GSE73661: severity scores and baselines")
fig.tight_layout()
fig.savefig(OUT / "fig_cv_cindex.png", dpi=150)

fig, ax = plt.subplots(figsize=(6, 4))
groups = [ctrl_scores["rank_score"].values] + [oof.loc[oof.mes == m, main].values for m in range(4)]
ax.boxplot(groups, tick_labels=["control", "MES 0", "MES 1", "MES 2", "MES 3"], showfliers=False)
for i, g in enumerate(groups):
    ax.scatter(np.random.default_rng(0).normal(i + 1, 0.06, len(g)), g, s=8, alpha=0.6, color="#3b6ea8")
ax.set_ylabel("rank score (out-of-fold)")
ax.set_title("Score by endoscopic Mayo subscore")
fig.tight_layout()
fig.savefig(OUT / "fig_score_by_mes.png", dpi=150)

fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), sharey=True)
for ax, coh in zip(axes, ["GEMINI", "IFX"], strict=False):
    d = oof[oof.patient.str.startswith(coh)].sort_values("week")
    resp = d.groupby("patient").visit_response.agg(lambda s: "R" if (s == "R").any() else
                                                   ("NR" if (s == "NR").any() else "other"))
    for p, q in d.groupby("patient"):
        col = {"R": "#2a9d8f", "NR": "#e76f51", "other": "#bbbbbb"}[resp[p]]
        ax.plot(q.week.clip(upper=60), q[main], color=col, alpha=0.6, lw=1, marker="o", ms=3)
    ax.set_title(f"{coh}: green = responder, red = non-responder")
    ax.set_xlabel("week")
axes[0].set_ylabel("rank score (out-of-fold)")
fig.tight_layout()
fig.savefig(OUT / "fig_longitudinal.png", dpi=150)
print("done")
