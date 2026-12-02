"""External validation on two independent trial cohorts (GPL13158, a different Affymetrix platform):

  GSE206285 (UNIFI, ustekinumab): 550 UC + 18 HC biopsies at W0. Labels: total Mayo score (0-12),
      histological neutrophils in lamina propria / epithelium (0-3), faecal calprotectin, CRP,
      mucosal healing at W8, anti-TNF history.
  GSE92415 (PURSUIT, golimumab): 162 UC biopsies at W0 and W6 + 21 HC. Labels: total Mayo score,
      week-6 clinical response.

No model is retrained: scores are the ones frozen in results/A/final_models.json.
Neither cohort reports the endoscopic subscore per sample, so the target label differs from training
(total Mayo includes stool frequency, bleeding and physician assessment). Histological neutrophil grades
in GSE206285 are the closest tissue-level label.

Outputs: results/external/*.csv, fig_*.png
"""
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

from ucscore.config import load_config, rpath
from ucscore.geo import collapse_max_mean, read_gpl_annot_symbols, read_series_matrix_generic
from ucscore.metrics import auc_binary, cluster_bootstrap, ordinal_cindex, rho
from ucscore.scores import FixedGeneSet, SingleGene

warnings.filterwarnings("ignore")
cfg = load_config()
D = rpath(cfg["data"]["derived"])
OUT = rpath(cfg["results"]) / "external"
OUT.mkdir(parents=True, exist_ok=True)
SEED, NB = cfg["seed"], cfg["cv"]["bootstrap"]
ext = cfg["data"]["external"]

models = pd.read_pickle(D / "final_models.pkl")
scores_used = {k: models[k] for k in ["rank_score", "ktsp", "enet", "rank_score_panel", "enet_panel"]}
scores_used.update({f"gene_{g}": SingleGene(g) for g in cfg["baselines"]["single_genes"]})
scores_used["neutrophil_markers"] = FixedGeneSet(cfg["baselines"]["neutrophil_markers"])
mennillo = (FixedGeneSet(["REG1A", "OLFM4", "AGR2", "SPINK1"]), FixedGeneSet(["MMP1", "MMP2", "THBS1"]))

sym = read_gpl_annot_symbols(rpath(ext["gpl13158_annot"]))


def load(path):
    e, m = read_series_matrix_generic(rpath(path))
    g = collapse_max_mean(e, sym)
    return g, m


def score_all(X: pd.DataFrame) -> pd.DataFrame:
    S = pd.DataFrame({k: m.score(X) for k, m in scores_used.items()})
    S["mennillo_responder_minus_nr"] = mennillo[0].score(X) - mennillo[1].score(X)
    return S


def boot(d, fn, cluster="patient"):
    return cluster_bootstrap(d.reset_index(drop=True), fn, cluster, NB, SEED)


rows = []


def add(cohort, analysis, label, score, est, lo, hi, n, metric):
    rows.append(dict(cohort=cohort, analysis=analysis, label=label, score=score, metric=metric,
                     estimate=est, lo=lo, hi=hi, n=n))


# ============================================================ GSE206285 (UNIFI)
X1, m1 = load(ext["gse206285_matrix"])
add1 = pd.read_csv(rpath(ext["gse206285_extra"]), sep="\t", index_col=0)
add1.columns = [c.replace("Field[", "").replace("]", "") for c in add1.columns]
m1 = m1.join(add1)
m1["patient"] = m1["donor id"]
m1["uc"] = m1["diagnosis"].eq("ulcerative colitis")
m1["mh8"] = m1["mucosal healing at week 8"].map({"Y": 1, "N": 0})
m1["arm"] = np.where(m1.treatment.str.startswith("Ustekinumab"), "ustekinumab",
                     np.where(m1.treatment.eq("Placebo IV"), "placebo", "HC"))
S1 = score_all(X1[m1.index])
d1 = m1.join(S1)
print(f"GSE206285: {X1.shape[0]} genes, {len(m1)} samples, UC {m1.uc.sum()}")

uc1 = d1[d1.uc]
for k in S1.columns:
    for lab, nm in [("Mayo_score", "total Mayo (0-12)"), ("Neutrophils_LP", "histology: neutrophils in LP (0-3)"),
                    ("Neutrophils_Epithelium", "histology: neutrophils in epithelium (0-3)")]:
        q = uc1[["patient", lab, k]].dropna().rename(columns={lab: "y", k: "s"})
        est, lo, hi = boot(q, lambda z: ordinal_cindex(z.s, z.y))
        add("GSE206285", "severity", nm, k, est, lo, hi, len(q), "C-index")
    for lab in ["Calprotectin", "CRP"]:
        q = uc1[["patient", lab, k]].dropna().rename(columns={lab: "y", k: "s"})
        est, lo, hi = boot(q, lambda z: rho(z.s, z.y))
        add("GSE206285", "severity", lab, k, est, lo, hi, len(q), "Spearman")
    q = d1[["patient", "uc", k]].rename(columns={k: "s"})
    est, lo, hi = boot(q, lambda z: auc_binary(z.s, z.uc))
    add("GSE206285", "UC vs HC", "UC vs healthy", k, est, lo, hi, len(q), "AUC")
    # replication of variant B: W0 score -> mucosal healing W8 (lower severity = healing)
    for arm in ["ustekinumab", "placebo"]:
        q = uc1[(uc1.arm == arm)][["patient", "mh8", k]].dropna().rename(columns={k: "s"})
        sign = 1 if k.startswith("mennillo") else -1
        est, lo, hi = boot(q, lambda z, sg=sign: auc_binary(sg * z.s, z.mh8))
        add("GSE206285", f"B: W0 -> mucosal healing W8 ({arm})", f"MH {int(q.mh8.sum())}/{len(q)}", k,
            est, lo, hi, len(q), "AUC")
for arm in ["ustekinumab", "placebo"]:
    q = uc1[(uc1.arm == arm)][["patient", "mh8", "Mayo_score"]].dropna()
    est, lo, hi = boot(q, lambda z: auc_binary(-z.Mayo_score, z.mh8))
    add("GSE206285", f"B: W0 -> mucosal healing W8 ({arm})", f"MH {int(q.mh8.sum())}/{len(q)}",
        "baseline total Mayo", est, lo, hi, len(q), "AUC")
    q = uc1[(uc1.arm == arm)][["patient", "mh8", "Anti_TNF_history"]].dropna()
    est, lo, hi = boot(q, lambda z: auc_binary((z.Anti_TNF_history == "N").astype(float), z.mh8))
    add("GSE206285", f"B: W0 -> mucosal healing W8 ({arm})", f"MH {int(q.mh8.sum())}/{len(q)}",
        "anti-TNF naive (yes=1)", est, lo, hi, len(q), "AUC")

# adjusted model: does the molecular score add to clinical baseline covariates? (ustekinumab arm)
q = uc1[uc1.arm == "ustekinumab"][["mh8", "rank_score", "Mayo_score", "Anti_TNF_history", "Calprotectin"]].dropna()
q["z"] = (q.rank_score - q.rank_score.mean()) / q.rank_score.std()
q["log_calpro"] = np.log10(q.Calprotectin + 1)
fit = smf.logit("mh8 ~ z + Mayo_score + C(Anti_TNF_history) + log_calpro", q).fit(disp=0)
adj = pd.DataFrame({"OR": np.exp(fit.params), "lo": np.exp(fit.conf_int()[0]), "hi": np.exp(fit.conf_int()[1]),
                    "p": fit.pvalues})
adj.to_csv(OUT / "gse206285_mh8_adjusted_logit.csv", float_format="%.4g")
print(adj.round(3))

# ============================================================ GSE92415 (PURSUIT)
X2, m2 = load(ext["gse92415_matrix"])
m2["uc"] = m2["disease"].eq("Ulcerative Colitis (UC)")
m2["patient"] = m2.get("subject", pd.Series(index=m2.index, dtype=str)).fillna(m2.index.to_series())
m2["mayo"] = pd.to_numeric(m2["mayo score"], errors="coerce")
m2["resp6"] = m2["wk6response"].map({"Yes": 1, "No": 0})
m2["week"] = m2["visit"].map({"Week 0": 0, "Week 6": 6})
S2 = score_all(X2[m2.index])
d2 = m2.join(S2)
uc2 = d2[d2.uc]
print(f"GSE92415: {X2.shape[0]} genes, {len(m2)} samples, UC {m2.uc.sum()}, patients {uc2.patient.nunique()}")
for k in S2.columns:
    q = uc2[["patient", "mayo", k]].dropna().rename(columns={"mayo": "y", k: "s"})
    est, lo, hi = boot(q, lambda z: ordinal_cindex(z.s, z.y))
    add("GSE92415", "severity", "total Mayo (0-12), W0+W6", k, est, lo, hi, len(q), "C-index")
    q = d2[["patient", "uc", k]].rename(columns={k: "s"})
    est, lo, hi = boot(q, lambda z: auc_binary(z.s, z.uc))
    add("GSE92415", "UC vs HC", "UC vs healthy", k, est, lo, hi, len(q), "AUC")
    w = uc2.pivot_table(index="patient", columns="week", values=[k, "mayo"])
    w = w.dropna()
    q = pd.DataFrame({"patient": w.index, "ds": w[(k, 6)] - w[(k, 0)], "dm": w[("mayo", 6)] - w[("mayo", 0)]})
    est, lo, hi = boot(q, lambda z: rho(z.ds, z.dm))
    add("GSE92415", "longitudinal W0->W6", "delta total Mayo", k, est, lo, hi, len(q), "Spearman")
    base = uc2[uc2.week == 0]
    for arm in ["golimumab", "Placebo"]:
        q = base[base.treatment == arm][["patient", "resp6", k]].dropna().rename(columns={k: "s"})
        sign = 1 if k.startswith("mennillo") else -1
        est, lo, hi = boot(q, lambda z, sg=sign: auc_binary(sg * z.s, z.resp6))
        add("GSE92415", f"B: W0 -> clinical response W6 ({arm})", f"resp {int(q.resp6.sum())}/{len(q)}", k,
            est, lo, hi, len(q), "AUC")
base = uc2[uc2.week == 0]
for arm in ["golimumab", "Placebo"]:
    q = base[base.treatment == arm][["patient", "resp6", "mayo"]].dropna()
    est, lo, hi = boot(q, lambda z: auc_binary(-z.mayo, z.resp6))
    add("GSE92415", f"B: W0 -> clinical response W6 ({arm})", f"resp {int(q.resp6.sum())}/{len(q)}",
        "baseline total Mayo", est, lo, hi, len(q), "AUC")

res = pd.DataFrame(rows)
res.to_csv(OUT / "external_validation.csv", index=False, float_format="%.4f")
cov = pd.DataFrame({"cohort": ["GSE206285", "GSE92415"], "genes": [X1.shape[0], X2.shape[0]],
                    "rank_score_gene_coverage": [np.mean([g in X1.index for g in models["rank_score"].up + models["rank_score"].down]),
                                                 np.mean([g in X2.index for g in models["rank_score"].up + models["rank_score"].down])]})
cov.to_csv(OUT / "gene_coverage.csv", index=False, float_format="%.3f")
d1[[c for c in ["patient", "arm", "Mayo_score", "Neutrophils_LP", "Neutrophils_Epithelium", "mh8"] if c in d1] +
   list(S1.columns)].to_csv(OUT / "gse206285_scores.csv", float_format="%.4f")
d2[["patient", "treatment", "week", "mayo", "resp6", *S2.columns]].to_csv(OUT / "gse92415_scores.csv", float_format="%.4f")

pd.set_option("display.width", 250)
main = ["rank_score", "enet", "rank_score_panel", "ktsp", "neutrophil_markers", "gene_S100A8", "gene_CXCL8",
        "mennillo_responder_minus_nr", "baseline total Mayo", "anti-TNF naive (yes=1)"]
print(res[res.score.isin(main)].pivot_table(index="score", columns=["cohort", "analysis", "label"],
                                            values="estimate").T.round(3).to_string())

# ---------------------------------------------------------------- figure: severity on external cohorts
fig, axes = plt.subplots(1, 3, figsize=(13, 4))
ax = axes[0]
for i, v in enumerate(range(0, 4)):
    s = uc1.loc[uc1.Neutrophils_Epithelium == v, "rank_score"]
    ax.boxplot([s.values], positions=[i], widths=0.6, showfliers=False)
ax.set_xticks(range(4), ["0", "1", "2", "3"])
ax.set_xlabel("histology: neutrophils in epithelium")
ax.set_ylabel("rank score (frozen, trained on GSE73661)")
ax.set_title("GSE206285 (UNIFI), W0")
ax = axes[1]
ax.scatter(uc2.mayo + np.random.default_rng(0).normal(0, 0.12, len(uc2)), uc2.rank_score, s=8,
           c=np.where(uc2.week == 0, "#3b6ea8", "#e76f51"))
ax.set_xlabel("total Mayo score (blue W0, red W6)")
ax.set_title("GSE92415 (PURSUIT)")
ax = axes[2]
r = res[(res.analysis.str.startswith("B:")) & res.score.isin(["rank_score", "neutrophil_markers", "baseline total Mayo",
                                                              "mennillo_responder_minus_nr"])].reset_index(drop=True)
yy = np.arange(len(r))[::-1]
ax.errorbar(r.estimate, yy, xerr=[r.estimate - r.lo, r.hi - r.estimate], fmt="o", color="#e76f51", capsize=2)
ax.axvline(0.5, color="grey", ls=":")
ax.set_yticks(yy, [f"{a.split('(')[1][:-1]} · {s}" for a, s in zip(r.analysis, r.score, strict=True)], fontsize=7)
ax.set_xlabel("AUC, W0 -> response")
ax.set_title("Replication of B")
fig.tight_layout()
fig.savefig(OUT / "fig_external.png", dpi=150)
print("done")
