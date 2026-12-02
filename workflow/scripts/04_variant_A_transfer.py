"""Variant A, transfer part: apply bulk-trained scores to scRNA pseudo-bulk (GSE250487) and CosMx FOV pseudo-bulk.

Outputs (results/A/):
  transfer_scrna.csv, transfer_cosmx.csv   metrics per score on each target
  transfer_cosmx_pairs.csv                 pre -> post change per patient (7 paired patients)
  cosmx_fov_scores.csv                     per-FOV scores (used by variant C)
  cosmx_score_gene_celltype.csv            where the score genes are expressed (share of counts per cell type)
  cosmx_score_vs_composition.csv           how much of the FOV score is explained by cell-type fractions
  fig_transfer_*.png
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

from ucscore.config import load_config, rpath
from ucscore.metrics import auc_binary, cluster_bootstrap, ordinal_cindex, rho
from ucscore.pseudobulk import log_cpm
from ucscore.scores import FixedGeneSet, SingleGene

cfg = load_config()
D = rpath(cfg["data"]["derived"])
OUT = rpath(cfg["results"]) / "A"
SEED, NB = cfg["seed"], cfg["cv"]["bootstrap"]
models = pd.read_pickle(D / "final_models.pkl")
cv = pd.read_csv(OUT / "cv_metrics.csv", index_col=0)

baselines = {f"gene_{g}": SingleGene(g) for g in cfg["baselines"]["single_genes"]}
baselines["neutrophil_markers"] = FixedGeneSet(cfg["baselines"]["neutrophil_markers"])


def gene_coverage(m, genes: set) -> float:
    if hasattr(m, "up"):
        g = m.up + m.down
    elif hasattr(m, "pairs"):
        g = [x for p in m.pairs for x in p]
    elif hasattr(m, "genes") and isinstance(m.genes, list) and hasattr(m, "model"):
        g = [x for x, c in zip(m.genes, m.model.coef_, strict=False) if c != 0]
    else:
        g = m.genes if hasattr(m, "genes") else [m.gene]
    return float(np.mean([x in genes for x in g])) if g else np.nan


def evaluate(scores: pd.DataFrame, meta: pd.DataFrame, y: str, cluster: str, models_used: dict,
             genes: set, target: str) -> pd.DataFrame:
    rows = []
    d0 = meta.join(scores)
    for k in scores:
        d = d0[[cluster, y, k]].dropna()
        d = d.rename(columns={k: "s"}).reset_index(drop=True)
        if d.empty:
            continue
        c, clo, chi = cluster_bootstrap(d, lambda q: ordinal_cindex(q.s, q[y]), cluster, NB, SEED)
        a, alo, ahi = cluster_bootstrap(d, lambda q: auc_binary(q.s, q[y] >= 2), cluster, NB, SEED)
        base = k.replace("_panel", "")
        ref = cv.loc[k, "cindex"] if k in cv.index else np.nan
        rows.append(dict(target=target, score=k, n=len(d), n_patients=d[cluster].nunique(),
                         gene_coverage=gene_coverage(models_used[k], genes) if k in models_used else np.nan,
                         cindex=c, cindex_lo=clo, cindex_hi=chi, auc_severe=a, auc_lo=alo, auc_hi=ahi,
                         spearman=rho(d.s, d[y]), bulk_cv_cindex=ref, drop_vs_bulk=ref - c, _base=base))
    return pd.DataFrame(rows).drop(columns="_base")


all_models = {**models, **baselines}

# ---------------------------------------------------------------- scRNA pseudo-bulk
cnt = pd.read_parquet(D / "scrna_pb_counts.parquet")
meta = pd.read_parquet(D / "scrna_pb_samples.parquet")
meta = meta.astype({c: str for c in meta.columns if str(meta[c].dtype) == "category"})
Xs = log_cpm(cnt)
Xs = Xs[(cnt > 0).mean(1) >= 0.5]  # expressed genes only, so ranks are not dominated by zeros
sev_map = {"HC": 0, "Severity_0_1": 1, "Severity_2_3": 2}
meta["y"] = meta.severity.map(sev_map).astype(float)
use = {k: m for k, m in all_models.items() if not k.endswith("_panel")}
S_sc = pd.DataFrame({k: m.score(Xs[meta.index]) for k, m in use.items()})
res_sc = evaluate(S_sc, meta[["patient", "y"]], "y", "patient", use, set(Xs.index), "scRNA (HC=0, MES0-1=1, MES2-3=2)")
# AUC within UC only: severe vs mild
uc = meta[meta.condition != "HC"]
res_sc["auc_uc_severe_vs_mild"] = [auc_binary(S_sc.loc[uc.index, k], uc.y == 2) for k in res_sc.score]
res_sc.to_csv(OUT / "transfer_scrna.csv", index=False, float_format="%.4f")
print(res_sc[["score", "gene_coverage", "cindex", "cindex_lo", "cindex_hi", "auc_uc_severe_vs_mild"]].round(3))
S_sc.join(meta).to_csv(OUT / "scrna_sample_scores.csv", float_format="%.4f")

# ---------------------------------------------------------------- CosMx FOV pseudo-bulk
cc = pd.read_parquet(D / "cosmx_pb_counts.parquet")
fm = pd.read_parquet(D / "cosmx_fov.parquet")
fm = fm.astype({c: str for c in fm.columns if str(fm[c].dtype) == "category"})
Xc = log_cpm(cc)
fm["y"] = fm.mes  # HC -> NaN, evaluated on UC FOVs
S_cx = pd.DataFrame({k: m.score(Xc[fm.index]) for k, m in all_models.items()})
res_cx = evaluate(S_cx, fm[["patient", "y"]], "y", "patient", all_models, set(Xc.index), "CosMx FOV (UC, MES 0-3)")
# controls vs UC MES0 (molecular residual) and HC vs any UC
hc = fm.timepoint == "HC"
res_cx["auc_uc_vs_hc"] = [auc_binary(S_cx[k], ~hc) for k in res_cx.score]
res_cx.to_csv(OUT / "transfer_cosmx.csv", index=False, float_format="%.4f")
print(res_cx[["score", "gene_coverage", "cindex", "cindex_lo", "cindex_hi", "bulk_cv_cindex", "auc_uc_vs_hc"]].round(3))
fov_scores = S_cx.join(fm)
fov_scores.to_csv(OUT / "cosmx_fov_scores.csv", float_format="%.4f")

# within-patient (paired pre/post): patient x timepoint means
pairs = []
for k in ["rank_score_panel", "ktsp_panel", "enet_panel", "neutrophil_markers"]:
    q = fov_scores[fov_scores.timepoint != "HC"].groupby(["patient", "timepoint"]).agg(
        s=(k, "mean"), mes=("mes", "mean"), response=("response", "first")).reset_index()
    w = q.pivot(index="patient", columns="timepoint", values=["s", "mes"]).dropna()
    w.columns = [f"{a}_{b}" for a, b in w.columns]
    w["d_s"] = w.s_post - w.s_pre
    w["d_mes"] = w.mes_post - w.mes_pre
    w["response"] = q.drop_duplicates("patient").set_index("patient").loc[w.index, "response"]
    w["score"] = k
    pairs.append(w.reset_index())
pairs = pd.concat(pairs)
pairs.to_csv(OUT / "transfer_cosmx_pairs.csv", index=False, float_format="%.4f")
print(pairs.groupby("score").apply(lambda g: pd.Series({"n": len(g), "rho_dscore_dmes": rho(g.d_s, g.d_mes),
      "sign_agree": float((np.sign(g.d_s) == np.sign(g.d_mes)).mean())})).round(3))

# ---------------------------------------------------------------- interpretation: which cells carry the score
ct = pd.read_parquet(D / "cosmx_pb_celltype_counts.parquet")
ctype = ct.columns.str.split("|").str[1]
by_ct = ct.T.groupby(ctype.values).sum().T  # genes x cell types
rs = models["rank_score_panel"]
share = by_ct.loc[[g for g in rs.up + rs.down if g in by_ct.index]]
share = share.div(share.sum(1), axis=0)
share.insert(0, "direction", ["up" if g in rs.up else "down" for g in share.index])
share.to_csv(OUT / "cosmx_score_gene_celltype.csv", float_format="%.4f")
dominant = share.drop(columns="direction").idxmax(1)
print("up-genes, dominant cell type:\n", dominant[share.direction == "up"].value_counts().head(10))

cells = pd.read_parquet(D / "cosmx_cells.parquet")
frac = pd.crosstab(cells.fov, cells.cell_type, normalize="index")
frac.index = frac.index.astype(str)
d = fov_scores.join(frac, how="left")
d = d[d.timepoint != "HC"].copy()
comp_rows = []
key_types = ["05F-MNP_monocyte_neutrophil", "05G-MNP_activated", "01C_24_activated_fibroblast",
             "11_22-IgG_plasma_cell", "13-IEC_crypt_base_MHCIIhi", "01-IEC_crypt_base"]
for t in key_types:
    comp_rows.append(dict(predictor=t, rho_with_rank_score_panel=rho(d[t], d.rank_score_panel),
                          rho_with_mes=rho(d[t], d.mes)))
d2 = d.rename(columns=lambda c: c.replace("-", "_").replace(" ", "_"))
f_comp = "rank_score_panel ~ " + " + ".join(
    "Q('" + t.replace("-", "_") + "')" for t in key_types)
fit_c = smf.ols(f_comp, d2).fit()
fit_m = smf.ols("rank_score_panel ~ mes", d2).fit()
comp_rows.append(dict(predictor="R2: score ~ 6 key cell-type fractions", rho_with_rank_score_panel=fit_c.rsquared))
comp_rows.append(dict(predictor="R2: score ~ MES", rho_with_rank_score_panel=fit_m.rsquared))
pd.DataFrame(comp_rows).to_csv(OUT / "cosmx_score_vs_composition.csv", index=False, float_format="%.4f")
print(pd.DataFrame(comp_rows).round(3))

# ---------------------------------------------------------------- figures
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
ax = axes[0]
for i, lvl in enumerate(["HC", "Severity_0_1", "Severity_2_3"]):
    v = S_sc.loc[meta.severity == lvl, "rank_score"]
    ax.scatter(np.full(len(v), i) + np.random.default_rng(1).normal(0, 0.05, len(v)), v, color="#3b6ea8")
ax.set_xticks([0, 1, 2], ["HC", "UC MES 0-1", "UC MES 2-3"])
ax.set_title("scRNA pseudo-bulk (21 biopsies)")
ax.set_ylabel("bulk-trained rank score")
ax = axes[1]
lv = ["HC", 0, 1, 2, 3]
for i, m in enumerate(lv):
    v = fov_scores.loc[(fov_scores.timepoint == "HC") if m == "HC" else (fov_scores.mes == m), "rank_score_panel"]
    ax.scatter(np.full(len(v), i) + np.random.default_rng(1).normal(0, 0.05, len(v)), v, color="#3b6ea8", s=12)
ax.set_xticks(range(5), ["HC", "MES 0", "MES 1", "MES 2", "MES 3"])
ax.set_title("CosMx FOV pseudo-bulk (73 FOV), panel score")
fig.tight_layout()
fig.savefig(OUT / "fig_transfer.png", dpi=150)
print("done")
