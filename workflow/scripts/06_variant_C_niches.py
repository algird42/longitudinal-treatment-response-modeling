"""Variant C: spatial niches in CosMx and how they relate to MES, vedolizumab response and the variant-A score.

Niche = k-means cluster of each cell's neighbourhood composition (k nearest neighbours in the same FOV).
All inference is at the patient level (11 UC patients, 7 with pre/post pairs); FOVs are not independent.

Outputs: results/C/*.csv, fig_*.png
"""
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.spatial import cKDTree
from sklearn.cluster import KMeans

from ucscore.config import load_config, rpath
from ucscore.metrics import cluster_bootstrap, rho

warnings.filterwarnings("ignore")
cfg = load_config()
D = rpath(cfg["data"]["derived"])
OUT = rpath(cfg["results"]) / "C"
OUT.mkdir(parents=True, exist_ok=True)
SEED, NB = cfg["seed"], cfg["cv"]["bootstrap"]
K = cfg["cosmx"]["niche_k_neighbors"]
UM = cfg["cosmx"]["um_per_px"]

cells = pd.read_parquet(D / "cosmx_cells.parquet")
fm = pd.read_parquet(D / "cosmx_fov.parquet")
fov_scores = pd.read_csv(rpath(cfg["results"]) / "A" / "cosmx_fov_scores.csv", index_col=0)
fov_scores.index = fov_scores.index.astype(str)
# merge the five 'unassigned' clusters into one label
cells["ct"] = np.where(cells.cell_type.str.contains("unassigned"), "unassigned", cells.cell_type)
types = sorted(cells.ct.unique())
onehot = pd.get_dummies(cells.ct)[types].values.astype(float)

nb = np.zeros_like(onehot)
dist_k = np.zeros(len(cells))
for _fov, idx in cells.groupby("fov").indices.items():
    xy = cells.iloc[idx][["x", "y"]].values
    tree = cKDTree(xy)
    d, j = tree.query(xy, k=min(K + 1, len(idx)))
    nb[idx] = onehot[idx][j[:, 1:]].mean(1)
    dist_k[idx] = d[:, -1] * UM
print(f"median distance to {K}th neighbour: {np.median(dist_k):.1f} um")

km = KMeans(cfg["cosmx"]["n_niches"], n_init=10, random_state=SEED).fit(nb)
cells["niche"] = km.labels_
prof = pd.DataFrame(km.cluster_centers_, columns=types)
# name each niche by its top-2 cell types
# name each niche by its top-2 *annotated* cell types (unassigned cells are ~20% everywhere)
names = {i: " + ".join(prof.loc[i].drop("unassigned").sort_values(ascending=False).index[:2]) for i in prof.index}
cells["niche_name"] = cells.niche.map(lambda i: f"N{i}: {names[i]}")
prof.index = [f"N{i}: {names[i]}" for i in prof.index]
prof.to_csv(OUT / "niche_profiles.csv", float_format="%.3f")

nf = pd.crosstab(cells.fov, cells.niche_name, normalize="index")
nf.index = nf.index.astype(str)
d = fm.join(nf)
d.to_csv(OUT / "fov_niche_fractions.csv", float_format="%.4f")

# --------------------------------------------------- niche fraction vs MES (UC FOVs), patient-level CI
rows = []
uc = d[d.timepoint != "HC"].copy()
for n in nf.columns:
    q = uc[["patient", "mes", n]].rename(columns={n: "f"}).reset_index(drop=True)
    est, lo, hi = cluster_bootstrap(q, lambda z: rho(z.f, z.mes), "patient", NB, SEED)
    mm = smf.mixedlm("f ~ mes", q, groups=q.patient).fit(reml=True)
    rows.append(dict(niche=n, mean_frac_HC=d.loc[d.timepoint == "HC", n].mean(),
                     mean_frac_UC_mes0=uc.loc[uc.mes == 0, n].mean(), mean_frac_UC_mes3=uc.loc[uc.mes == 3, n].mean(),
                     rho_mes=est, rho_lo=lo, rho_hi=hi, mixed_beta_per_mes=mm.params["mes"],
                     mixed_p=mm.pvalues["mes"]))
assoc = pd.DataFrame(rows).sort_values("rho_mes")
assoc.to_csv(OUT / "niche_vs_mes.csv", index=False, float_format="%.4g")
print(assoc.round(3).to_string())

# --------------------------------------------------- pre -> post by response (paired patients only)
pt = uc.groupby(["patient", "timepoint"])[list(nf.columns)].mean()
resp = uc.groupby("patient").response.first()
paired = [p for p in resp.index if (p, "pre") in pt.index and (p, "post") in pt.index]
delta = pd.DataFrame({p: pt.loc[(p, "post")] - pt.loc[(p, "pre")] for p in paired}).T
delta["response"] = resp.loc[delta.index]
dl = delta.melt(id_vars="response", var_name="niche", value_name="delta", ignore_index=False)
summary = dl.groupby(["niche", "response"]).delta.agg(["mean", "count"]).unstack()
summary.to_csv(OUT / "niche_change_pre_post_by_response.csv", float_format="%.4f")
delta.to_csv(OUT / "niche_change_per_patient.csv", float_format="%.4f")
print(summary.round(3))

# --------------------------------------------------- link to variant A: does the score live in specific niches?
link = []
j = uc.join(fov_scores[["rank_score_panel"]])
for n in nf.columns:
    q = j[["patient", "rank_score_panel", n]].rename(columns={n: "f"}).reset_index(drop=True)
    est, lo, hi = cluster_bootstrap(q, lambda z: rho(z.f, z.rank_score_panel), "patient", NB, SEED)
    link.append(dict(niche=n, rho_with_A_score=est, lo=lo, hi=hi))
link = pd.DataFrame(link).sort_values("rho_with_A_score")
link.to_csv(OUT / "niche_vs_A_score.csv", index=False, float_format="%.4f")
print(link.round(3).to_string())

# --------------------------------------------------- figures
fig, ax = plt.subplots(figsize=(11, 4.5))
im = ax.imshow(prof.values, aspect="auto", cmap="Blues")
ax.set_yticks(range(len(prof)), prof.index, fontsize=8)
ax.set_xticks(range(len(types)), types, rotation=75, ha="right", fontsize=7)
fig.colorbar(im, ax=ax, label="mean neighbourhood fraction")
ax.set_title(f"CosMx niches (k-means on {K}-NN composition)")
fig.tight_layout()
fig.savefig(OUT / "fig_niche_profiles.png", dpi=150)

top = assoc.reindex(assoc.rho_mes.abs().sort_values(ascending=False).index).niche[:4].tolist()
fig, axes = plt.subplots(1, len(top), figsize=(3.2 * len(top), 3.4), sharey=False)
for ax, n in zip(axes, top, strict=False):
    x = d.mes.fillna(-1)
    ax.scatter(x + np.random.default_rng(0).normal(0, 0.06, len(x)), d[n], s=12, color="#3b6ea8")
    ax.set_xticks([-1, 0, 1, 2, 3], ["HC", "0", "1", "2", "3"])
    ax.set_title(n, fontsize=8)
    ax.set_xlabel("MES")
axes[0].set_ylabel("niche fraction per FOV")
fig.tight_layout()
fig.savefig(OUT / "fig_niche_vs_mes.png", dpi=150)

fig, ax = plt.subplots(figsize=(7, 3.8))
for i, n in enumerate(top):
    for r, col, off in [("R", "#2a9d8f", -0.1), ("NR", "#e76f51", 0.1)]:
        v = delta.loc[delta.response == r, n]
        ax.scatter(np.full(len(v), i + off), v, color=col, label=r if i == 0 else None)
ax.axhline(0, color="grey", lw=0.8)
ax.set_xticks(range(len(top)), [t.split(":")[0] for t in top])
ax.set_ylabel("post - pre niche fraction")
ax.set_title("Paired patients (4 R, 3 NR): change after vedolizumab")
ax.legend()
fig.tight_layout()
fig.savefig(OUT / "fig_niche_change.png", dpi=150)

# one example FOV map per group (pre-R, post-R, post-NR, HC) for the README
ex = []
for tp, r in [("pre", "R"), ("post", "R"), ("post", "NR"), ("HC", "HC")]:
    cand = fm[(fm.timepoint == tp) & (fm.response == r)].sort_values("n_cells", ascending=False)
    ex.append(cand.index[0])
fig, axes = plt.subplots(1, 4, figsize=(16, 4.2))
cmap = plt.get_cmap("tab10")
order = sorted(cells.niche_name.unique())
for ax, f in zip(axes, ex, strict=False):
    q = cells[cells.fov.astype(str) == f]
    for i, n in enumerate(order):
        z = q[q.niche_name == n]
        ax.scatter(z.x, z.y, s=1.5, color=cmap(i), label=n)
    m = fm.loc[f]
    ax.set_title(f"FOV {f}: {m.patient} {m.timepoint} {m.response} MES={m.mes}", fontsize=9)
    ax.set_aspect("equal")
    ax.axis("off")
axes[-1].legend(markerscale=6, fontsize=7, loc="center left", bbox_to_anchor=(1, 0.5))
fig.tight_layout()
fig.savefig(OUT / "fig_niche_maps.png", dpi=130)
print("done")
