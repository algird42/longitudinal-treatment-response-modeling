"""Pseudo-bulk scRNA (per biopsy sample) and CosMx (per FOV), plus cell tables for CosMx niches."""
import anndata as ad
import pandas as pd

from ucscore.config import load_config, rpath
from ucscore.pseudobulk import aggregate_counts

cfg = load_config()
out = rpath(cfg["data"]["derived"])

# ---- scRNA (GSE250487): counts layer, one pseudo-bulk per biopsy sample ----
a = ad.read_h5ad(rpath(cfg["data"]["scrna_h5ad"]))
o = a.obs
pb = aggregate_counts(a.layers["counts"], o["CoLabs_sample"].astype(str), a.var_names)
pb.to_parquet(out / "scrna_pb_counts.parquet")
meta = (
    o.groupby("CoLabs_sample", observed=True)
    .agg(patient=("patient_short", "first"), condition=("condition", "first"),
         severity=("Endoscopic_Severity_V1", "first"), side=("colon_biopsy", "first"),
         n_cells=("condition", "size"))
)
assert (o.groupby("CoLabs_sample", observed=True)["Endoscopic_Severity_V1"].nunique() == 1).all()
meta.to_parquet(out / "scrna_pb_samples.parquet")
comp = pd.crosstab(o["CoLabs_sample"].astype(str), o["coarse_annotations_MK"].astype(str), normalize="index")
comp.to_parquet(out / "scrna_composition.parquet")
# cell-type-resolved pseudo-bulk (sample x coarse type) for interpretation of score genes
key = o["CoLabs_sample"].astype(str) + "|" + o["coarse_annotations_MK"].astype(str)
pb_ct = aggregate_counts(a.layers["counts"], key, a.var_names)
pb_ct.to_parquet(out / "scrna_pb_celltype_counts.parquet")
print("scRNA pseudo-bulk:", pb.shape, "\n", meta.groupby(["condition", "severity"]).size())
del a

# ---- CosMx: raw counts, one pseudo-bulk per FOV ----
c = ad.read_h5ad(rpath(cfg["data"]["cosmx_h5ad"]))
co = c.obs
fov = co["fov"].astype(str)
pbf = aggregate_counts(c.layers["raw_counts"], fov, c.var_names)
pbf.to_parquet(out / "cosmx_pb_counts.parquet")
fmeta = co.groupby(fov, observed=True).agg(
    hs=("HS", "first"), biopsy=("HS_combinebiopsy", "first"), condition=("Condition", "first"),
    severity=("Endoscopic_severity", "first"), n_cells=("Condition", "size"))
fmeta.index.name = "fov"
fmeta["patient"] = fmeta["biopsy"].astype(str).str.extract(r"(HS\d+)")[0]
fmeta["mes"] = pd.to_numeric(fmeta["severity"].astype(str).str.replace("Mayo", ""), errors="coerce")
fmeta["timepoint"] = fmeta["condition"].astype(str).map(
    lambda s: "HC" if s == "HC" else ("pre" if s.startswith("PRE") else "post"))
fmeta["response"] = fmeta["condition"].astype(str).map(
    lambda s: "HC" if s == "HC" else ("NR" if "Non-responder" in s else "R"))
fmeta["location"] = fmeta["hs"].astype(str).str.extract(r"_(LC|RC|RS|AC|TC|C|R|sigm)_")[0]
fmeta.to_parquet(out / "cosmx_fov.parquet")
cells = pd.DataFrame({
    "fov": fov.values, "cell_type": co["Fine_annotation_3"].astype(str).values,
    "x": co["CenterX_global_px"].astype(float).values, "y": co["CenterY_global_px"].astype(float).values,
}, index=co.index)
cells.to_parquet(out / "cosmx_cells.parquet")
key = fov + "|" + co["Fine_annotation_3"].astype(str)
aggregate_counts(c.layers["raw_counts"], key, c.var_names).to_parquet(out / "cosmx_pb_celltype_counts.parquet")
print("CosMx pseudo-bulk:", pbf.shape, "\n", fmeta.groupby(["condition", "severity"], observed=True).size())
