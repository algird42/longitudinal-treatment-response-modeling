# Data

Nothing in `data/` is tracked. The pipeline expects:

| Path (repo-relative) | File | Source | SHA-256 |
| --- | --- | --- | --- |
| `data/raw/GSE73661_bulk/GSE73661_series_matrix.txt.gz` | GEO series matrix (RMA log2), 32 MB | [GEO GSE73661](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73661) | see `checksums_sha256.csv` in the data folder |
| `data/raw/GSE73661_bulk/GSE73661_family.soft.gz` | SOFT with GPL6244 annotation, 62 MB | same | |
| `data/big/scrna.h5ad` | `GSE250487_biopsy_RNA.h5ad.gz`, gunzipped (2.1 GB; 607 MB gz) | [GEO GSE250487](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250487) | gz: `3643266b…08f3` |
| `data/big/cosmx.h5ad` | `23_8_6_CosMx_longitudinal.h5ad`, 1.1 GB | [figshare 23896959](https://figshare.com/articles/dataset/biopsy_spatial_CosMx_longitudinal_h5ad/23896959) | `fda774e7…cc6e` |

## What was verified in the files (2026-12-02)

* GSE73661: 178 samples; `mayo endoscopic subscore` present for 166 UC biopsies (MES 0/1/2/3 = 16/16/42/92),
  12 controls. Visit-level R/NR in the sample title. Subject numbers repeat across the GEMINI and infliximab
  studies, so patient keys carry a study prefix.
* GSE250487 scRNA: 93,900 cells × 28,638 genes, raw counts in `layers['counts']`. 21 biopsies
  (`CoLabs_sample`) from 12 people (`patient_short`), left and right colon. Severity per biopsy in
  `Endoscopic_Severity_V1`: HC 8, Severity_0_1 9, Severity_2_3 4. Conditions: HC, UCNB (5-ASA), UCV
  (vedolizumab). No granulocyte cluster (lost on cryopreservation, as stated by the authors).
* CosMx: 126,368 cells × 1000 genes, raw counts in `layers['raw_counts']`, 73 FOVs, cell types in
  `Fine_annotation_3` (29 labels, ~20% "unassigned"), MES per FOV in `Endoscopic_severity`.
  932 of the 1000 panel genes are measured on GPL6244.

## Optional external cohorts (not yet downloaded)

| Accession | Drug | Series matrix | RAW (CEL) |
| --- | --- | --- | --- |
| GSE206285 | ustekinumab (UNIFI) | 77 MB | 1.1 GB |
| GSE92415 | golimumab (PURSUIT) | 26 MB | 417 MB |
