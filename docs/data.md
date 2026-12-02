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

## External validation cohorts (downloaded 2026-12-02)

| Accession | Drug | File | Size | Samples |
| --- | --- | --- | --- | --- |
| GSE206285 | ustekinumab (UNIFI) | `GSE206285_bulk/GSE206285_series_matrix.txt.gz` + `GSE206285_additional_sample_metadata.tsv.gz` | 77 MB | 568 (550 UC, 18 HC), W0 |
| GSE92415 | golimumab (PURSUIT) | `GSE92415_bulk/GSE92415_series_matrix.txt.gz` | 26 MB | 183 (162 UC from 97 patients, W0 and W6; 21 HC) |
| GPL13158 | platform annotation | `platforms/GPL13158.annot.gz` | 7.9 MB | SHA-256 d9eddd65…b0d0 |

Probes are collapsed to genes by maximum mean expression (21,117 genes). Neither cohort has a
per-sample endoscopic subscore: severity endpoints are total Mayo, histology neutrophil grades
(UNIFI), faecal calprotectin and CRP; response endpoints are W8 mucosal healing (UNIFI) and
W6 clinical response (PURSUIT). RAW CEL files (1.1 GB and 417 MB) were not downloaded.

## scRNA (GSE250487): severity label per sample

Yes: `obs['Endoscopic_Severity_V1']` is constant within each biopsy (`CoLabs_sample`). 21 biopsies from
12 people: 8 HC biopsies (HS1–HS4), 13 UC biopsies from 8 patients (HS5–HS8 on 5-ASA, HS9–HS12 on
vedolizumab; left and/or right colon). UC: 9 biopsies `Severity_0_1`, 4 `Severity_2_3`
(HS5-L, HS6-L, HS6-R, HS11-L). The label is binary only; numeric MES per patient is in Supplementary
Table 1 below.

## CosMx patient covariates (Mennillo 2024, Supplementary Table 1)

Transcribed from `Mennillo_2024_supplementary_information.pdf`. "VDZ (mo)" is the duration of
vedolizumab therapy. Patients in brackets are the same person as in the scRNA/CyTOF cohorts.

| Patient | Age (y) | Sex | Disease duration (y) | VDZ (mo) | Prior anti-TNF | Montreal | MES (table) | Responder | Biopsies on CosMx |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| HS32 | 20–29 | F | 2 | 4 | No | E2 | pre 2; post 0 | Yes | pre, post |
| HS34 (= HS27) | 30–39 | F | 1 | 6 | No | E1 | pre 2; post 0 | Yes | pre, post |
| HS36 | 40–49 | M | 3 | 2 | Yes | E2 | pre 3; post 0 | Yes | pre, post |
| HS38 (= HS9) | 50–59 | M | 25 | 7 | Yes | E3 | pre 2; post 0 | Yes | pre, post |
| HS44 | 30–39 | F | 2 | 2 | No | E1 | pre 1 | Yes | pre |
| HS45 | 40–49 | M | 14 | 19 | Yes | E2 | pre 1; post 3 | No | pre, post |
| HS46 | 40–49 | n/a | 21 | 2 | Yes | E2 | pre 3; post 3 | No | pre |
| HS47 | 30–39 | M | 11 | 5 | Yes | E2 | post 3 | No | post |
| HS48 | 70–79 | M | 8 | 6 | Yes | E3 | pre 2; post 2 | No | post |
| HS49 | 30–39 | F | 2 | 3 | Yes | E2 | pre 2; post 3 | No | pre, post |
| HS50 | 20–29 | M | 0 | 5 | Yes | E2 | pre 2; post 2 | No | pre, post |

Controls on CosMx: HS31, HS33, HS37 (= HS16, HS14, HS13 of the remission cohort), HS39–HS43; age/sex only.

Consequences for the analysis:
* **Prior anti-TNF exposure is confounded with response**: all 6 non-responders vs 2 of 5 responders
  (authors: p = 0.001). Any R vs NR contrast on CosMx (variant C) can equally reflect anti-TNF-refractory
  disease.
* Patient-level MES in the table can differ from FOV-level MES in the object (e.g. HS45 pre: table 1,
  FOVs labelled Mayo0; HS32 pre: table 2, FOVs Mayo1–2). FOV labels are what we use; the difference is
  itself evidence of within-biopsy heterogeneity and label noise.
* Age, sex, disease extent are available for adjustment but with 11 patients cannot be modelled; they
  are reported, not adjusted for.
