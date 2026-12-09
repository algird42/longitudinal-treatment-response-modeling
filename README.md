# Where does a UC severity score break?

**Bulk → single-cell → spatial transportability of a molecular severity score for ulcerative colitis, with external validation in two clinical trials**

![Python 3.11](https://img.shields.io/badge/python-3.11-3776AB?logo=python&logoColor=white)
![Snakemake](https://img.shields.io/badge/workflow-Snakemake-039475)
![Data: public GEO / figshare](https://img.shields.io/badge/data-public%20GEO%20%2F%20figshare-lightgrey)

Molecular scores of disease activity usually look excellent on the cohort they were trained on and quietly
fail elsewhere. This project builds a transcriptomic score of **endoscopic severity in ulcerative colitis (UC)**
from colonic biopsies and then asks, with criteria pre-specified in ADR 0004, **where it stops working**: on another drug,
on single-cell pseudo-bulk, on a 1000-gene spatial panel, on independent clinical trials, and against trivial
one-gene baselines. Two secondary analyses ask whether the pre-treatment biopsy predicts response to
vedolizumab and which spatial niches carry the score.

## At a glance

| | |
| --- | --- |
| **Question** | Does a biopsy-based UC severity score transfer across drugs, platforms and cohorts, and is it better than a single inflammatory gene? |
| **Training data** | GSE73661: 166 longitudinal UC biopsies from 67 patients (vedolizumab, infliximab, placebo), Mayo endoscopic subscore (MES 0–3) per biopsy |
| **Transfer targets** | scRNA-seq pseudo-bulk (GSE250487, 21 biopsies), CosMx 1000-plex spatial (73 FOVs, 26 biopsies), two independent trials: UNIFI / ustekinumab (GSE206285, n = 568) and PURSUIT / golimumab (GSE92415, n = 183) |
| **Models** | Rank-based gene-set score, k-TSP gene pairs, elastic net (all genes and spatial-panel genes), vs fixed baselines (S100A8, CXCL8, neutrophil marker set) |
| **Evaluation** | Patient-grouped repeated CV, gene selection inside folds, ordinal C-index, patient-cluster bootstrap CIs, mixed models for within-patient change, permutation tests, transfer criterion fixed in advance (ADR 0004) |
| **Stack** | Python (pandas, scikit-learn, statsmodels, scanpy, squidpy), Snakemake, pytest, ruff; one command reproduces all tables and figures |

## Key findings

1. **A learned score is not more accurate than one gene on its own platform.** On bulk arrays the learned
   scores reach an ordinal C-index of 0.76–0.83 against MES; S100A8 alone reaches 0.80.
2. **Its value is robustness.** When neutrophils are lost (scRNA) or marker genes are missing (CosMx panel),
   CXCL8 and the neutrophil marker set collapse to C-index 0.44–0.56, while a score trained on panel genes
   from the start keeps 0.83 on CosMx, within the 0.05 loss pre-specified in ADR 0004.
3. **Drug shift is not where it breaks.** Training on vedolizumab and testing on infliximab costs the rank
   score nothing (C-index 0.86).
4. **It follows the patient over time, but partly encodes treatment.** Change in score tracks change in MES
   within patients (Spearman up to 0.68), yet at the same MES post-treatment biopsies score lower, so part
   of the signal is "treated mucosa" rather than severity.
5. **It transfers to two independent trials without retraining** (C-index 0.63–0.73 against total Mayo,
   0.73–0.75 against epithelial neutrophil grade), and again does not beat S100A8.
6. **Baseline score predicts mucosal healing, but it is prognostic, not drug-specific.** In UNIFI the week-0
   score predicts week-8 healing as well under placebo (AUC 0.75) as under ustekinumab (0.72), and stays
   significant after adjusting for baseline Mayo, prior anti-TNF and calprotectin (OR 0.56 per SD, p = 0.002).
   It can flag inflammatory burden, not choose a drug.
7. **Spatial data explain the score rather than validate it.** On CosMx, 77% of the score variance is
   explained by six cell-type fractions, against 32% by MES.

![Transfer of the bulk-trained score to scRNA pseudo-bulk and CosMx FOVs](results/A/fig_transfer.png)

## Documentation

* Design decisions (ADRs): [`docs/decisions/`](docs/decisions/): endpoint, patient-grouped splits, panel
  restriction, transfer success criterion, stack
* Data sources, checksums and what was verified in each file: [`docs/data.md`](docs/data.md)
* Project plan and results summary (in Russian): [`docs/project_plan_ru.md`](docs/project_plan_ru.md),
  [`reports/summary_ru.md`](reports/summary_ru.md)

## Data

| Dataset | Platform | Unit / N | Severity label | Design |
| --- | --- | --- | --- | --- |
| GSE73661 ([Arijs 2018, Gut](https://gut.bmj.com/content/67/1/43)) | Affymetrix HuGene 1.0 ST, bulk | 178 biopsies (166 UC + 12 controls); 41 vedolizumab, 23 infliximab, 3 placebo patients | Mayo endoscopic subscore (MES) 0/1/2/3 = 16/16/42/92 per biopsy | Longitudinal: W0, W4–12, W52 |
| GSE250487 ([Mennillo 2024, Nat Commun](https://www.nature.com/articles/s41467-024-45665-6)) | scRNA/CITE-seq | 21 biopsies, 12 people, 93,900 cells | HC / MES 0–1 / MES 2–3 per biopsy | Cross-sectional: HC, UC on 5-ASA, UC on vedolizumab |
| CosMx (same study, figshare) | Spatial, 1000-plex panel | 126,368 cells, 73 FOVs, 26 biopsies, 11 UC + 8 HC | MES 0–3 per FOV | Pre/post vedolizumab, paired in 7 patients (4 R, 3 NR) |

Data are not in Git. See [`docs/data.md`](docs/data.md) for files, checksums and how to place them.

## Detailed results

All validation is grouped by patient; gene selection happens inside folds; 95% CIs resample patients.
Full tables are in `results/`.

### A. Severity score (primary)

**1. On bulk, learned scores are not better than one inflammatory gene.** Ordinal C-index vs MES,
repeated 5-fold patient-grouped CV (166 biopsies, 67 patients):

| Score | C-index (95% CI) | AUC MES ≥ 2 |
| --- | --- | --- |
| Elastic net, CosMx-panel genes | 0.825 (0.77–0.88) | 0.98 |
| Elastic net, all genes | 0.808 (0.75–0.86) | 0.97 |
| Rank score (50 up − 50 down genes) | 0.803 (0.74–0.86) | 0.97 |
| Neutrophil marker set (fixed, no training) | 0.798 (0.74–0.85) | 0.96 |
| S100A8 alone (fixed) | 0.795 (0.73–0.85) | 0.96 |
| CXCL8 alone (fixed) | 0.792 (0.74–0.84) | 0.96 |
| k-TSP, 7 gene pairs | 0.761 (0.69–0.83) | 0.95 |

![CV C-index](results/A/fig_cv_cindex.png)

**2. Drug shift is not where it breaks.** Training on the vedolizumab/placebo study and testing on the
infliximab cohort gives C-index 0.86 for the rank score (pooled CV on the same samples: 0.84). k-TSP loses 0.07 in that direction and elastic net
loses 0.07 in the reverse one; the rank score loses nothing either way (`results/A/drug_shift.csv`).

**3. The score follows the patient over time.** Within patients, change in score tracks change in MES
(Spearman of Δscore vs ΔMES: elastic net 0.68, k-TSP 0.55, rank score 0.42, neutrophil markers 0.23;
99 follow-up biopsies from 67 patients). Mixed models confirm a within-patient slope for every score.
At the same MES, post-treatment biopsies score lower than baseline biopsies (cluster-robust β = −0.2 to
−0.35 SD), so part of what the scores learn is "treated mucosa", not only endoscopic severity
(`visit_confound.csv`). Endoscopically healed biopsies (MES 0) still score above controls
(rank score AUC 0.81, p = 0.006), matching the incomplete molecular healing reported by Arijs et al.

![Longitudinal](results/A/fig_longitudinal.png)

**4. Platform transfer breaks the baselines, not the panel-aware scores.**

| Score | Bulk CV | scRNA pseudo-bulk (21 biopsies) | CosMx FOV pseudo-bulk (50 UC FOVs) |
| --- | --- | --- | --- |
| Elastic net, panel genes | 0.825 | – | **0.827** (0.68–0.92) |
| Rank score, panel genes | 0.805 | – | 0.765 (0.61–0.94) |
| Rank score, all genes | 0.803 | 0.743 (0.47–0.94) | 0.679 (18% of genes on panel) |
| Elastic net, all genes | 0.808 | 0.707 | 0.522 (10% of genes on panel) |
| S100A8 | 0.795 | 0.686 | 0.786 |
| CXCL8 | 0.792 | **0.443** | **0.540** |
| Neutrophil marker set | 0.798 | **0.543** | **0.561** (40% of markers on panel) |

Neutrophil-based baselines collapse on scRNA, where cryopreservation lost the granulocytes, and on CosMx,
where most markers are not on the panel. Training the score on panel genes from the start (ADR 0003)
keeps the CosMx loss within the 0.05 pre-specified in ADR 0004. scRNA has only 4 severe biopsies, so its
intervals are wide. In 7 paired CosMx patients the panel score moved in the same direction as MES in 6 of 7.

**5. What the score measures on CosMx.** 77% of the FOV-level score variance is explained by six cell-type
fractions (IgG plasma cells up, crypt-base epithelium down), against 32% explained by MES. The score is
largely a composition readout (`cosmx_score_vs_composition.csv`).

### B. Pre-treatment prediction of vedolizumab response (secondary)

40 vedolizumab patients with a W0 biopsy and a W6/W12 endoscopy (9 responders):

| Predictor at W0 | AUC (95% CI) |
| --- | --- |
| MES at W0 | 0.53 (0.34–0.73) |
| Severity score from A (out-of-fold) | 0.80 (0.63–0.94) |
| Neutrophil marker set | 0.80 (0.64–0.93) |
| Mennillo 2024 CosMx responder genes (REG1A, OLFM4, AGR2, SPINK1 vs MMP1, MMP2, THBS1) | 0.74 (0.54–0.90) |
| Data-driven L2 logistic, 50 genes, nested LOO | 0.50 (0.28–0.71), permutation p = 0.38 |

Molecular inflammation at baseline separates responders better than endoscopic MES, but a
transcriptome-wide model learns nothing reliable from 40 patients. Four pre-specified predictors were
tested, so the 0.80 needed replication (done below on GSE206285 and GSE92415). At W52 (19 patients)
nothing is distinguishable from chance. Mennillo et al. ran GSEA on this cohort, so their signature is not
an independent test here.

![B](results/B/fig_baseline_auc.png)

### C. Spatial niches in CosMx (interpretation)

Eight niches from 15-nearest-neighbour composition (median radius 23 µm). With increasing MES the
crypt-base and colonocyte niches shrink (patient-bootstrap ρ −0.40 and −0.54) and an MHC-II-high crypt
epithelium niche appears (ρ 0.53; absent in controls and MES 0), in line with the MHC-II-high epithelium
described by Mennillo et al. The A score is highest in FOVs that lost epithelial niches (ρ −0.64).
Healthy-control FOVs differ from all UC FOVs, including MES 0, in their basic epithelial niches, which
suggests a sampling or archive effect; HC vs UC contrasts on CosMx are not interpreted.

![Niche maps](results/C/fig_niche_maps.png)

### External validation on two independent trials (GSE206285, GSE92415)

All models were frozen on GSE73661 and applied unchanged (same GPL13158 HG-U133 Plus PM platform family
for both cohorts; 95% of the rank-score genes present). Neither cohort publishes the endoscopic subscore
per sample, so the endpoints are total Mayo (which includes clinical subscores), histology neutrophil
grades, faecal calprotectin, CRP and clinical response. Patient-cluster bootstrap 95% CIs.

| Cohort / endpoint | Rank score | Panel-restricted score | S100A8 | Neutrophil set |
| --- | --- | --- | --- | --- |
| UNIFI (GSE206285), total Mayo, C-index, n = 550 | 0.63 (0.60–0.66) | 0.63 | 0.64 | 0.63 |
| UNIFI, epithelial neutrophils (0–3), C-index, n = 493 | 0.73 (0.70–0.77) | 0.74 | 0.74 | 0.75 |
| UNIFI, UC vs healthy, AUC | 0.99 | 0.99 | 0.99 | 0.97 |
| PURSUIT (GSE92415), total Mayo W0+W6, C-index, n = 162 | 0.73 (0.68–0.77) | 0.72 | 0.72 | 0.72 |
| PURSUIT, Δscore vs ΔMayo W0→W6, Spearman, n = 65 | 0.27 (0.01–0.51) | 0.28 | 0.33 | 0.20 |

The score transfers to new trials, new drugs and new labs without retraining, and it again does not beat
S100A8 or a fixed neutrophil marker set. It tracks epithelial (not lamina propria) neutrophil infiltration.

**Replication of B (W0 → response).** In UNIFI the W0 score predicts week-8 mucosal healing equally well in
the ustekinumab arm (AUC 0.72, 0.65–0.79, 56/358 healed) and in the **placebo** arm (0.75, 0.64–0.84,
27/184). Baseline total Mayo gives 0.67–0.68. In a logistic model on the ustekinumab arm the score stays
significant after adjusting for baseline Mayo, prior anti-TNF exposure and log calprotectin
(OR 0.56 per SD, 0.38–0.81, p = 0.002). In PURSUIT the golimumab arm gives 0.65 (0.49–0.79, 32/59) and
placebo 0.56 (n = 28). So the B result replicates in direction and size, but **it is prognostic, not
drug-specific**: lower molecular inflammation at baseline means a better chance of healing on any arm,
including placebo. It cannot be used to choose between drugs.

![External](results/external/fig_external.png)

## Repository layout

```
config/config.yaml           paths, seeds, CV and score settings, pre-specified baselines
src/ucscore/                 parsing, pseudo-bulk, scores (rank, k-TSP, elastic net), CV, metrics
workflow/Snakefile           end-to-end pipeline
workflow/fetch_bulk_data.sh  download + checksum GSE73661 (enough for the data-dependent tests)
workflow/scripts/            01 ingest bulk · 02 ingest scRNA/CosMx · 03 A bulk · 04 A transfer · 05 B · 06 C · 07 external
tests/                       unit tests (scores, leakage, metrics) and metadata schema checks
results/{A,B,C,external}/    aggregated tables (CSV) and figures; no expression data
docs/decisions/              ADRs: endpoint, patient splits, panel restriction, transfer criterion, stack
docs/                        data description, project plan (RU)
reports/                     results summary (RU)
```

## Reproduce

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev,spatial]"
# place data as described in docs/data.md, then
snakemake -s workflow/Snakefile -c 4
pytest
```

A plain `snakemake` run rebuilds any missing derived file (each rule declares all of its inputs, outputs,
script, `ucscore` modules and config).

**Data-dependent tests from a clean clone.** Without data, `pytest` gives `6 passed, 2 skipped`: the two
schema checks in `tests/test_bulk_metadata.py` need the harmonised GSE73661 sample table. To run them
(about 95 MB download, no scRNA/CosMx needed):

```bash
bash workflow/fetch_bulk_data.sh                    # GSE73661 from GEO
snakemake -s workflow/Snakefile -c 1 bulk_data      # data/derived/bulk_{expr,samples}.parquet
pytest                                              # expected: 8 passed
```

Runtime on 4 cores: about 15 minutes end to end (`snakemake -F`), mostly the repeated CV and the permutation test in B.

## Limitations

* One bulk training cohort. External cohorts have no per-sample endoscopic subscore, so external
  severity validation uses total Mayo and histology, which caps the attainable C-index.
* All three bulk cohorts are Affymetrix; transfer to RNA-seq bulk is untested.
* Processed GEO matrices are used (RMA, log2); CEL files are not re-processed (ADR 0005).
* scRNA: 21 biopsies from 12 people; 13 UC biopsies from 8 patients (9 `Severity_0_1`, 4 `Severity_2_3`)
  plus 8 control biopsies; neutrophils lost. CosMx: 11 UC patients, one slide.
* CosMx responders and non-responders differ in prior anti-TNF exposure (6/6 NR vs 2/5 R, Mennillo
  Suppl. Table 1, transcribed in `docs/data.md`), so R vs NR contrasts in C are confounded.
* MES is a noisy label; histology (Geboes) and UCEIS are not available in the public metadata.
