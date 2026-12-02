# Where does a UC severity score break? Bulk → single-cell → spatial transportability under vedolizumab

Portfolio project. I build a molecular score of endoscopic severity in ulcerative colitis (UC) from colonic
biopsies and test, as honestly as the public data allow, **where it stops working**: on another drug, on
single-cell pseudo-bulk, on a 1000-gene spatial panel, and against trivial baselines. Two secondary analyses
ask whether the pre-treatment biopsy predicts response to vedolizumab (B) and which spatial niches carry the
score (C).

Plan in Russian: [`docs/project_plan_ru.md`](docs/project_plan_ru.md) · results summary in Russian:
[`reports/summary_ru.md`](reports/summary_ru.md) · design decisions: [`docs/decisions/`](docs/decisions/)

## Data

| Dataset | Platform | Unit / N | Severity label | Design |
| --- | --- | --- | --- | --- |
| GSE73661 ([Arijs 2018, Gut](https://gut.bmj.com/content/67/1/43)) | Affymetrix HuGene 1.0 ST, bulk | 178 biopsies (166 UC + 12 controls); 41 vedolizumab, 23 infliximab, 3 placebo patients | Mayo endoscopic subscore (MES) 0/1/2/3 = 16/16/42/92 per biopsy | Longitudinal: W0, W4–12, W52 |
| GSE250487 ([Mennillo 2024, Nat Commun](https://www.nature.com/articles/s41467-024-45665-6)) | scRNA/CITE-seq | 21 biopsies, 12 people, 93,900 cells | HC / MES 0–1 / MES 2–3 per biopsy | Cross-sectional: HC, UC on 5-ASA, UC on vedolizumab |
| CosMx (same study, figshare) | Spatial, 1000-plex panel | 126,368 cells, 73 FOVs, 26 biopsies, 11 UC + 8 HC | MES 0–3 per FOV | Pre/post vedolizumab, paired in 7 patients (4 R, 3 NR) |

Data are not in Git. See [`docs/data.md`](docs/data.md) for files, checksums and how to place them.

## Main results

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
keeps the CosMx loss within the pre-registered 0.05 (ADR 0004). scRNA has only 4 severe biopsies, so its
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
tested, so the 0.80 needs replication (GSE206285 and GSE92415 are the next step). At W52 (19 patients)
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

## What I would conclude

* A bulk severity score for UC is easy to get to C-index ~0.8, and **so is S100A8**. The value of a
  multi-gene score is not discrimination on its own platform but robustness: it survives the loss of a
  cell type (scRNA) or of genes (CosMx) where single neutrophil genes do not.
* Train for the target platform: the panel-restricted score loses nothing on bulk and transfers.
* Severity scores partly encode "on treatment". Any use as a response biomarker must adjust for visit.
* Spatial data are useful for explaining the score (composition), not for validating it (11 patients).

## Repository layout

```
config/config.yaml           paths, seeds, CV and score settings, pre-specified baselines
src/ucscore/                 parsing, pseudo-bulk, scores (rank, k-TSP, elastic net), CV, metrics
workflow/Snakefile           end-to-end pipeline
workflow/scripts/            01 ingest bulk · 02 ingest scRNA/CosMx · 03 A bulk · 04 A transfer · 05 B · 06 C
tests/                       unit tests (scores, leakage, metrics) and metadata schema checks
results/{A,B,C}/             aggregated tables (CSV) and figures; no expression data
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

Runtime on 4 cores: about 6 minutes end to end (`snakemake -F`), mostly the repeated CV and the permutation test in B.

## Limitations

* One bulk training cohort; "drug shift" is within one lab and one array type. External validation on
  GSE206285 (ustekinumab, 77 MB series matrix) and GSE92415 (golimumab, 26 MB) is the planned next step.
* Processed GEO matrices are used (RMA, log2); CEL files are not re-processed (ADR 0005).
* scRNA: 9 UC biopsies, 4 severe, neutrophils lost. CosMx: 11 UC patients, one slide.
* CosMx responders and non-responders differ in prior anti-TNF exposure (6/6 NR vs 2/5 R, Mennillo
  Suppl. Table 1, transcribed in `docs/data.md`), so R vs NR contrasts in C are confounded.
* MES is a noisy label; histology (Geboes) and UCEIS are not available in the public metadata.
