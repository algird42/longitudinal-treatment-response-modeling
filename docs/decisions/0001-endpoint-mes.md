# ADR 0001: Primary label is the endoscopic Mayo subscore (MES 0-3) per biopsy

Status: accepted (2026-12-02)

## Context
GSE73661 carries a numeric MES for 166 of 178 biopsies, plus a visit-level responder label (R/NR) in the
sample title. CosMx carries MES per FOV; the GSE250487 scRNA object carries a binary severity
(`Severity_0_1` / `Severity_2_3`) per biopsy.

## Decision
Train and evaluate on MES as an ordinal label. R/NR is used only in the secondary analysis (variant B)
and for descriptive stratification.

## Consequences
* 166 labelled biopsies instead of ~40 patient-level outcomes.
* MES is skewed (MES 3: 92, MES 2: 42, MES 1: 16, MES 0: 16) and low MES occurs only after treatment, so
  "severity" and "post-treatment visit" are partly confounded. This is tested explicitly
  (`results/A/visit_confound.csv`).
* MES inter-observer agreement is moderate (kappa ~0.7 in the literature); metrics have a ceiling below 1.
