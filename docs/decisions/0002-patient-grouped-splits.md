# ADR 0002: All validation is grouped by patient

Status: accepted (2026-12-02)

Repeated visits of one patient are strongly correlated. Every split (outer CV, inner elastic-net CV,
bootstrap) resamples whole patients. Gene selection is repeated inside each training fold.
`tests/test_scores.py::test_oof_has_no_patient_leakage_and_learns` and an assertion in
`ucscore.cv` guard this. Patient keys include the study family (`GEMINI_`, `IFX_`, `CO_`) because subject
numbers are reused across studies in GEO.
