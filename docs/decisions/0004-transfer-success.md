# ADR 0004: What counts as successful transfer

Status: accepted (2026-12-02), fixed before the transfer results were computed

A score transfers to a new cohort/platform if
1. the ordinal C-index on the target drops by no more than 0.05 relative to its bulk cross-validated
   C-index, and
2. its C-index on the target is not lower than the best pre-specified baseline (single genes
   S100A8, CXCL8, LCN2, CHI3L1; neutrophil marker set).

With 11 UC patients on CosMx and 9 on scRNA, confidence intervals are wide; a transfer can be
"not refuted" rather than "demonstrated". Reports say which.
