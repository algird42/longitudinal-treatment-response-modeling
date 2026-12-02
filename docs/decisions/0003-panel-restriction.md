# ADR 0003: Train a CosMx-panel version of every score on bulk before transfer

Status: accepted (2026-12-02)

The CosMx panel has 1000 genes, 932 of which are measured on the HuGene 1.0 ST array. A score trained on
the full transcriptome loses most of its genes on CosMx. We therefore train `*_panel` variants on bulk with
the gene universe restricted to the panel and report (a) the bulk CV cost of the restriction and
(b) the transfer cost on CosMx separately, so that "fewer genes" and "different platform" are not mixed up.
