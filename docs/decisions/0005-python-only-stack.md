# ADR 0005: Python-only implementation for the first iteration

Status: accepted (2026-12-02)

The initial plan used R (`renv`) for array processing and Quarto for reports. The compute environment
used for the first iteration had no access to CRAN/Bioconductor or NCBI. We implemented everything in
Python (pandas, scikit-learn, statsmodels, scanpy) with a Snakemake workflow and Markdown reports.
The processed GEO series matrix (RMA, log2) is used instead of re-processing CEL files.

Revisit when external cohorts (GSE206285, GSE92415) are added: raw CEL re-processing with
`oligo`/`affy` in R would allow a uniform normalisation across arrays.
