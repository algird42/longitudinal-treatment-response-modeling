"""Ingest GSE73661: gene-level log2 RMA matrix + tidy sample table."""
from ucscore.bulk import collapse_to_genes, read_platform_symbols, read_series_matrix, tidy_samples
from ucscore.config import load_config, rpath

cfg = load_config()
out = rpath(cfg["data"]["derived"])
out.mkdir(parents=True, exist_ok=True)

expr, raw = read_series_matrix(rpath(cfg["data"]["bulk_series_matrix"]))
sym = read_platform_symbols(rpath(cfg["data"]["bulk_soft"]))
genes = collapse_to_genes(expr, sym)
samples = tidy_samples(raw)
assert list(genes.columns) == list(samples.gsm)
genes.to_parquet(out / "bulk_expr.parquet")
samples.to_parquet(out / "bulk_samples.parquet")
print(f"bulk: {genes.shape[0]} genes x {genes.shape[1]} samples")
