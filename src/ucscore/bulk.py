"""Parse GSE73661 (Affymetrix HuGene 1.0 ST, GPL6244) into a gene x sample matrix and a tidy sample table."""
from __future__ import annotations

import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd


def _split(line: str) -> list[str]:
    return [x.strip().strip('"') for x in line.rstrip("\n").split("\t")]


def read_series_matrix(path: str | Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (expression probes x GSM, raw sample characteristics)."""
    meta: dict[str, list[str]] = {}
    rows: list[list[str]] = []
    in_table = False
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                rows.append(_split(line))
                continue
            if line.startswith("!Sample_title"):
                meta["title"] = _split(line)[1:]
            elif line.startswith("!Sample_geo_accession"):
                meta["gsm"] = _split(line)[1:]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = _split(line)[1:]
                key = vals[0].split(":")[0].strip()
                meta[key] = [v.split(": ", 1)[-1] for v in vals]
    header, body = rows[0], rows[1:]
    expr = pd.DataFrame(body, columns=header).set_index("ID_REF").astype(float)
    return expr, pd.DataFrame(meta)


def read_platform_symbols(soft_path: str | Path) -> pd.Series:
    """Map GPL6244 transcript-cluster IDs to one HGNC symbol (first gene_assignment entry, 'main' probes)."""
    out: dict[str, str] = {}
    in_table = False
    cols: list[str] = []
    with gzip.open(soft_path, "rt") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_table = True
                cols = []
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            f = line.rstrip("\n").split("\t")
            if not cols:
                cols = f
                i_id, i_ga, i_cat = cols.index("ID"), cols.index("gene_assignment"), cols.index("category")
                continue
            if f[i_cat] != "main" or f[i_ga] in ("---", ""):
                continue
            parts = f[i_ga].split(" // ")
            if len(parts) > 1 and parts[1] != "---":
                out[f[i_id]] = parts[1].strip()
    return pd.Series(out, name="symbol")


def collapse_to_genes(expr: pd.DataFrame, symbols: pd.Series) -> pd.DataFrame:
    """Keep the probe with the highest mean expression per gene symbol."""
    e = expr.loc[expr.index.intersection(symbols.index)].copy()
    e["symbol"] = symbols.loc[e.index].values
    e["mean"] = e.drop(columns="symbol").mean(axis=1)
    e = e.sort_values("mean", ascending=False).drop_duplicates("symbol")
    return e.set_index("symbol").drop(columns="mean")


_RESP = re.compile(r"UC (R|NR) ")


def tidy_samples(raw: pd.DataFrame) -> pd.DataFrame:
    """One row per GSM with cohort, patient key, visit, MES and visit-level response label."""
    d = pd.DataFrame({"gsm": raw["gsm"], "title": raw["title"]})
    d["regimen"] = raw["induction therapy_maintenance therapy"].values
    d["week_raw"] = raw["week (w)"].values
    d["mes"] = pd.to_numeric(raw["mayo endoscopic subscore"], errors="coerce")
    d["subject_number"] = raw["study individual number"].astype(str).values
    d["cohort"] = np.select(
        [d.regimen.eq("CO"), d.regimen.eq("IFX"), d.regimen.str.startswith("plac")],
        ["control", "IFX", "placebo"],
        default="VDZ",
    )
    # subject numbers are re-used across studies -> patient key includes the cohort family
    fam = np.where(d.cohort.eq("IFX"), "IFX", np.where(d.cohort.eq("control"), "CO", "GEMINI"))
    d["patient"] = [f"{f}_{s}" for f, s in zip(fam, d.subject_number, strict=False)]
    wk = d.week_raw.replace({"W4_W6": "W6", "CO": np.nan}).str.replace("W", "", regex=False)
    d["week"] = pd.to_numeric(wk, errors="coerce")
    d["visit"] = np.select(
        [d.cohort.eq("control"), d.week.eq(0), d.week.le(18), d.week.gt(18)],
        ["control", "baseline", "early", "late"],
        default="NA",
    )
    m = d.title.str.extract(_RESP)[0]
    d["visit_response"] = m  # R / NR at this post-baseline visit, NaN otherwise
    d["early_stop"] = d.title.str.contains("other", case=False)
    return d
