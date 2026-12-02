"""Generic GEO series-matrix parsing for Affymetrix 3' arrays (e.g. GPL13158) and probe -> gene collapsing."""
from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd


def _split(line: str) -> list[str]:
    return [x.strip().strip('"') for x in line.rstrip("\n").split("\t")]


def read_series_matrix_generic(path: str | Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (probes x GSM expression, GSM x fields metadata).

    Characteristics rows in GEO are not aligned by key across samples (controls often have fewer
    fields), so every cell is parsed as 'key: value' and assigned to its own key.
    """
    meta: dict[str, dict[str, str]] = {}
    gsm: list[str] = []
    titles: list[str] = []
    char_rows: list[list[str]] = []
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
            elif line.startswith("!Sample_geo_accession"):
                gsm = _split(line)[1:]
            elif line.startswith("!Sample_title"):
                titles = _split(line)[1:]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_rows.append(_split(line)[1:])
    for g in gsm:
        meta[g] = {}
    for row in char_rows:
        for g, cell in zip(gsm, row, strict=True):
            if ": " in cell:
                k, v = cell.split(": ", 1)
                meta[g][k.strip()] = v.strip()
    m = pd.DataFrame.from_dict(meta, orient="index")
    m.insert(0, "title", titles)
    header, body = rows[0], rows[1:]
    expr = pd.DataFrame(body, columns=header).set_index("ID_REF")
    expr = expr.apply(pd.to_numeric, errors="coerce")
    return expr, m


def read_gpl_annot_symbols(path: str | Path) -> pd.Series:
    """Probe -> single gene symbol from a GEO .annot.gz or family.soft.gz platform file."""
    out: dict[str, str] = {}
    cols: list[str] | None = None
    in_table = False
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_table = True
                cols = None
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            f = line.rstrip("\n").split("\t")
            if cols is None:
                cols = f
                i_id = cols.index("ID")
                i_sym = cols.index("Gene symbol") if "Gene symbol" in cols else cols.index("Gene Symbol")
                continue
            if len(f) <= i_sym:
                continue
            s = f[i_sym].strip()
            if s and "///" not in s:
                out[f[i_id]] = s
    return pd.Series(out, name="symbol")


def collapse_max_mean(expr: pd.DataFrame, symbols: pd.Series) -> pd.DataFrame:
    e = expr.loc[expr.index.intersection(symbols.index)].copy()
    e["symbol"] = symbols.loc[e.index].values
    e["_m"] = e.drop(columns="symbol").mean(axis=1)
    e = e.sort_values("_m", ascending=False).drop_duplicates("symbol")
    return e.set_index("symbol").drop(columns="_m").astype(np.float32)
