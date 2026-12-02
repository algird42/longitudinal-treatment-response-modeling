from __future__ import annotations

from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]


def load_config(path: str | Path | None = None) -> dict:
    p = Path(path) if path else ROOT / "config" / "config.yaml"
    with open(p) as fh:
        cfg = yaml.safe_load(fh)
    return cfg


def rpath(rel: str) -> Path:
    """Resolve a repo-relative path."""
    return ROOT / rel
