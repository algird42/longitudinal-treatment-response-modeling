"""Schema checks on the harmonised sample table. Skipped when the data are not present locally."""
from pathlib import Path

import pandas as pd
import pytest

P = Path(__file__).resolve().parents[1] / "data" / "derived" / "bulk_samples.parquet"
pytestmark = pytest.mark.skipif(not P.exists(), reason="derived data not present")


def test_counts_and_labels():
    s = pd.read_parquet(P)
    assert len(s) == 178
    assert s.mes.notna().sum() == 166
    assert set(s.mes.dropna().unique()) <= {0, 1, 2, 3}
    assert (s.cohort == "control").sum() == 12
    assert s.mes[s.cohort == "control"].isna().all()


def test_patient_keys_do_not_mix_studies():
    s = pd.read_parquet(P)
    assert s.groupby("patient").cohort.nunique().max() <= 2  # GEMINI patients: VDZ and placebo arms only
    assert not s[s.cohort == "IFX"].patient.str.startswith("GEMINI").any()
