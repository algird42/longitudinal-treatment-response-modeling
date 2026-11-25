# Longitudinal treatment-response modeling

Portfolio project: modeling how patients' molecular and clinical measurements change over time in response to treatment.

## Goals

- Assemble longitudinal (repeated-measures) datasets with pre- and post-treatment samples
- Model individual treatment-response trajectories (mixed-effects and time-series approaches)
- Identify baseline features that predict response

## Repository layout

```
data/        # local data, not tracked in git (see .gitignore)
notebooks/   # exploratory analysis
src/         # reusable code
results/     # figures and tables
```

## Data

Raw and processed data stay out of this repository. Put them in `data/` locally; the folder is ignored by git.

## Setup

```bash
python -m venv .venv
source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```
