# CGM heterogeneity analysis

**Source snapshot: 3 December 2026, with the archived CREDO-K 4-13B workflow added on 4 December 2026.** See [coverage](COVERAGE.md) and
[validation](VALIDATION.txt) before interpreting the scope of this package.
This reviewer archive includes the recovered 4-13B workflow; availability in a public snapshot depends on the version released. It does not include
participant data, fitted participant-level reference objects, app data or
deployment credentials.

## Package layout

| Location | Purpose |
|---|---|
| `reference/` | Batch IGLU metric calculation and fixed-reference input preparation/QC. |
| `clinical/` | Clinical preprocessing/model utilities. |
| `longitudinal/` | Paired V1–V3 analysis and remission sensitivity. |
| `python/main/`, `python/supplement/`, `python/tables/` | Main figures, supplementary panels, and tables, respectively. |
| [`python/reviewer/`](python/reviewer/README.md) | Response entry points, including R and Python, with no separate provenance grouping. |
| `python/common/`, `R/`, `engine/` | Shared plotting, reference, statistical, and cohort analysis implementations. |
| `config/`, `tests/`, `requirements*.txt` | Example settings, checks and dependencies. |

## Synthetic verification

Create and activate a virtual environment (Python 3.9 or later is the source
target; the validation report records the actual test version), then:

```sh
python -m pip install -r requirements.txt
python tests/smoke_test.py
python tests/test_visibility.py
python tests/test_metric_clustering.py
```

`requirements-source.txt` lists the broader Python analysis dependencies;
`requirements-R.txt` lists the recovered R package requirements. These files
are not a lock to the original numerical environment.

## Selected entry points

```sh
Rscript reference/compute_iglu_metrics.R APPROVED_PREPROCESSED_CGM.csv PRIVATE_OUTPUT/metrics.csv
python python/main/redraw_current_maps.py --ref APPROVED_REF.csv --cmc APPROVED_MAPPED_CMC.csv --out PRIVATE_OUTPUT
python longitudinal/run.py VISITS.csv LABELS.csv PRIVATE_OUTPUT --definition primary --check-study-counts
```

The map export writes one PDF and one 600 dpi TIFF per panel, does not fit a
model and leaves Fig. 6C unchanged. For the paired sensitivity run, use
`--definition hba1c` with the approved independent label column. Run Response
entry points as described in [their index](python/reviewer/README.md), including the separate CREDO-K 4-13B runner and its private input requirements.

The workbench uses `config/artifacts.json` and `config/plot_style.json`.
Copy `config/project.example.json` to a private local project configuration
and fill in paths to approved data and saved outputs. Do not check the local
file into Git. Some workbench sources are for inspection and require original
inputs or extensions. Historical artifact keys are not necessarily the final
published panel numbers; see [source inventory](SOURCE_INDEX.tsv).

Redistribution and licensing approval should be confirmed before a public
upload. Access to restricted inputs is governed by the manuscript Data
Availability statement and institutional approvals.

### Tables 2 and 3

The unchanged 1 December v2 source is under `python/tables/`. It reads
`OHA_Count` and displays `Medication_Count`; final manuscript values were not verified.
