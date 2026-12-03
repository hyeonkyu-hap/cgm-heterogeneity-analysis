# Reference preparation

`reference_qc.py` applies the recorded exclusion manifest to an already
fitted reference, preserving IDs, coordinates, states and pseudotime. It
does not fit a new reference. See `--help` for its input files. The approved
reference, per-participant exclusion manifest and saved model are controlled
inputs and are not included.

## Batch IGLU metrics

```sh
Rscript reference/compute_iglu_metrics.R APPROVED_PREPROCESSED_CGM.csv PRIVATE_OUTPUT/metrics.csv [TIMEZONE]
```

Input columns: `id`, `time` (`MM/DD/YYYY HH:MM`), and `gl` (mg/dL).
Omitting the optional timezone retains the original system-local parsing
behavior. Set it to the source timezone for a reproducible, cross-machine run.
The original fewer-than-20-readings rule, individual metric calculations,
and output names are retained (including `a70_to_180`, the raw TIR percentage).
This script does not apply downstream reference transformations or refit DDRTree.
The output contains participant-level values; keep it out of the repository.
The separate research-use Shiny workflow is in
`python/reviewer/Response04_14_IGLU_metrics.R`.
Original stored-reference export and reference-related response fits are in `R/`.
Main figure drivers that use the fixed reference are in `python/main/`.
