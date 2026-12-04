# Reviewer-response analyses

The response entry points are organized by comment number. Shared calculations
with Main/Supplementary figures and tables are linked here rather than copied.
The workbench adapters use configured, approved inputs; scripts with explicit
CLI arguments can be run without the workbench. Output paths in the examples
must point to authorized storage outside the repository.

| Comment | Current implementation or source location |
|---|---|
| 1-2–1-4 | Response01_* here; corresponding R plots in `R/` and numerical code in `engine/code/analyses/`. |
| 3-2, 3-4 | Response03_* here; 3-2 shares `python/main/Fig05_ABC_DEF_GHI_adjusted_comparisons.py`. |
| 3-5 | `Response03_05_metric_clustering.py`: reference dendrogram (Supplementary Fig. S2A) and domain membership CSV. |
| 3-7 | `longitudinal/run.py` for paired analysis; longitudinal maps, transitions and composition under `python/main/`. |
| 4-3 | Response04_03 adapter, TIR/ILR R scripts under `R/`, and longitudinal sensitivity code under `python/supplement/`. |
| 4-4 | `Response04_04_reference_redundancy.py`: REF rank, correlation, VIF diagnostic. CMC alternative panel is the separate `Response04_04_alternative_representative_metrics.py` workflow. |
| 4-6 | A: fit/evaluate below; B: refit/order/evaluate below. `python/supplement/Sup03_dimensions.py` draws S3 from the verified A metrics. |
| 4-7 | Response04_07 and comparison/null code in `engine/code/analyses/` and `R/`. |
| 4-9 | `Response04_09_fit_independent_CMC.R` and downstream projection/independent comparison in `engine/code/analyses/response_4_9.py`. |
| 4-10, 4-11 | Response04_* here; shared R, main and supplementary files. |
| 4-13A | CMC: Response04_13 adapter and `engine/code/cgm_revision/response413_scope.py`; seven representations, fivefold CV × 10. |
| 4-13B | CREDO-K: `Response04_13B_credo_clinical_response.py`; five representations plus training-fold mean, fourfold CV × 10. |
| 4-14 | `Response04_14_IGLU_metrics.R`, original Shiny projection app; see `reference/` for cohort batch metrics. |
| 6-3–6-6 | Response06_* here; shared R/Python results and manuscript adapters. |

### Explicit-path commands (run from archive root)

```sh
python python/reviewer/Response03_05_metric_clustering.py REF_METRICS.csv PRIVATE_OUT
python python/reviewer/Response04_04_reference_redundancy.py REF_METRICS.csv PRIVATE_OUT
Rscript python/reviewer/Response04_06A_fit.R STANDARDIZED_8_METRICS.csv CANONICAL_COORDINATES.csv PRIVATE_FITS
python python/reviewer/Response04_06A_evaluate.py ORIGINAL_ORDERED_EVAL.csv PRIVATE_FITS PRIVATE_METRICS.csv
Rscript python/reviewer/Response04_06B_refit.R CANONICAL_CDS.rds CANONICAL_2D.csv PRIVATE_OUT
Rscript python/reviewer/Response04_06B_order.R CANONICAL_2D.csv PRIVATE_OUT/models PRIVATE_OUT/final_orderings
python python/reviewer/Response04_06B_evaluate.py PRIVATE_OUT/final_orderings/DDRTree_1D_to_4D_canonical_7671.csv PRIVATE_OUT/tables
Rscript python/reviewer/Response04_09_fit_independent_CMC.R PREPARED_CMC_INPUT.csv PRIVATE_OUT
```

- **4-6A:** fitted 7,671; original common evaluation order and seed 20260910
  select the same 2,000 for all dimensions. Do not substitute coordinates
  prepared for 4-6B. Table S4 uses the held-out decoder, not an in-sample RMSE.
- **4-6B:** historical 7,676 fit, with canonical 2D reused and 7,671 common
  participants compared after ordering. Archived 2D-vs-1D/3D/4D Spearman
  0.821208/0.924477/0.915677. This is a distinct outcome, not an older 4-6A.
- **4-9:** CMC-only prepared columns `id, 70_to_180, TITR, above_180, hbgi,
  below_70, lbgi, cv_glu, mage`. Apply the original upstream transforms before
  input. The archived 832 profiles were traced; this package does not include
  the cohort or the model objects.
- **4-14:** byte-matched R source. For a local Shiny run, copy it as `app.R`
  into a private folder with approved `ref_umap.csv`. The live deployment
  was not reproduced or certified. Supports the original Libre and Korean CSV
  formats documented in the code.

### Response 4-13B: CREDO-K clinical change

Use the original approved `baseline_CGM_with_paired_OGTT_response.csv`
(one row per participant), in its original row order, and the original
notebook's `CONFIG.seed` (an integer). For exact reproduction use the
original numerical environment. If the archived joined file is unavailable,
first recreate it privately from the approved workbook and mapped CGM file:

```sh
python python/reviewer/Response04_13B_prepare_private_input.py --ogtt APPROVED_OGTT.xlsx --cgm APPROVED_MAPPED_VISITS.csv --output PRIVATE_BASELINE_AND_CHANGES.csv
```

The workbook uses sheets `baseline` (clinical Visit 1) and `12wk` (clinical
Visit 5, corresponding to CGM V3), with ordered glucose/insulin columns for
0, 30, 60, 90 and 120 minutes. The preparation step keeps CGM visit rank 1.
The CREDO-K analysis uses the signed, untransformed change V3 minus V1.
DI is IGI × Matsuda index, and HbA1c change is in percentage points.
The preparation script needs openpyxl (`requirements-source.txt`). Its output
contains participant-level data and must remain in approved private storage.

Run the model comparison from the archive root after replacing
`ORIGINAL_SEED` with the value of `CONFIG.seed`:

```sh
python python/reviewer/Response04_13B_credo_clinical_response.py \
  --input PRIVATE_BASELINE_AND_CHANGES.csv --output NEW_PRIVATE_OUTPUT_DIR \
  --seed ORIGINAL_SEED --reference python/reviewer/Response04_13B_archived_aggregate_rmse.csv
```

Use a new output directory; the runner does not overwrite an existing run.
The five ridge regressions and the training-fold mean benchmark use identical
splits and the same 24 participants. Scaling, PCA and state encoding are
fitted in training folds only. Results are mean ± SD across ten repeated
out-of-fold RMSE estimates, not confidence intervals. The optional reference
checks four-decimal agreement with 24 archived aggregate rows, including the
benchmark; the response table presents 20 non-benchmark rows. The runner
exports aggregate results only. The package includes no participant data.

These are **Visit 1 CGM profiles**; the runner does not verify whether every
reading used in a Visit 1 summary preceded initiation of the diet. This is a
separate exploratory analysis from the CMC 4-13A prediction comparison.

Repository origin for 3-5, 4-4 diagnostic and 4-14:
https://github.com/moontae26-boop/cgm-heterogeneity-analysis . The current
public tree was checked on 2 Dec. It exposes the R source; the two Python
entry points come from the verified earlier project snapshot. They were
retained as the only available ports of those two analyses.
