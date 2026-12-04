# Release coverage and open checks

This snapshot reorganizes the newest recovered code available through 3 December
2026. It is not a claim of end-to-end study reproduction.

| Area | Included | Still needed for a full reproduction |
|---|---|---|
| CGM preprocessing and reference | Batch IGLU metrics, fixed-reference QC and stored-coordinate export | Check the exact canonical fit and projection build against the approved reference model and author logs; original model, input manifest and cohort data are restricted. |
| Main and Supplementary figures | Available analysis drivers; current visibility/export code for Fig. 3D, 4A, 4C, 6D, S5A, S6A, S6C | Final assembled figure layouts, source artwork, final caption-to-file crosswalk, and any hand-edited panels require author confirmation. Fig. 6C is unchanged by the visibility update. |
| Tables 2 and 3 | Unchanged 1 December v2 code in `python/tables/` | Reads `OHA_Count` and displays `Medication_Count`; Table 2 retains the DM-only display for the medication-count row. Final manuscript equivalence is unverified. |
| Other tables | Available table code is indexed | Table-only author inputs and any source-needed or manually assembled tables are not validated. See the per-file inventory rather than assuming all table numbers are covered. |
| Response 4-6 and 4-9 | Current recovered fit/evaluation paths, and separate downstream projection and concordance work | No fresh study-data R refit was performed. Private inputs and original evaluation order are needed for exact replication. |
| Response 4-13B | Original CREDO-K clinical-change workflow recovered as private input preparation and a standalone five-model runner; archived aggregate check included | Exact coefficient/performance rerun requires original approved cohort files and CV seed. The model workflow was tested on synthetic data; it does not verify pre-diet CGM timing. |
| Response 3-5, 4-4 and 4-14 | Current S2A draw code and byte-matched Response 4-14 Shiny source | Confirm any remaining coauthor modules, live Shiny deployment equivalence, and redistribution rights before publication. |
| Environment | Minimum/test and broader Python dependencies, R package list, style/registry example | Exact original environment lockfiles and unsupported external-artwork/deployment components not provided. |

Keep participant-level inputs, per-person intermediate outputs, model objects,
app reference CSVs and internal paths out of a public repository or code upload.
