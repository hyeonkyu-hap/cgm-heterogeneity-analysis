# Used by manuscript/response entries: TableS01
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: TableS01 | Eight selected raw CGM metrics in KP-CGM (mean ± SD)
# Response: No verified counterpart
# Shared execution group: TableS01 (same run may contain DIFFERENT panels)
# Input keys: kp
# Edit / trace: session.trace("TableS01")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
"""Table S1: eight selected RAW KP-CGM metrics, mean ± sample SD.
The existing filename is retained so previous notebook cells continue to work.
Table 1 and Table S1 share validated ID/column readers from the Table 1 script.
"""
import runpy
_helpers = runpy.run_path(str(PACKAGE_ROOT / 'python/tables/Table01_source_needed.py'))
display(_helpers['table_s1'](SESSION, OUTDIR))
