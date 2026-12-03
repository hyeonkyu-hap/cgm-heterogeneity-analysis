# Used by manuscript/response entries: Sup03, TableS03
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: TableS03 | Preservation of the original eight-dimensional CGM feature structure across DDRTree dimensionalities
# Response: 4-6A
# Shared execution group: Sup03 (same run may contain DIFFERENT panels)
# Input keys: 
# Edit / trace: session.trace("TableS03")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
"""Table S3: Response Table 4-6, shared exact results with Supplementary Fig. S3."""
import runpy
_functions = runpy.run_path(str(PACKAGE_ROOT / 'python/supplement/Sup03_dimensions.py'))
display(_functions['run_dimension_table'](SESSION, OUTDIR))
