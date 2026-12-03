# Used by manuscript/response entries: TableS04
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: TableS04 | Preservation of the original eight-dimensional CGM structure across alternative low-dimensional representations
# Response: 4-7 table
# Shared execution group: TableS04 (same run may contain DIFFERENT panels)
# Input keys: 
# Edit / trace: session.trace("TableS04")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
"""Table S4 = Response Table 4-7 (five alternative 2D representations).

This entry point does not run GMM, non-tree null simulations or R.
The complete Response 4-7 remains available from its original reviewer entry.
Prefer exact saved numerical results. If unavailable, rerun only original
source blocks 381, 382, 384 and 385 using the same original preprocessing.
"""
from pathlib import Path
import runpy
import re
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.spatial.distance import pdist
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.manifold import Isomap, trustworthiness
from sklearn.neighbors import NearestNeighbors, KNeighborsRegressor
from sklearn.model_selection import KFold

helpers = runpy.run_path(str(PACKAGE_ROOT/'python/supplement/Sup03_dimensions.py'))
try:
    saved_path = SESSION.path('embedding_statistics')
except FileNotFoundError:
    saved_path = None

if saved_path is not None:
    embedding_metrics = pd.read_csv(saved_path)
    info = {'mode':'saved_exact_results', 'sources':helpers['provenance']([saved_path]),
            'seed':20260909, 'scope':'Response Table 4-7 only'}
else:
    try:
        analysis_common, X_common, info = helpers['original_common_inputs'](SESSION, OUTDIR)
    except FileNotFoundError as e:
        raise FileNotFoundError(
            'Table S4 code is present. Supply inputs.embedding_statistics '
            '(embedding_quality_metrics_common_7671.csv), or the original '
            'structural_raw, structural_coordinates and structural_labels. '+str(e)
        ) from e
    import umap  # Only required when embeddings are actually recomputed.
    RANDOM_STATE = 20260909
    Y_ddrtree = analysis_common[['DDR_dim1','DDR_dim2']].to_numpy(float)
    TABLEDIR = Path(OUTDIR)
    source = PACKAGE_ROOT/'engine/code/analyses/response_4_7.py'
    original = source.read_text()
    split = re.split(r'^# %% SOURCE_BLOCK (\d+)\s*$', original, flags=re.M)
    blocks = {int(split[i]):split[i+1] for i in range(1,len(split),2)}
    for block in [381,382,384,385]:
        exec(compile(blocks[block],str(source)+f':SOURCE_BLOCK_{block}','exec'),globals())
    info.update(mode='recomputed_alternative_embeddings',seed=RANDOM_STATE,
                source_blocks=[381,382,384,385],code_source=helpers['provenance']([source]),
                scope='Response Table 4-7 only; no GMM or null simulations')
    pd.DataFrame({'x_row':evaluation_indices,
                  'id':analysis_common.id.iloc[evaluation_indices].to_numpy()}).to_csv(
                      TABLEDIR/'evaluation_IDs_seed20260909.csv',index=False)

shown, exact_k15 = helpers['write_summary'](
    embedding_metrics, OUTDIR, 'TableS04', 'embeddings', info)
display(shown)
