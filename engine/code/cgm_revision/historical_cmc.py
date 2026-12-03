"""Reuse historical independent CMC coordinates for Response4-9 / Sup4BC / S10.
Input feature values and participant IDs must match the current eight-metric
CMC input exported by source block345. No model refit, axis flip, or tuning.
"""
from pathlib import Path
import hashlib, json, shutil
import numpy as np
import pandas as pd

FEATURES=['70_to_180','TITR','above_180','hbgi','below_70','lbgi','cv_glu','mage']
PREFIX='CMC_independent_DDRTree_'

def keyed(df):
    c='id' if 'id' in df else 'ID' if 'ID' in df else None
    if c is None:raise ValueError('Historical file has no ID column')
    df=df.copy();df['id']=df[c].astype('string').str.strip().str.replace(r'\.0$','',regex=True)
    if df.id.isna().any() or df.id.eq('').any() or df.id.duplicated().any():raise ValueError('Invalid/duplicate historical IDs')
    return df.set_index('id',drop=False)

def stage_independent_cmc(pipe):
    configured=pipe.config.overrides.get('independent_cmc_dir')
    if not configured:raise FileNotFoundError('Set inputs.independent_cmc_dir to the verified historical coordinate/input directory')
    source=Path(configured)
    # ARCHIVE_SELECTION_V1: explicit selection retains the substitute-source warning.
    selection_path=source/'ARCHIVE_SELECTION.json'
    selection=None
    if selection_path.is_file():
        selection=json.loads(selection_path.read_text())
        if selection.get('role')!='user_selected_20260929_archive_no_refit':
            raise ValueError('Unknown archive selection')
        for name,digest in selection['hashes'].items():
            p=source/name
            if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=digest:
                raise ValueError('Selected archive changed: '+name)
    if (source/'NEW_IMPLEMENTATION_README.txt').exists() and selection is None:
        raise ValueError('Substitute source requires an explicit preserved archive selection')
    target=pipe.results/'reviewer_external_projection_validation/CMC_independent_DDRTree'
    target.mkdir(parents=True,exist_ok=True)
    input_path=source/(PREFIX+'input.csv');coord_path=source/(PREFIX+'coordinates_robust_root.csv')
    for p in [input_path,coord_path]:
        if not p.is_file():raise FileNotFoundError(p)
    historic=keyed(pd.read_csv(input_path,dtype={'id':'string','ID':'string'}))
    current=keyed(pd.read_csv(target/(PREFIX+'input.csv'),dtype={'id':'string','ID':'string'}))
    coords=keyed(pd.read_csv(coord_path,dtype={'id':'string','ID':'string'}))
    if set(historic.index)!=set(current.index) or set(coords.index)!=set(current.index):
        raise ValueError('Historical independent CMC and current CMC participant ID sets differ')
    changes=[]
    for c in FEATURES:
        x=pd.to_numeric(historic.loc[current.index,c],errors='raise').to_numpy(float)
        y=pd.to_numeric(current[c],errors='raise').to_numpy(float)
        if not np.isfinite(x).all() or not np.isfinite(y).all():raise ValueError('Nonfinite input '+c)
        changes.append({'feature':c,'max_abs_difference':float(np.max(abs(x-y))),
                        'matches':bool(np.allclose(x,y,rtol=1e-7,atol=1e-7))})
    pd.DataFrame(changes).to_csv(pipe.audit/'independent_CMC_input_comparison.csv',index=False)
    if not all(r['matches'] for r in changes):
        raise ValueError('Historical feature values differ from current inputs. See independent_CMC_input_comparison.csv; no refit or input substitution was performed')
    # Copy originals byte-for-byte to provenance, then normalize only column names.
    originals=target/'historical_originals';originals.mkdir(exist_ok=True)
    manifest=[]
    for p in source.glob(PREFIX+'*.csv'):
        shutil.copy2(p,originals/p.name)
        manifest.append({'path':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
    coords=coords.reset_index(drop=True)
    for desired,alias in [('CMC_DDR_dim1','DDR_dim1'),('CMC_DDR_dim2','DDR_dim2')]:
        if desired not in coords:
            if alias not in coords:raise ValueError('Missing coordinate '+desired)
            coords[desired]=coords[alias]
        elif alias in coords and not np.allclose(coords[desired],coords[alias],equal_nan=True):
            raise ValueError('Conflicting coordinate aliases')
    pt='CMC_independent_Pseudotime_norm'
    if pt not in coords:
        raw=next((c for c in ['Pseudotime','CMC_independent_Pseudotime'] if c in coords),None)
        if raw is None:raise ValueError('No historical pseudotime found')
        v=pd.to_numeric(coords[raw],errors='raise')
        if not np.isfinite(v).all() or v.max()<=v.min():raise ValueError('Invalid historical pseudotime')
        coords[pt]=(v-v.min())/(v.max()-v.min())
    for c in ['CMC_DDR_dim1','CMC_DDR_dim2',pt]:
        coords[c]=pd.to_numeric(coords[c],errors='raise')
        if not np.isfinite(coords[c]).all():raise ValueError('Nonfinite '+c)
    if not coords[pt].between(0,1).all():raise ValueError('Normalized pseudotime outside 0–1')
    coords.to_csv(target/coord_path.name,index=False)
    # All downstream merges use participant IDs. Retain historical input row order.
    shutil.copy2(input_path,target/input_path.name)
    for name in ['topology_summary.csv','graph_edges.csv','endpoint_root_evaluation.csv','scaling_parameters.csv']:
        p=source/(PREFIX+name)
        if p.is_file():shutil.copy2(p,target/p.name)
    (pipe.audit/'independent_CMC_provenance.json').write_text(json.dumps({
        'mode':'user_selected_archived_coordinates_no_refit' if selection else 'historical_coordinates_no_refit',
        'archive_selection':selection,'input_matches_by_ID':True,
        'coordinate_source':str(coord_path),'sources':manifest,
        'published_figure_numeric_identity':'not established by filenames; inspect generated comparison statistics'},indent=2))
    print('Using historical independent CMC coordinates:',coord_path)
