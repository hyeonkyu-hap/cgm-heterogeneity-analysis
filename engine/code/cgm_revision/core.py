"""Inputs and provenance for the CGM reviewer analysis.

Clinical values come from CMC_CGM.csv. Saved canonical mapping is joined only
by verified participant IDs; row order is never a merge key.
"""
from __future__ import annotations
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
from dataclasses import dataclass, field
from pathlib import Path
import hashlib
import importlib.util
import json
import re
import shutil
import subprocess
import numpy as np
import pandas as pd

ORDER = ['SE', 'EHHR', 'MH', 'HHV', 'HLV']
COLORS = dict(CGM_PHENOTYPE_COLORS)
FEATURES = ['TIR', 'TITR', 'TAR', 'HBGI', 'TBR', 'LBGI', 'CV', 'MAGE']
RAW_ALIASES = {'TIR':'70_to_180','TAR':'above_180','HBGI':'hbgi',
               'TBR':'below_70','LBGI':'lbgi','CV':'cv_glu','MAGE':'mage'}
MEDS = ['Metformin','Dppiv','SU','SGLT2i','TZD','Insulin_Code_yes']
OUTCOMES = ['HOMA_IR','Matsuda','HOMA_B','IGI','DI','CPI']
MAP_COLS = ['pred_dim1','pred_dim2','snap_dim1','snap_dim2','dist_to_ref',
            'nearest_ref_idx_pos','mapped_State','mapped_Pseudotime','mapped_clinical_cluster']
STATE_LABELS = {'1':'EHHR','2':'SE','3':'MH','4':'HHV','5':'HLV'}

@dataclass
class Config:
    project: Path = Path(__import__('os').environ.get('CGM_PROJECT_DIR', 'workspace'))
    cmc_file: Path | None = None
    output: Path | None = None
    saved_graph_rds: Path | None = None
    r_command: list[str] | None = None
    cmc_id_column: str | None = None
    ref_id_column: str | None = None
    ea1c_column: str | None = None
    mapping_mode: str = 'current'  # current, refit, or reuse_if_unchanged
    graph_model_mode: str = 'refit'  # reuse_if_identical is also supported
    run_reference_refits: bool = False
    ref_scale: str = 'raw'
    legacy_mapping_scale: str = 'log1p'
    expected_cmc_n: int | None = None
    overrides: dict = field(default_factory=dict)
    seed: int = 20260928

    def __post_init__(self):
        self.project = Path(self.project).expanduser().resolve()
        self.cmc_file = Path(self.cmc_file or self.project/'revision/CMC_CGM.csv')
        self.output = Path(self.output or self.project/'revision/reviewer_rebuild_260928')
        self.saved_graph_rds = Path(self.saved_graph_rds or self.project/'revision/results_ref_query_pipeline_v2/reviewer_4_10_secretion_sensitivity/fixed_reference_snap_graph/Reviewer4_10_fixed_reference_graph_models.rds')
        if self.output.resolve() == self.project.resolve():
            raise ValueError('Output must be a separate analysis directory')

    @property
    def roots(self):
        return [self.project/'revision', self.project]

def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as fh:
        for chunk in iter(lambda: fh.read(1024*1024), b''):
            digest.update(chunk)
    return digest.hexdigest()

def normalize_ids(values):
    """Preserve leading zeros and missingness; remove integer '.0' suffix only."""
    s = pd.Series(values, index=getattr(values,'index',None), dtype='string').str.strip()
    s = s.mask(s.str.lower().isin(['','nan','none','null','na','<na>']))
    return s.str.replace(r'(?<=\d)\.0+$', '', regex=True)

def canonicalize_columns(df):
    df = df.copy()
    clean = [str(c).replace('\ufeff','').strip() for c in df.columns]
    if len(set(clean)) != len(clean):
        raise ValueError('Column names collide after removing whitespace')
    df.columns = clean
    for canonical, alias in RAW_ALIASES.items():
        if canonical not in df and alias in df:
            df[canonical] = df[alias]
        elif canonical in df and alias in df:
            a,b = pd.to_numeric(df[canonical],errors='coerce'), pd.to_numeric(df[alias],errors='coerce')
            common = a.notna() & b.notna()
            if common.any() and not np.allclose(a[common],b[common],atol=1e-8,rtol=1e-6):
                raise ValueError(f'Conflicting raw CGM columns: {canonical} and {alias}')
    return df

def choose_id(df, *, explicit=None, known_ids=None):
    if explicit is not None:
        explicit=str(explicit).strip()
        if explicit not in df: raise KeyError(f'ID column {explicit!r} is absent')
        candidates=[explicit]
    else:
        named=['id','ID','Id','sample_id','original_id','patient_id','subject_id','participant_id','merge_id','id_key','SubjectID']
        candidates=[c for c in named if c in df]
        unnamed=[c for c in df if c=='' or str(c).lower().startswith('unnamed:')]
        # An unnamed unique row number is not automatically a patient ID.
        if known_ids is not None: candidates += [c for c in unnamed if c not in candidates]
    if not candidates:
        raise ValueError('No verified ID column. Set CONFIG.cmc_id_column="" only if the blank-header column is a true patient ID. Columns: '+repr(list(df)[:15]))
    scores=[]
    known=set(normalize_ids(known_ids).dropna()) if known_ids is not None else None
    for c in candidates:
        s=normalize_ids(df[c]); valid=not s.isna().any() and not s.duplicated().any()
        overlap=float(s.isin(known).mean()) if known is not None else 1.
        scores.append((valid,overlap,c,s))
    valid=[v for v in scores if v[0]]
    if not valid: raise ValueError('ID candidate columns contain missing or duplicate values: '+repr(candidates))
    best=max(v[1] for v in valid); bests=[v for v in valid if v[1]==best]
    if known is not None and best < 0.9 and explicit is None:
        raise ValueError(f'Only {best:.1%} of ID values overlap the saved mapping; set cmc_id_column explicitly after checking the ID column')
    if len(bests)>1 and any(not bests[0][3].equals(v[3]) for v in bests[1:]):
        raise ValueError('Ambiguous ID candidates: '+repr([v[2] for v in bests]))
    return bests[0][2]

def read_table(path, *, id_column=None, known_ids=None):
    # Reading as strings first prevents a leading-zero ID from being rounded.
    df=canonicalize_columns(pd.read_csv(path, dtype=str, keep_default_na=True))
    id_col=choose_id(df,explicit=id_column,known_ids=known_ids)
    df['id']=normalize_ids(df[id_col])
    return df

def numeric_columns(df, columns):
    df=df.copy()
    for c in columns:
        if c in df:
            df[c]=pd.to_numeric(df[c].astype('string').str.replace(',','',regex=False),errors='coerce')
            df[c]=df[c].replace([np.inf,-np.inf],np.nan)
    return df

def binary(series, name):
    values=series.astype('string').str.strip().str.lower()
    replacements={'yes':1,'y':1,'true':1,'used':1,'user':1,'no':0,'n':0,'false':0,'none':0,'not used':0}
    result=pd.to_numeric(values.replace(replacements),errors='coerce')
    if result.isna().any() or (~result.isin([0,1])).any():
        raise ValueError(f'{name}: missing/unknown/non-binary medication coding; values={series[result.isna() | ~result.isin([0,1])].unique()[:8]}')
    return result.astype(int)

def find_asset(config, key, relatives=(), basenames=(), required=False):
    if key in config.overrides:
        p=Path(config.overrides[key]).expanduser()
        if not p.exists():raise FileNotFoundError(f'{key}: override does not exist: {p}')
        return p
    for rel in relatives:
        for root in config.roots:
            p=root/rel
            if p.is_file():return p
    # Search only for known file basenames, never pick an arbitrary similar file.
    matches=[]
    for root in config.roots:
        for name in basenames:
            if root.exists():
                matches.extend(p for p in root.rglob(name)
                               if p.is_file() and config.output not in p.parents
                                and not any(part.startswith('reviewer_rebuild_') or part == 'reviewer_runs' for part in p.parts))
    matches=list(dict.fromkeys(p.resolve() for p in matches))
    if len(matches)==1:return matches[0]
    if len(matches)>1:
        hashes={sha256(p) for p in matches}
        if len(hashes)==1:return matches[0]
        raise ValueError(f'{key}: multiple different files; choose CONFIG.overrides[{key!r}]: '+repr([str(p) for p in matches]))
    if required:raise FileNotFoundError(f'{key}: no candidate found; expected '+repr(list(relatives)+list(basenames)))
    return None

ASSETS={
 'mapping':(['CMC_patient_TOTAL_FINAL_mapped_obs.csv','old/CMC_patient_TOTAL_FINAL_mapped_obs_before.csv'],[]),
 'ref_raw':(['REF_CGM.csv','REF_CGM_RAW.csv','0528_kakao_cgm_summary_filtered_REVISED.csv'],['0528_kakao_cgm_summary_filtered_REVISED.csv']),
 'ref_coordinates':(['results_ref_query_pipeline_v2/ddrtree_inputs/ddrtree_output.csv','results_ref_query_pipeline_v2/ddrtree_TIR_ablation/coordinates/DDRTree_canonical_coordinates_7671.csv'],['DDRTree_canonical_coordinates_7671.csv']),
 'ref_labels':(['results_ref_query_pipeline_v2/reviewer_1_2_medication_distribution/REF_7671_clinical_phenotype_labels.csv'],['REF_7671_clinical_phenotype_labels.csv']),
 'canonical_cds':(['results_ref_query_pipeline_v2/ddrtree_gridsearch/rds/cds_ncenter_80_gamma_10.rds'],['cds_ncenter_80_gamma_10.rds']),
 'newmetrics':(['0914_kakao_cgm_summary_filtered_newmetrics.csv'],['0914_kakao_cgm_summary_filtered_newmetrics.csv']),
 'followup':(['followup_obs_model_72visits.csv'],['followup_obs_model_72visits.csv']),
}

def discover_inputs(config):
    found={'cmc': config.cmc_file if config.cmc_file.exists() else None,
           'saved_graph_rds':config.saved_graph_rds if config.saved_graph_rds.exists() else None}
    for key,(rel,names) in ASSETS.items():
        if key == 'mapping' and config.mapping_mode == 'current':
            continue  # Current CMC_CGM.csv already contains its patient-level mapping.
        found[key]=find_asset(config,key,rel,names)
    return found

def r_command(config):
    if config.r_command: return list(config.r_command)
    direct=shutil.which('Rscript')
    if direct:return [direct]
    # Jupyter may be in a separate conda environment; Linux BASE is supported.
    candidates=[Path.home()/'miniconda3/bin/Rscript',Path.home()/'anaconda3/bin/Rscript']
    for p in candidates:
        if p.is_file():return [str(p)]
    conda=shutil.which('conda')
    if conda:
        return [conda,'run','--no-capture-output','-n','base','Rscript']
    return None

def environment_report(config, *, structural=False):
    py=['numpy','pandas','scipy','matplotlib','seaborn','sklearn','statsmodels','pygam']
    if structural:py+=['umap']
    rows=[{'component':'Python','name':p,'available':importlib.util.find_spec(p) is not None,'detail':''} for p in py]
    cmd=r_command(config)
    packages=['data.table','ggplot2','mgcv','patchwork','scales']
    if structural:packages+=['monocle','DDRTree','Biobase','igraph']
    if cmd:
        code='p <- c('+','.join(json.dumps(x) for x in packages)+'); for(x in p) cat(x, requireNamespace(x,quietly=TRUE), sep="\\t", fill=TRUE)'
        result=subprocess.run(cmd+['--vanilla','-e',code],capture_output=True,text=True)
        for package in packages:
            ok=bool(re.search(r'^'+re.escape(package)+r'\s+TRUE\s*$',result.stdout,re.M))
            rows.append({'component':'R','name':package,'available':ok,'detail':' '.join(cmd) if ok else result.stderr[-350:]})
    else:
        rows.append({'component':'R','name':'Rscript / conda base','available':False,'detail':'Set CONFIG.r_command if R is installed outside PATH'})
    return pd.DataFrame(rows)

def projection(ref, cmc):
    """Original two-GAM mapping recipe with REF-fitted preprocessing only."""
    from pygam import LinearGAM, s
    from sklearn.preprocessing import RobustScaler
    from sklearn.neighbors import NearestNeighbors
    def transform(d):
        x=d[FEATURES].astype(float).copy()
        for c in ['TAR','HBGI','TBR','LBGI','MAGE']:
            if (x[c]<0).any():raise ValueError(f'Negative raw CGM values in {c}')
            x[c]=np.log1p(x[c])
        return x
    x=transform(ref);query=transform(cmc)
    if not np.isfinite(x).all().all() or not np.isfinite(query).all().all():
        raise ValueError('Projection requires complete finite raw eight-feature rows')
    scaler=RobustScaler().fit(x);x=scaler.transform(x);z=scaler.transform(query)
    terms=s(0)
    for j in range(1,len(FEATURES)): terms+=s(j)
    predictions=np.column_stack([LinearGAM(terms).fit(x,ref[c].astype(float)).predict(z) for c in ['DDR_dim1','DDR_dim2']])
    reference_xy=ref[['DDR_dim1','DDR_dim2']].astype(float).to_numpy()
    distance,index=NearestNeighbors(n_neighbors=1).fit(reference_xy).kneighbors(predictions)
    snapped=ref.iloc[index[:,0]]
    result=cmc.copy()
    result['pred_dim1'],result['pred_dim2']=predictions.T
    result['snap_dim1'],result['snap_dim2']=reference_xy[index[:,0]].T
    result['dist_to_ref']=distance[:,0];result['nearest_ref_idx_pos']=index[:,0]
    for dest,src in [('mapped_State','State'),('mapped_Pseudotime','Pseudotime'),('mapped_clinical_cluster','clinical_cluster')]:
        result[dest]=snapped[src].to_numpy()
    return result

def prepare_inputs(config, assets):
    for key in ['cmc','ref_raw','ref_coordinates']:
        if assets.get(key) is None:raise FileNotFoundError(f'Missing {key}; see preflight table')
    mapping=None
    if assets.get('mapping'):
        mapping=read_table(assets['mapping'])
    cmc=read_table(assets['cmc'],id_column=config.cmc_id_column,
                   known_ids=mapping.id if mapping is not None else None)
    ref=read_table(assets['ref_raw'],id_column=config.ref_id_column)
    ref=numeric_columns(ref,FEATURES)
    if config.ref_scale == 'log1p':
        for c in ['TAR','HBGI','TBR','LBGI','MAGE']: ref[c]=np.expm1(ref[c])
        for c,a in RAW_ALIASES.items():
            if a in ref: ref[a]=ref[c]
    elif config.ref_scale != 'raw': raise ValueError('ref_scale must be raw or log1p')
    ref_total=ref[['TIR','TAR','TBR']].sum(axis=1,min_count=3)
    if not ref_total.dropna().between(98.5,101.5).all(): raise ValueError('REF composition does not sum to 100; select the raw REF file or set ref_scale explicitly')
    coords=read_table(assets['ref_coordinates'])
    for dest,candidates in {'DDR_dim1':['Dim1','DDR1','canonical_dim1'],
                            'DDR_dim2':['Dim2','DDR2','canonical_dim2']}.items():
        if dest not in coords:
            for c in candidates:
                if c in coords:coords[dest]=coords[c];break
    coord_columns=[c for c in ['DDR_dim1','DDR_dim2','Pseudotime','State','clinical_cluster'] if c in coords]
    if not {'DDR_dim1','DDR_dim2','Pseudotime','State'}.issubset(coords):
        raise KeyError('Canonical coordinate CSV must contain DDR_dim1, DDR_dim2, Pseudotime and State')
    ref=ref.drop(columns=coord_columns,errors='ignore').merge(coords[['id']+coord_columns],on='id',how='inner',validate='one_to_one',sort=False)
    if len(ref)!=len(coords):raise ValueError('Not every canonical REF ID exists in the raw REF input')
    if len(ref) != 7671 or ref.id.duplicated().any():
        raise ValueError('Expected 7671 unique post-QC reference records. Apply/verify the documented manual QC selection; do not refit or silently drop rows.')
    if assets.get('ref_labels'):
        labels=read_table(assets['ref_labels'])
        lab=next((c for c in ['clinical_phenotype','clinical_cluster','phenotype'] if c in labels),None)
        if not lab:raise KeyError('REF label table lacks phenotype labels')
        ref=ref.drop(columns=['clinical_cluster'],errors='ignore').merge(labels[['id',lab]].rename(columns={lab:'clinical_cluster'}),on='id',how='left',validate='one_to_one')
    elif 'clinical_cluster' not in ref:
        ref['clinical_cluster']=normalize_ids(ref.State).map(STATE_LABELS)
    ref['clinical_cluster']=ref.clinical_cluster.replace({'EHH':'EHHR'})
    if 'eA1C' not in ref and 'eA1c' in ref:ref['eA1C']=ref['eA1c']
    if not ref.clinical_cluster.isin(ORDER).all():raise ValueError('Invalid/missing canonical REF phenotype labels')
    all_numeric=FEATURES+OUTCOMES+MEDS+['Age','BMI','FBS','HbA1c','GMI','eA1C','mean','SysBP','DiaBP','DM_Duration','TC','TG','HDL','LDL','BUN','Cr','eGFR','AST','ALT','Insulin_0','C_peptide_0','insulin 0','c-peptide 0','eA1c','GFR','musclemass','bodywater','fatmass','fatpercent','vfa']
    cmc=numeric_columns(cmc,[c for c in all_numeric if c not in MEDS])
    ref=numeric_columns(ref,all_numeric+['DDR_dim1','DDR_dim2','Pseudotime'])
    for c in MEDS:
        if c not in cmc:raise KeyError(f'CMC_CGM.csv is missing medication column {c}')
        cmc[c]=binary(cmc[c],c)
    needed=FEATURES+OUTCOMES+['Age','Sex','BMI','FBS','HbA1c','GMI']
    absent=[c for c in needed if c not in cmc]
    if absent:raise KeyError('Current CMC file lacks clinical columns: '+repr(absent))
    total=cmc[['TIR','TAR','TBR']].sum(axis=1,min_count=3)
    if total.notna().any() and not total.dropna().between(98.5,101.5).all():
        raise ValueError('TIR/TAR/TBR must be percentages summing to approximately 100; check units or invalid rows')
    changes=[]
    if config.mapping_mode not in ['current','refit','reuse_if_unchanged']: raise ValueError('Unknown mapping_mode')
    if config.mapping_mode == 'current':
        required_current=['snap_dim1','snap_dim2','mapped_Pseudotime',
                          'mapped_State','mapped_clinical_cluster']
        missing_current=[c for c in required_current if c not in cmc]
        if missing_current:
            raise KeyError('Current CMC_CGM.csv mapping is incomplete: '+repr(missing_current))
        mode='current CMC_CGM.csv mapping retained without refit'
    elif config.mapping_mode == 'refit':
        cmc=projection(ref,cmc);mode='refit current raw CGM with fixed canonical REF'
    elif mapping is not None:
        m=numeric_columns(mapping,FEATURES+[c for c in MAP_COLS if c!='mapped_clinical_cluster']).set_index('id').reindex(cmc.id)
        for c in FEATURES:
            if c in m:
                a=cmc[c].to_numpy(float);b=m[c].to_numpy(float)
                equal=np.isclose(a,b,atol=1e-6,rtol=1e-6,equal_nan=True)
                changes.append({'feature':c,'changed_n':int((~equal).sum()),'checked_n':len(a)})
        changed=any(x['changed_n'] for x in changes)
        if len(changes) != 8: changed=True
        if config.mapping_mode=='refit' or changed:
            cmc=projection(ref,cmc)
            mode='refit current raw CGM with fixed canonical REF'
        else:
            if len(changes)!=8 and not all(c in cmc for c in MAP_COLS):
                raise ValueError('Saved mapping lacks raw eight-feature columns, so mapping compatibility cannot be verified. Set mapping_mode="refit" or provide mapping with raw CGM columns.')
            for c in MAP_COLS:
                if c in m:
                    if c in cmc:
                        a=cmc[c].astype('string');b=m[c].reset_index(drop=True).astype('string')
                        if c=='mapped_clinical_cluster':ok=(a.replace({'EHH':'EHHR'}).fillna('NA')==b.replace({'EHH':'EHHR'}).fillna('NA')).all()
                        else:ok=np.allclose(pd.to_numeric(a,errors='coerce'),pd.to_numeric(b,errors='coerce'),equal_nan=True,rtol=1e-6,atol=1e-6)
                        if not ok:raise ValueError(f'Current CMC and saved canonical mapping disagree in {c}; select mapping_mode="refit" or resolve the source mapping')
                    cmc[c]=m[c].to_numpy()
            mode='saved canonical mapping joined by patient ID'
    else:
        if not all(c in cmc for c in ['pred_dim1','pred_dim2','snap_dim1','snap_dim2','mapped_Pseudotime','mapped_State','mapped_clinical_cluster']) or config.mapping_mode=='refit':
            cmc=projection(ref,cmc);mode='refit current raw CGM with fixed canonical REF'
        else:mode='mapping already present in current CMC_CGM.csv'
    cmc=numeric_columns(cmc,[c for c in MAP_COLS if c!='mapped_clinical_cluster'])
    cmc['mapped_clinical_cluster']=cmc.mapped_clinical_cluster.replace({'EHH':'EHHR'})
    if not cmc.mapped_clinical_cluster.isin(ORDER).all():raise ValueError('Invalid CMC mapped phenotype')
    if cmc[['snap_dim1','snap_dim2','mapped_Pseudotime','mapped_State']].isna().any().any():raise ValueError('Incomplete canonical CMC mapping')
    if config.expected_cmc_n is not None and len(cmc)!=config.expected_cmc_n:
        raise ValueError(f'Expected {config.expected_cmc_n} CMC participants, found {len(cmc)}')
    cmc['plot_cluster2']=cmc.mapped_clinical_cluster
    cmc['Oral_Medication_Count']=cmc[MEDS[:-1]].sum(axis=1)
    if 'Medication_Count' not in cmc:
        cmc['Medication_Count']=cmc[MEDS[:-1]].sum(axis=1)  # oral-class count; insulin separate
    else:cmc['Medication_Count']=pd.to_numeric(cmc['Medication_Count'],errors='coerce')
    from common.cmc_policy import apply_homa_policy
    cmc,homa_audit=apply_homa_policy(cmc)
    config.output.mkdir(parents=True,exist_ok=True)
    homa_audit.to_csv(config.output/'CMC_HOMA_eligibility.csv',index=False)
    cmc['Insulin']=cmc.Insulin_Code_yes
    ref['State']=normalize_ids(ref.State)
    cmc['mapped_State']=normalize_ids(cmc.mapped_State)
    cmc['id']=cmc.id.astype(str);ref['id']=ref.id.astype(str)
    for frame,group,pt in [(ref,'clinical_cluster','Pseudotime'),(cmc,'mapped_clinical_cluster','mapped_Pseudotime')]:
        for label,groups in {'branch_eug':['SE','EHHR'],'branch_highCV':['SE','MH','HHV'],'branch_lowCV':['SE','MH','HLV']}.items():
            if label+'_pt_raw' in frame and label+'_pt_norm' in frame:
                continue  # Preserve the same stored branch values used by main figures.
            if frame is cmc and config.mapping_mode=='current':
                raise ValueError('Missing stored CMC branch columns: '+label+'; supply original branch annotation')
            mask=frame[group].isin(groups); vals=pd.to_numeric(frame.loc[mask,pt],errors='coerce')
            frame[label+'_pt_raw']=np.nan;frame[label+'_pt_norm']=np.nan
            shifted=vals-vals.min();frame.loc[mask,label+'_pt_raw']=shifted
            frame.loc[mask,label+'_pt_norm']=shifted/shifted.max() if shifted.max()>0 else 0
    data_dir=config.output/'inputs';data_dir.mkdir(parents=True,exist_ok=True)
    cmc.to_csv(data_dir/'CMC_current_mapped.csv',index=False)
    ref.to_csv(data_dir/'REF_current_canonical.csv',index=False)
    ref[['id','clinical_cluster']].rename(columns={'clinical_cluster':'clinical_phenotype'}).to_csv(data_dir/'REF_phenotype_labels.csv',index=False)
    # Legacy filenames are generated from current inputs for original source code.
    mirror=config.output/'project';mirror.mkdir(parents=True,exist_ok=True)
    for name in ['CMC_patient_TOTAL_FINAL_mapped_obs.csv','CMC_patient_TOTAL_FINAL.csv','0606_heterogenity_full_cohort_gmi_FIX.csv','CMC_CGM.csv']:
        cmc.to_csv(mirror/name,index=False)
    ref.to_csv(mirror/'REF_mapped_obs_with_clinical_cluster.csv',index=False)
    audit=config.output/'audit';audit.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(changes).to_csv(audit/'CMC_mapping_feature_check.csv',index=False)
    manifest={k:{'path':str(v),'sha256':sha256(v)} for k,v in assets.items() if v is not None}
    manifest.update({'mapping_mode_used':mode,'CMC_n':len(cmc),'REF_n':len(ref)})
    (audit/'input_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2))
    return cmc,ref,manifest
