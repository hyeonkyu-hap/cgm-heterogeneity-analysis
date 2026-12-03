"""Use the author's stored HbA1c remission label or measured 12-week HbA1c.
The supplied notebook cell 168 defines 12-week/Visit 5 HbA1c < 6.5%.
V3 is the analysis visit corresponding to 12 weeks. Never use eA1C/GMI.
"""
from pathlib import Path
import re, hashlib, json, os
from datetime import datetime
import shutil
import pandas as pd
import numpy as np

FIELD = 'Remission_HbA1c_calc'

def hba1c_remission(followup, outdir, session=None):
    # ARCHIVED_HBA1C_LABELS_V1
    if session is not None and session.config.get('inputs', {}).get('credo_hba1c_labels'):
        from common.verified_followup import archived_hba1c
        return archived_hba1c(followup, outdir, session)
    f = followup.copy()
    f['original_id'] = f['original_id'].astype('string').str.strip()
    if f['original_id'].isna().any() or f['original_id'].eq('').any():
        raise ValueError('Missing follow-up ID')
    if f.duplicated(['original_id','visit_serial']).any():
        raise ValueError('Duplicate follow-up ID/visit')
    ids = pd.Index(f['original_id'].unique(), name='original_id')
    stored = None
    if FIELD in f and f[FIELD].notna().any():
        x = f[FIELD].astype('string').str.strip().str.lower().replace({'true':'1','false':'0','1.0':'1','0.0':'0','':pd.NA})
        if not x.dropna().isin(['0','1']).all():
            raise ValueError('Unrecognized stored HbA1c remission labels')
        t = pd.DataFrame({'original_id':f.original_id, FIELD:x})
        if t.groupby('original_id')[FIELD].nunique().gt(1).any():
            raise ValueError('Conflicting HbA1c remission labels across visits')
        stored = t.dropna().drop_duplicates('original_id').set_index('original_id')[FIELD].reindex(ids)
        if stored.isna().any():
            raise ValueError('Incomplete stored HbA1c remission labels; supply the verified 24-person labels')
        stored = stored.eq('1')
    lab_cols = [c for c in ['HbA1c','HBA1C','HbA1c (%)'] if c in f]
    measured = None
    for col in lab_cols:
        series = pd.to_numeric(f.loc[f.visit_serial.eq('V3')].set_index('original_id')[col], errors='raise').reindex(ids)
        if series.notna().any():
            if measured is not None and not np.allclose(series, measured, equal_nan=True):
                raise ValueError('Conflicting 12-week HbA1c columns')
            measured = series
    external_info = None
    if session is not None:
        configured = session.config.get('inputs', {}).get('credo_ogtt')
        source = session.resolve(configured) if configured else Path('inputs/CREDO_EMR_REMISSION.xlsx')
        if not source.is_file() and stored is None and (measured is None or not np.isfinite(measured).all()):
            source = locate_original_source(session, ids, outdir)
        if source.is_file():
            excel, external_info = read_original_12wk(source, ids)
            if measured is not None:
                overlap = measured.notna()
                if not np.allclose(measured[overlap], excel[overlap], rtol=0, atol=1e-8):
                    raise ValueError('Follow-up V3 HbA1c differs from original 12wk Excel HbA1c; input comparison required')
            measured = excel
        elif stored is None and (measured is None or not np.isfinite(measured).all()):
            raise FileNotFoundError('Original HbA1c source was not found: '+str(source)+'; notebook cell 152 uses sheet 12wk / Visit 5_OGTT_HbA1c. Set config inputs.credo_ogtt to that original workbook.')
    if stored is None:
        if measured is None or not np.isfinite(measured).all():
            raise FileNotFoundError('Fig07D/E require the verified Remission_HbA1c_calc labels for all 24 people, or complete laboratory HbA1c (%) at V3 (12 weeks). eA1C/GMI and FBS+OGTT are not substituted.')
        if not measured.between(2,25).all():
            raise ValueError('12-week HbA1c is outside the supported percent range; verify units')
        stored = measured.lt(6.5)
        method = '12-week V3 measured HbA1c (%) < 6.5; supplied notebook cell 168 definition'
    else:
        method = 'Verified complete stored Remission_HbA1c_calc, constant per participant'
        if measured is not None:
            valid = measured.notna()
            if not np.isfinite(measured[valid]).all() or not measured[valid].between(2,25).all():
                raise ValueError('Invalid 12-week HbA1c units/values')
            if (stored[valid] != measured[valid].lt(6.5)).any():
                raise ValueError('Stored HbA1c remission labels disagree with 12-week HbA1c < 6.5%; inspect source before plotting')
    result = stored.rename(FIELD).reset_index()
    audit = result.copy()
    if measured is not None: audit['HbA1c_V3_percent'] = audit.original_id.map(measured)
    audit['definition'] = method
    if external_info is not None:
        audit['source'] = external_info['source']
        audit['source_id'] = audit.original_id.map(external_info['id_map'])
    dest = Path(outdir); dest.mkdir(parents=True, exist_ok=True)
    audit.to_csv(dest/'HbA1c_remission_input_audit.csv', index=False)
    if external_info is not None:
        (dest/'HbA1c_remission_source.json').write_text(json.dumps(external_info, ensure_ascii=False, indent=2))
    print('HbA1c remission: participants',len(result),'; remission',int(result[FIELD].sum()))
    return result


def join_key(value):
    # The author's original cell 153 explicitly maps K001 to 1.
    # Permit only that documented encoding, with collision checks below.
    text = str(value).strip()
    match = re.fullmatch(r'(?:K)?(\d+)(?:\.0+)?', text)
    if match is None:
        raise ValueError('Unsupported CREDO participant ID encoding: '+repr(text))
    return str(int(match.group(1)))


def read_original_12wk(path, participant_ids):
    path = Path(path)
    raw = pd.read_csv(path, dtype=str) if path.suffix.lower()=='.csv' else pd.read_excel(path, sheet_name='12wk', dtype=str)
    if 'id' not in raw and 'original_id' in raw: raw = raw.rename(columns={'original_id':'id'})
    raw.columns = raw.columns.astype(str).str.replace('\ufeff','',regex=False).str.strip()
    column = 'Visit 5_OGTT_HbA1c'
    if not {'id', column}.issubset(raw.columns):
        raise KeyError('Original 12wk sheet requires id and '+column+'; found '+repr(raw.columns.tolist()))
    raw = raw.loc[~(raw['id'].isna() & raw[column].isna())].copy()
    if raw.id.isna().any(): raise ValueError('Original workbook contains a measured row with missing ID')
    raw['join_key'] = raw.id.map(join_key)
    wanted = pd.DataFrame({'original_id':participant_ids})
    wanted['join_key'] = wanted.original_id.map(join_key)
    if raw.join_key.duplicated().any() or wanted.join_key.duplicated().any():
        raise ValueError('CREDO ID normalization creates duplicates; no merge performed')
    aligned = wanted.merge(raw[['id','join_key',column]],on='join_key',how='left',validate='one_to_one',indicator=True)
    if not aligned['_merge'].eq('both').all():
        raise ValueError('12wk workbook missing follow-up IDs: '+repr(aligned.loc[aligned['_merge'].ne('both'),'original_id'].tolist()))
    values = pd.to_numeric(aligned[column],errors='raise')
    if not np.isfinite(values).all() or not values.between(2,25).all():
        raise ValueError('Original 12wk HbA1c (%) must be complete and within 2–25; missing values are not non-remission')
    result = pd.Series(values.to_numpy(float),index=pd.Index(participant_ids,name='original_id'))
    info = {'source':str(path.resolve()),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'sheet':None if path.suffix.lower()=='.csv' else '12wk','column':column,'threshold':'HbA1c < 6.5%',
            'id_rule':'Documented original notebook K001 -> 1; one-to-one validated',
            'id_map':dict(zip(aligned.original_id,aligned.id))}
    return result,info


def locate_original_source(session, participant_ids, outdir):
    root = Path(session.root).resolve().parents[1]
    names = {'credo_emr_remission.xlsx','fu_remission_definition_12wk_hba1c_only.csv'}
    candidates = []
    for directory, dirs, files in os.walk(root):
        dirs[:] = [d for d in dirs if d not in {'_fix_backups','__pycache__','.git','.ipynb_checkpoints','manuscript_runs','node_modules','site-packages','.venv','venv'}]
        for name in files:
            if name.lower() in names: candidates.append(Path(directory)/name)
    rows=[];valid=[]
    for path in candidates:
        try:
            values, info = read_original_12wk(path, participant_ids)
            valid.append((path,values,info));rows.append({'path':str(path),'status':'valid','detail':'all selected participant IDs and HbA1c values complete'})
        except Exception as e:rows.append({'path':str(path),'status':'rejected','detail':str(e)})
    dest=Path(outdir);dest.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows,columns=['path','status','detail']).to_csv(dest/'HbA1c_source_candidates.csv',index=False)
    if not valid:
        raise FileNotFoundError('No complete original HbA1c source found below '+str(root)+'. Searched CREDO_EMR_REMISSION.xlsx and FU_remission_definition_12wk_HbA1c_only.csv. Candidate details: '+str(dest/'HbA1c_source_candidates.csv'))
    first=valid[0][1]
    if any(not np.allclose(first,v,rtol=0,atol=1e-8) for _,v,_ in valid[1:]):
        comparison=pd.DataFrame({str(p):v for p,v,_ in valid})
        comparison.to_csv(dest/'HbA1c_conflicting_sources.csv')
        raise ValueError('Multiple valid sources disagree on 12-week HbA1c. No source selected; compare '+str(dest/'HbA1c_conflicting_sources.csv'))
    # All surviving candidates agree by participant; choose a stable path, not newest mtime.
    chosen=sorted((p for p,_,_ in valid),key=lambda p:(p.suffix.lower()!='.xlsx',len(p.parts),str(p)))[0]
    if hasattr(session,'config_path'):
        config=Path(session.config_path);disk=json.loads(config.read_text())
        if disk.get('inputs')!=session.config.get('inputs'):raise ValueError('Session and config inputs differ; source not automatically linked')
        folder=Path(session.root)/'_fix_backups'/datetime.now().strftime('HbA1c_source_link_%Y%m%d_%H%M%S_%f');folder.mkdir(parents=True)
        shutil.copy2(config,folder/config.name)
        disk['inputs']['credo_ogtt']=str(chosen)
        config.write_text(json.dumps(disk,ensure_ascii=False,indent=2)+'\n')
        session.config=disk
    print('Located and ID-validated original HbA1c source:',chosen)
    return chosen
