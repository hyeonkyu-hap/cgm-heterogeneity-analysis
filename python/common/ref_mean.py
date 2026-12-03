"""Restore REF mean glucose from explicit source files, by verified ID only."""
from pathlib import Path
import json, re
import numpy as np
import pandas as pd

def key(s):
    v=s.astype('string').str.strip().str.replace(r'\.0+$','',regex=True)
    if v.isna().any() or v.eq('').any() or v.duplicated().any():
        raise ValueError('Invalid REF participant IDs')
    return v

def numeric(s):
    return pd.to_numeric(s.astype('string').str.strip().str.replace('−','-',regex=False),errors='raise').astype(float)

def mean_column(d):
    names={'mean','meanglucose','glucosemean','meanglucosemgdl','averageglucose','avgglucose','meanmgdl','meanglu','avgglu','averageglucosemgdl'}
    found=[c for c in d if re.sub('[^a-z0-9]','',str(c).lower()) in names]
    if not found:return None
    for c in found[1:]:
        if not np.allclose(numeric(d[found[0]]),numeric(d[c]),equal_nan=True):
            raise ValueError('Conflicting mean-glucose aliases: '+repr(found))
    return found[0]

def complete_ref_mean(reference, out):
    r=reference.copy(); out=Path(out); out.mkdir(parents=True,exist_ok=True)
    chosen=mean_column(r)
    if chosen is not None:
        r['mean']=numeric(r[chosen])
        (out/'REF_mean_source.json').write_text(json.dumps({'source':'current REF dataframe','column':chosen},indent=2))
        return r
    root=Path(__file__).resolve().parents[2]
    cfg=json.loads((root/'config/project.json').read_text())
    mapping={'TIR':'70_to_180','TITR':'TITR','TAR':'above_180','HBGI':'hbgi','TBR':'below_70','LBGI':'lbgi','CV':'cv_glu','MAGE':'mage'}
    rid=next((c for c in ['id','ID'] if c in r),None)
    if rid is None:raise ValueError('REF has no ID for a safe raw-data join')
    ids=key(r[rid]); tried=[]; verified=[]
    for item in ['ref_mean_source','ref','ref_raw']:
        raw=cfg.get('inputs',{}).get(item)
        if not raw:continue
        path=Path(raw).expanduser(); path=path if path.is_absolute() else root/path
        if not path.is_file():tried.append(str(path)+' (missing)');continue
        d=pd.read_csv(path,dtype=str); d.columns=d.columns.str.strip()
        mc=mean_column(d); dc=next((c for c in ['id','ID'] if c in d),None)
        if mc is None or dc is None:tried.append(str(path)+' (no mean or ID; columns='+','.join(d.columns)+')');continue
        d.index=key(d[dc])
        if not set(ids).issubset(d.index):tried.append(str(path)+' (REF IDs not covered)');continue
        d=d.loc[ids]
        comparisons=[]
        for standard,alias in mapping.items():
            rc=next((c for c in [standard,alias] if c in r),None)
            sc=next((c for c in [standard,alias] if c in d),None)
            if rc is None or sc is None:break
            comparisons.append(np.allclose(numeric(r[rc]).to_numpy(),numeric(d[sc]).to_numpy(),rtol=1e-6,atol=1e-6,equal_nan=True))
        if len(comparisons)!=8 or not all(comparisons):tried.append(str(path)+' (eight RAW metrics not identical)');continue
        values=numeric(d[mc]).to_numpy()
        if not np.isfinite(values).all():tried.append(str(path)+' (mean missing/nonfinite)');continue
        verified.append((path,mc,values))
    if not verified:
        (out/'REF_mean_search.txt').write_text('\n'.join(tried))
        raise ValueError('REF mean glucose unavailable: see '+str(out/'REF_mean_search.txt')+'. Set inputs.ref_mean_source to the original RAW REF CSV. No HbA1c substitution was made.')
    if any(not np.allclose(verified[0][2],v[2],rtol=1e-6,atol=1e-6) for v in verified[1:]):
        raise ValueError('Verified REF source files disagree on mean glucose')
    path,mc,values=verified[0];r['mean']=values
    (out/'REF_mean_source.json').write_text(json.dumps({'source':str(path),'column':mc,'n':len(r),'join':'ID; all eight raw CGM metrics verified'},indent=2))
    return r
