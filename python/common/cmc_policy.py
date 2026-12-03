"""Preserve supplied measurements irrespective of insulin use; legacy API name retained."""
import pandas as pd
from common.covariate_models import num

def apply_homa_policy(frame):
    out=frame.copy(deep=True);ins=num(out['Insulin_Code_yes'])
    if ins.isna().any() or not ins.isin([0,1]).all():raise ValueError('Insulin_Code_yes must be complete 0/1')
    rows=[]
    for col in ['HOMA_IR','HOMA_B']:
        out[col]=num(out[col]);n=int(out[col].notna().sum())
        rows.append({'variable':col,'available_before':n,'newly_masked_insulin_users':0,'available_after':n,'insulin_users_with_values':int((ins.eq(1)&out[col].notna()).sum()),'policy':'Stored measurements retained; covariate adjustment occurs in statistical models'})
    return out,pd.DataFrame(rows)


def mapping_digest(frame):
    import hashlib,json
    fields=['snap_dim1','snap_dim2','mapped_Pseudotime','mapped_State','mapped_clinical_cluster']
    d=frame[['ID']+fields].copy();d['ID']=d.ID.astype('string').str.strip()
    if d.ID.isna().any() or d.ID.duplicated().any():raise ValueError('Invalid mapping IDs')
    for c in fields:
        if c!='mapped_clinical_cluster':d[c]=pd.to_numeric(d[c],errors='raise').round(12)
    rows=d.sort_values('ID').to_json(orient='values',double_precision=12)
    return hashlib.sha256(rows.encode()).hexdigest()
