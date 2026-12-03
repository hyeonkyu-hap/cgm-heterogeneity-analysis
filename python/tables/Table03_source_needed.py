from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# Used by manuscript/response entries: Table03
# See docs/ARTIFACT_MAP.csv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Table03 | CMC baseline characteristics by CGM phenotype
# Response: No verified counterpart
# Shared execution group: Table03 (same run may contain DIFFERENT panels)
# Input keys: table02_cmc
# Edit / trace: session.trace("Table03")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
"""Table 3: CMC baseline by CGM phenotype, matching supplied legend.
Continuous: raw mean ± sample SD; covariate-adjusted OLS HC3 tests.
Categorical: raw n/recorded n (%); adjusted linear-probability OLS HC3, then BH correction.
Medication_Count is the displayed row label. The original OHA_Count input and missing values are unchanged.
"""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from scipy.stats import f_oneway,chi2_contingency

GROUPS=['SE','EHHR','MH','HHV','HLV']
CONTINUOUS=[
 ('Age','Age, years'),('BMI','BMI (kg/m²)'),('DM_Duration','Diabetes duration (years)'),
 ('HbA1c','HbA1c (%)'),('SysBP','Systolic BP (mmHg)'),('DiaBP','Diastolic BP (mmHg)'),
 ('bodywater','Total body water (L)'),('musclemass','Skeletal muscle mass (kg)'),
 ('fatmass','Body fat mass (kg)'),('fatpercent','Body fat percentage (%)'),
 ('vfa','Visceral fat area (cm²)'),('GFR','eGFR (mL/min/1.73 m²)'),
 ('FBS','Fasting glucose (mg/dL)'),('TC','Total cholesterol (mg/dL)'),
 ('TG','Triglyceride (mg/dL)'),('HDL','HDL-C (mg/dL)'),('LDL','LDL-C (mg/dL)'),
 ('BUN','BUN (mg/dL)'),('Cr','Cr (mg/dL)'),('AST','AST (U/L)'),('ALT','ALT (U/L)'),
 ('OHA_Count','Medication_Count'),
 ('HOMA_IR','HOMA-IR'),('Matsuda','Matsuda index'),('HOMA_B','HOMA-B'),
 ('IGI','IGI'),('DI','DI'),('CPI','CPI')]
DRUGS=[('Metformin','Metformin'),('Dppiv','DPP-4 inhibitor'),('SU','Sulfonylurea'),
       ('SGLT2i','SGLT2 inhibitor'),('TZD','Thiazolidinedione')]


def numeric(series):
    s=series.astype('string').str.strip().str.replace('\u2212','-',regex=False)
    s=s.mask(s.str.lower().isin(['','na','nan','n/a','none','null','<na>']))
    out=pd.to_numeric(s,errors='raise').astype(float)
    if np.isinf(out).any():raise ValueError(f'{series.name}: infinite values found')
    return out


def run_table03(session,out):
    path=session.path('cmc');out=Path(out);out.mkdir(parents=True,exist_ok=True)
    df=pd.read_csv(path,dtype={'ID':'string'})
    required=['ID','Sex','mapped_clinical_cluster']+[c for c,_ in CONTINUOUS+DRUGS]
    missing=[c for c in required if c not in df]
    if missing:raise KeyError(f'Table3 missing columns: {missing}')
    df['ID']=df.ID.str.strip().str.replace(r'\.0$','',regex=True)
    if len(df)!=832 or df.ID.isna().any() or df.ID.eq('').any() or df.ID.duplicated().any():
        raise ValueError('Expected 832 unique, nonmissing CMC IDs')
    if 'cmc' in session.data and set(df.ID)!=set(session.data['cmc'].ID):
        raise ValueError('Table3 IDs differ from the current CMC Session')
    for c in dict.fromkeys(['Sex','insulin 0']+[c for c,_ in CONTINUOUS+DRUGS]):
        if c in df:df[c]=numeric(df[c])
    df['mapped_clinical_cluster']=df['mapped_clinical_cluster'].astype('string').str.strip().replace({'EHH':'EHHR'})
    if not df.mapped_clinical_cluster.isin(GROUPS).all():raise ValueError('Unknown CMC phenotype')
    if not df.Sex.dropna().isin([1,2]).all():raise ValueError('CMC Sex must be 1=male, 2=female')
    for c,_ in DRUGS:
        if not df[c].dropna().isin([0,1]).all():raise ValueError(f'{c}: expected 0/1 or missing')
    df['group']=df.mapped_clinical_cluster
    counts=df.group.value_counts().reindex(GROUPS)
    if counts.tolist()!=[27, 77, 109, 141, 478]:raise ValueError(f'Final phenotype counts changed: {counts.to_dict()}')
    from common.cmc_policy import apply_homa_policy
    df,homa_audit=apply_homa_policy(df)
    homa_audit.to_csv(out/"CMC_HOMA_eligibility.csv",index=False)
    (out/"HOMA_eligibility_legend.txt").write_text("Recorded HOMA-IR and HOMA-B values are retained irrespective of insulin use. Outcome-specific available observations were used.\n")
    changes=[]
    subsets={'Overall':df,**{g:df.loc[df.group.eq(g)] for g in GROUPS}}
    columns=['Variable','Overall',*GROUPS,'P value'];rows=[];exact=[];tests=[]
    def ptext(p):return 'NE' if pd.isna(p) else '<0.001' if p<.001 else f'{p:.3f}'
    def categorical(c,code,label,overall=True):
        row={'Variable':label}
        contingency=[]
        for g,sub in subsets.items():
            v=sub[c].dropna();n=int(v.eq(code).sum());den=len(v)
            row[g]=f'{n} ({100*n/den:.1f}%)' if den else 'NA'
            exact.append({'variable':c,'category':code,'group':g,'n':den,'count':n,'missing':len(sub)-den,'percent':100*n/den if den else np.nan})
            if g!='Overall':contingency.append([n,den-n])
        observed=np.array(contingency)
        observed=observed[:,observed.sum(axis=0)>0]
        if (observed.sum(axis=1)==0).any():raise ValueError(f'{c}: group has no categorical observations')
        if observed.shape[1]==1:p=1.;emin=float(observed.min())
        else:
            result=chi2_contingency(observed,correction=False);p=float(result[1]);emin=float(result[3].min())
        adjusted_binary=group_test(df,c,'group',GROUPS,rank_transform=False)
        p=adjusted_binary.pvalue
        if not overall:row['Overall']='NA'
        row['P value']=ptext(p);rows.append(row)
        tests.append({'variable':c,'category':code,'test':'Covariate-adjusted linear probability OLS HC3','P':p,'minimum_expected_count':emin})
    rows.append({'Variable':'Number',**{g:str(len(sub)) for g,sub in subsets.items()},'P value':''})
    rows.append({'Variable':'Sex, n (%)'})
    categorical('Sex',1,'Male');categorical('Sex',2,'Female')
    for c,label in CONTINUOUS:
        row={'Variable':label};groups=[]
        for g,sub in subsets.items():
            v=sub[c].dropna();n=len(v)
            row[g]=f'{v.mean():.2f} ± {v.std(ddof=1):.2f}' if n>=2 else 'NA'
            exact.append({'variable':c,'group':g,'n':n,'missing':len(sub)-n,
                          'mean':v.mean() if n else np.nan,'sd':v.std(ddof=1) if n>=2 else np.nan})
            if g!='Overall':groups.append(v.to_numpy())
        # Model helper reports insufficient groups as NE; do not abort the whole table.
        p=group_test(df,c,'group',GROUPS,rank_transform=False).pvalue
        row['P value']=ptext(p);rows.append(row)
        tests.append({'variable':c,'test':'Covariate-adjusted OLS HC3','P':p})
        if c=='OHA_Count':
            for drug,druglabel in DRUGS:categorical(drug,1,druglabel,overall=True)
    tests=annotate_summary(None,tests).to_dict('records')
    # Attach q only to inferential rows, preserving descriptive/header rows.
    inferential=[r for r in rows if 'P value' in r and r.get('Variable')!='Number']
    for row,test in zip(inferential,tests):row['BH q']=ptext(test['BH_q'])
    table=pd.DataFrame(rows).reindex(columns=columns+['BH q']).fillna('')
    table.to_csv(out/'Table03.csv',index=False)
    table.to_csv(out/'Table03_copy_paste.tsv',sep='\t',index=False)
    pd.DataFrame(exact).to_csv(out/'Table03_numeric_with_n.csv',index=False)
    pd.DataFrame(tests).to_csv(out/'Table03_tests_exact.csv',index=False)
    df.to_csv(out/'Table03_analysis_input.csv',index=False)
    legend=MODEL_LEGEND + " Continuous outcomes use OLS HC3; binary categorical outcomes use linear-probability OLS HC3. Descriptive rows have no P value. Means/SD and counts retain observed values."
    (out/'Table03_legend.txt').write_text(legend,encoding='utf-8')
    (out/'Table03.html').write_text('<meta charset="utf-8">'+table.to_html(index=False)+'<p>'+legend+'</p>',encoding='utf-8')
    (out/'INPUT_PROVENANCE.json').write_text(json.dumps({'source':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
        'group_column':'mapped_clinical_cluster','phenotype_counts':counts.to_dict(),'Sex_codes':{'1':'Male','2':'Female'},
        'authorized_corrections':changes,'summary':'available-case mean, sample SD ddof=1'},ensure_ascii=False,indent=2))
    return table

if __name__=='__cgm_panel__':
    display(run_table03(SESSION, OUTDIR))
