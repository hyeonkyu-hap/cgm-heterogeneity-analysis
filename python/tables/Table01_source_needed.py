# Used by manuscript/response entries: Table01
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Table01 | KP-CGM baseline: number, gender (1 male / 2 female), age, BMI
# Response: No verified counterpart
# Shared execution group: Table01 (same run may contain DIFFERENT panels)
# Input keys: kp
# Edit / trace: session.trace("Table01")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
"""Manuscript descriptive tables. No mapping, model fit or clinical filtering.

Table 1: number, sex (GENDER 1=male/2=female), age, BMI.
Table S1: eight selected raw CGM metrics, mean and sample SD (ddof=1).
Each output includes unrounded values, available n and input provenance.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

METRICS = ['TITR', 'TIR', 'TAR', 'HBGI', 'TBR', 'LBGI', 'CV', 'MAGE']
ALIASES = dict(zip(METRICS, ['TITR', '70_to_180', 'above_180', 'hbgi',
                            'below_70', 'lbgi', 'cv_glu', 'mage']))
LABELS = {k: k + (' (%)' if k in ['TITR','TIR','TAR','TBR','CV'] else
                 ' (mg/dL)' if k == 'MAGE' else '') for k in METRICS}


def numeric(values):
    text = values.astype('string').str.strip().str.replace('\u2212','-',regex=False)
    missing = text.str.lower().isin(['','na','nan','n/a','none','null','<na>'])
    out = pd.to_numeric(text.mask(missing), errors='raise').astype(float)
    if np.isinf(out).any():
        raise ValueError('Infinite numeric value; resolve in the input file.')
    return out


def column(df, configured, candidates):
    names = [configured] if configured else [c for c in candidates if c in df]
    if not names or names[0] not in df:
        raise KeyError('Missing column: ' + str(configured or candidates))
    first = names[0]
    for other in names[1:]:
        if not np.allclose(numeric(df[first]), numeric(df[other]), equal_nan=True):
            raise ValueError(f'Conflicting columns {names}; set kp_columns explicitly.')
    return first


def load_kp(session, out):
    p = session.path('kp')
    cols = session.config.get('kp_columns', {})
    header = pd.read_csv(p, nrows=0)
    id_col = cols.get('id') or next((c for c in ['id','ID'] if c in header), None)
    if not id_col:
        raise KeyError('KP participant ID is required. Set kp_columns.id.')
    df = pd.read_csv(p, dtype={id_col:'string'})
    ids = df[id_col].str.strip().str.replace(r'\.0$','',regex=True)
    if ids.isna().any() or ids.eq('').any() or ids.duplicated().any():
        raise ValueError('KP IDs must be complete and unique.')
    if len(df) != 7671:
        raise ValueError(f'KP tables require the final 7,671 participants; got {len(df)}.')
    # If the fixed reference is loaded, enforce the same membership (not only n).
    if 'ref' in session.data and set(ids) != set(session.data['ref']['id']):
        raise ValueError('KP table IDs differ from the loaded final reference IDs.')
    out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame({'id':ids}).to_csv(out/'included_IDs.csv',index=False)
    (out/'INPUT_PROVENANCE.json').write_text(json.dumps({
        'source':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),
        'n':len(df),'id_column':id_col,'aggregation':'available observations; ddof=1',
        'gender_codes':{'1':'male','2':'female'},
        'kp_columns':cols},ensure_ascii=False,indent=2))
    return df, cols


def save_table(rows, exact, out, name, legend):
    result = pd.DataFrame(rows,columns=['Variable','Overall'])
    result.to_csv(out/f'{name}.csv',index=False)
    result.to_csv(out/f'{name}_copy_paste.tsv',index=False,sep='\t')
    pd.DataFrame(exact).to_csv(out/f'{name}_numeric.csv',index=False)
    (out/f'{name}_legend.txt').write_text(legend,encoding='utf-8')
    # HTML opens in a browser and can be pasted as a table into Word.
    (out/f'{name}.html').write_text(
        '<meta charset="utf-8">'+result.to_html(index=False,border=1)+
        '<p>'+legend+'</p>',encoding='utf-8')
    return result


def table1(session, out):
    out=Path(out);df,cols=load_kp(session,out)
    sexcol=column(df,cols.get('gender','GENDER'),['GENDER'])
    sex=numeric(df[sexcol])
    if not sex.dropna().isin([1,2]).all():
        raise ValueError('KP GENDER must be 1=male, 2=female or missing.')
    nsex=int(sex.notna().sum())
    if nsex == 0: raise ValueError('No known gender values.')
    rows=[('Number',str(len(df))),('Sex, n (%)','')]
    exact=[]
    for code,label in [(1,'Male'),(2,'Female')]:
        n=int(sex.eq(code).sum());pct=100*n/nsex
        rows.append((label,f'{n} ({pct:.1f}%)'))
        exact.append({'variable':label,'source_column':sexcol,'n':n,
                      'denominator':nsex,'percent':pct,'missing':int(sex.isna().sum())})
    if sex.isna().any(): rows.append(('Sex missing, n',str(int(sex.isna().sum()))))
    for key,candidates,label in [('age',['Age','AGE','age'],'Age, years'),
                                  ('bmi',['BMI','bmi'],'BMI (kg/m²)')]:
        c=column(df,cols.get(key),candidates);v=numeric(df[c]).dropna()
        if len(v)<2: raise ValueError(f'{c}: need at least two values for SD.')
        rows.append((label,f'{v.mean():.2f} ± {v.std(ddof=1):.2f}'))
        exact.append({'variable':label,'source_column':c,'n':len(v),
                      'mean':v.mean(),'sd':v.std(ddof=1),'missing':len(df)-len(v)})
    return save_table(rows,exact,out,'Table01',
        'Data are presented as mean ± sample standard deviation or n (%). '
        'Gender was coded as 1 for male and 2 for female. Percentages use '
        'participants with recorded gender as the denominator. Continuous summaries '
        'use available observations; variable-specific n is provided in the numeric file.')


def table_s1(session,out):
    out=Path(out);df,cols=load_kp(session,out)
    rows=[];exact=[];values={}
    for m in METRICS:
        alias=ALIASES[m]
        raw=list(dict.fromkeys([m+'_raw',alias+'_raw']))
        raw=[x for x in raw if x in df]
        candidates=raw or list(dict.fromkeys([m,alias]))
        c=column(df,cols.get(m),candidates)
        v=numeric(df[c]);values[m]=v
        if v.dropna().lt(0).any(): raise ValueError(f'{m}: negative raw CGM value.')
        if m in ['TITR','TIR','TAR','TBR'] and v.dropna().gt(100.01).any():
            raise ValueError(f'{m}: invalid percent.')
        good=v.dropna()
        if len(good)<2: raise ValueError(f'{m}: need at least two values for SD.')
        rows.append((LABELS[m],f'{good.mean():.2f} ± {good.std(ddof=1):.2f}'))
        exact.append({'variable':m,'source_column':c,'n':len(good),
                      'mean':good.mean(),'sd':good.std(ddof=1),'missing':len(v)-len(good)})
    total=pd.DataFrame(values)[['TIR','TAR','TBR']].sum(axis=1,min_count=3).dropna()
    if total.empty or not np.allclose(total,100,rtol=0,atol=.15):
        raise ValueError('TIR+TAR+TBR do not sum to 100. Use RAW metrics, not model/log values.')
    if session.config.get('kp_metric_scale','raw') != 'raw':
        raise ValueError('Table S1 requires verified raw input metrics.')
    return save_table(rows,exact,out,'TableS01',
        'The eight selected CGM metrics in the final KP-CGM cohort (n = 7,671) '
        'are summarized in their original units as mean ± sample standard deviation '
        '(ddof = 1), using available observations for each metric. '
        'No hypothesis testing or multiple-testing correction was performed. '
        'GMI is not part of the eight-metric panel and is not included in this version.')


if __name__ == "__cgm_panel__":
    display(table1(SESSION, OUTDIR))
