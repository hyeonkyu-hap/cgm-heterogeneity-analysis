from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
"""Tables S5/S6: supplied Word definitions; raw CGM mean, sample SD, ANOVA."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from scipy.stats import f_oneway
METRICS=[('TITR','TITR (%)'),('TIR','TIR (%)'),('TAR','TAR (%)'),('HBGI','HBGI'),('TBR','TBR (%)'),('LBGI','LBGI'),('CV','CV (%)'),('MAGE','MAGE'),('GMI','GMI')]
ALIASES={'TIR':'70_to_180','TAR':'above_180','HBGI':'hbgi','TBR':'below_70','LBGI':'lbgi','CV':'cv_glu','MAGE':'mage'}

def run_cgm_table(session,out,key):
    if key not in ['TableS05','TableS06']:raise ValueError(key)
    path=session.path('cmc');df=pd.read_csv(path,dtype={'ID':'string'})
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    if session.config['input_scales']['cmc']!='raw':raise ValueError('Tables S5/S6 require the configured raw CMC input')
    df.ID=df.ID.str.strip().str.replace(r'\.0$','',regex=True)
    if len(df)!=832 or df.ID.isna().any() or df.ID.eq('').any() or df.ID.duplicated().any():raise ValueError('Expected 832 unique CMC IDs')
    for col,_ in METRICS:
        candidates=[c for c in dict.fromkeys([col,ALIASES.get(col,col)]) if c in df]
        if not candidates:raise KeyError('Missing stored metric '+col)
        val=pd.to_numeric(df[candidates[0]],errors='raise')
        for candidate in candidates[1:]:
            if not np.allclose(val,pd.to_numeric(df[candidate],errors='raise'),equal_nan=True):raise ValueError('Conflicting raw aliases for '+col)
        if np.isinf(val).any() or val.dropna().lt(0).any():raise ValueError('Invalid raw values in '+col)
        df[col]=val
    for c in ['TITR','TIR','TAR','TBR']:
        if df[c].dropna().gt(100.01).any():raise ValueError('Invalid percentage in '+c)
    total=df[['TIR','TAR','TBR']].sum(axis=1,min_count=3).dropna()
    if total.empty or not np.allclose(total,100,atol=.15,rtol=0):raise ValueError('Raw TIR+TAR+TBR check failed')
    if key=='TableS05':
        order=['NGT','preDM','DM'];groupcol='DM_Type';g=pd.to_numeric(df[groupcol],errors='raise')
        if not g.isin([1,2,3]).all():raise ValueError('Unknown clinical status: 1=NGT, 3=preDM, 2=DM')
        df['group']=g.map({1:'NGT',3:'preDM',2:'DM'});expected=[45,122,665]
    else:
        order=['SE','EHHR','MH','HHV','HLV'];groupcol='mapped_clinical_cluster'
        df['group']=df[groupcol].astype('string').str.strip().replace({'EHH':'EHHR'});expected=[27, 77, 109, 141, 478]
        if not df.group.isin(order).all():raise ValueError('Unknown phenotype')
    counts=df.group.value_counts().reindex(order,fill_value=0)
    if counts.tolist()!=expected:raise ValueError('Input group version differs: '+str(counts.to_dict()))
    rows=[];exact=[];tests=[]
    for col,label in METRICS:
        row={'Variable':label};values=[]
        for group in ['Overall',*order]:
            part=df if group=='Overall' else df.loc[df.group.eq(group)]
            v=part[col].dropna()
            row[group]=f'{v.mean():.2f} ± {v.std(ddof=1):.2f}' if len(v)>=2 else 'NA'
            exact.append(dict(variable=col,group=group,n=len(v),missing=len(part)-len(v),mean=v.mean(),sd=v.std(ddof=1)))
            if group!='Overall':values.append(v.to_numpy())
        if any(len(v)<2 for v in values):raise ValueError('Insufficient observations for '+col+' ANOVA')
        adjusted=group_test(df,col,'group',order,rank_transform=False)
        p=adjusted.pvalue;stat=adjusted.statistic
        row['P value']='NE' if not np.isfinite(p) else '<0.001' if p<.001 else f'{p:.3f}';rows.append(row)
        tests.append(dict(variable=col,test='Covariate-adjusted OLS HC3',Wald=stat,P=p,model_n=adjusted.n,status=adjusted.status))
    tests=annotate_summary(None,tests).to_dict('records')
    for row,test in zip(rows,tests):row['BH q']='NE' if not np.isfinite(test['BH_q']) else f"{test['BH_q']:.3g}"
    table=pd.DataFrame(rows)
    legend=MODEL_LEGEND + " Raw CGM summaries are mean ± sample SD. Inferential models are OLS HC3 on the stored raw outcome."
    table.to_csv(out/(key+'.csv'),index=False);table.to_csv(out/(key+'_copy_paste.tsv'),sep='\t',index=False)
    pd.DataFrame(exact).to_csv(out/(key+'_numeric_with_n.csv'),index=False)
    pd.DataFrame(tests).to_csv(out/(key+'_tests_exact.csv'),index=False)
    df[['ID','group',*[c for c,_ in METRICS]]].to_csv(out/(key+'_analysis_input.csv'),index=False)
    (out/(key+'_legend.txt')).write_text(legend,encoding='utf-8')
    (out/(key+'.html')).write_text('<meta charset="utf-8"><h2>'+key+'</h2>'+table.to_html(index=False)+'<p>'+legend+'</p>',encoding='utf-8')
    (out/'INPUT_PROVENANCE.json').write_text(json.dumps(dict(source=str(path),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),group_column=groupcol,group_counts=counts.to_dict(),metrics=[c for c,_ in METRICS]),indent=2))
    print('Saved:',out/(key+'.html'))
    return table
