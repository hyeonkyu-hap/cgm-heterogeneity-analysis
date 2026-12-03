"""CMC final covariate policy: preserve measurements; adjust models, then multiplicity.
HC3 is retained. Undefined HC3 / nonestimable models return NE, never alternate P values.
"""
from pathlib import Path
from types import SimpleNamespace
import contextvars,json
import numpy as np
import pandas as pd
import statsmodels.api as sm
from patsy import dmatrix,build_design_matrices
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests
MEDS=['Metformin','Dppiv','SU','SGLT2i','TZD','Insulin_Code_yes']
BASE=['Age','Sex','BMI']
_AUDIT=contextvars.ContextVar('cmc_adjustment_audit',default=None)

def set_audit_dir(out):
    p=Path(out);p.mkdir(parents=True,exist_ok=True);f=p/'covariate_model_audit.jsonl';f.write_text('');_AUDIT.set(f)

def record(row):
    p=_AUDIT.get()
    if p is not None:
        with p.open('a') as f:f.write(json.dumps(row,default=str,ensure_ascii=False)+'\n')

def num(s):
    x=s.astype('string').str.strip().str.replace('−','-',regex=False)
    x=x.mask(x.str.lower().isin(['','nan','na','n/a','none','null','<na>']))
    return pd.to_numeric(x,errors='raise').astype(float).replace([np.inf,-np.inf],np.nan)

def bh(p,method='fdr_bh'):
    p=np.asarray(p,float);valid=np.isfinite(p);out=np.full(len(p),np.nan)
    if len(p):out[valid]=multipletests(np.where(valid,p,1.),method=method)[1][valid]
    return out

def covariates(outcome,extra=()):
    # CMC_MINIMAL_MEDICATION_V4: explicit reviewer drug models are defined separately.
    body={'BMI','musclemass','bodywater','fatmass','fatpercent','vfa'}
    base=['Age','Sex'] if outcome in body else ['Age','Sex','BMI']
    return list(dict.fromkeys(c for c in base+list(extra) if c!=outcome))

def clean(data,outcome,extra):
    cov=covariates(outcome);cols=list(dict.fromkeys([outcome,*extra,*cov]))
    missing=set(cols)-set(data.columns)
    if missing:raise KeyError('Adjustment inputs missing: '+str(sorted(missing)))
    d=data[cols].copy()
    for c in [outcome,*[x for x in cov if x!='Sex']]:d[c]=num(d[c])
    for c in MEDS:
        if c in d and c!=outcome and not d[c].dropna().isin([0,1]).all():raise ValueError(c+' must be coded 0/1')
    if 'Sex' in cov:d['Sex']=d.Sex.astype('string').str.strip().replace('',pd.NA)
    d=d.dropna(subset=cols).copy()
    return d,cov

def cov_design(d,cov):
    parts=[];omitted=[]
    for c in cov:
        if d[c].nunique()<2:omitted.append(c+' (constant in this analysis)');continue
        if c=='Sex':parts.append(pd.get_dummies(d[c].astype(str),prefix='Sex',drop_first=True,dtype=float))
        else:parts.append(d[[c]].astype(float))
    return (pd.concat(parts,axis=1) if parts else pd.DataFrame(index=d.index)),omitted

def ols_hc3(y,X,context=''):
    X=X.astype(float);a=np.asarray(X);y=np.asarray(y,float)
    fit=sm.OLS(y,X).fit();rank=int(np.linalg.matrix_rank(a));h=np.einsum('ij,ji->i',a,np.linalg.pinv(a))
    status='ok'
    if len(y)<=a.shape[1]+2:status='NE: insufficient residual degrees of freedom'
    elif rank<a.shape[1]:status='NE: rank-deficient design'
    elif np.any(h>=1-1e-10):status='NE: HC3 undefined for leverage-one observations'
    elif np.ptp(y)>0 and np.max(np.abs(fit.resid))<1e-10*max(1.,np.max(abs(y))):status='NE: outcome fully determined by covariates'
    if status=='ok':fit=sm.OLS(y,X).fit(cov_type='HC3',use_t=False)
    else:
        fit._results.cov_params_default=np.full((a.shape[1],a.shape[1]),np.nan)
        fit._results.cov_type='HC3_not_estimable';fit._results.use_t=False;fit._results._cache.clear()
    fit.adjustment_status=status
    fit.adjustment_diagnostics={'context':context,'n_model':len(y),'rank':rank,'columns':list(X.columns),'max_leverage':float(h.max()) if len(h) else None,'leverage_one_n':int((h>=1-1e-10).sum()),'status':status,'covariance':'HC3'}
    record(fit.adjustment_diagnostics)
    return fit

def wald(fit,R):
    if getattr(fit,'adjustment_status','ok')!='ok':return SimpleNamespace(statistic=np.nan,pvalue=np.nan)
    try:return fit.wald_test(R,use_f=False,scalar=True)
    except (ValueError,np.linalg.LinAlgError):return SimpleNamespace(statistic=np.nan,pvalue=np.nan)

def group_design(data,group,outcome,levels=None):
    data=data.copy()
    if levels is not None:data=data.loc[data[group].astype(str).isin([str(x) for x in levels])]
    d,cov=clean(data,outcome,[group]);d[group]=d[group].astype(str)
    levels=list(dict.fromkeys(str(x) for x in (levels if levels is not None else sorted(d[group].unique()))))
    group_values=pd.Categorical(d[group],categories=levels)
    G=pd.get_dummies(group_values,prefix='group',drop_first=True,dtype=float);G.index=d.index
    C,omitted=cov_design(d,cov);X=sm.add_constant(pd.concat([G,C],axis=1),has_constant='add').astype(float)
    return d,X,cov,list(G.columns),omitted

def group_test(data,outcome,group,levels=None,rank_transform=True,min_n=2):
    d,X,cov,terms,omitted=group_design(data,group,outcome,levels)
    counts=d[group].value_counts().to_dict();status='ok';stat=p=np.nan;n=len(d)
    if len(counts)<2 or not terms or min(counts.values())<min_n:status='NE: fewer than two eligible groups or insufficient group size'
    elif d[outcome].nunique()<2:p=1.;stat=0.;status='constant outcome'
    else:
        y=d[outcome].to_numpy(float)
        if rank_transform:y=rankdata(y);y=(y-y.mean())/y.std(ddof=0)
        fit=ols_hc3(y,X,f'{outcome} by {group}');status=fit.adjustment_status
        R=np.eye(X.shape[1])[[X.columns.get_loc(c) for c in terms]];test=wald(fit,R);stat=float(test.statistic);p=float(test.pvalue)
    row={'outcome':outcome,'group':group,'n_model':n,'group_n_model':counts,'covariates':cov,'constant_covariates_omitted':omitted,'status':status,'statistic':stat,'P':p,'model':'rank-standardized OLS HC3' if rank_transform else 'OLS HC3'};record(row)
    return SimpleNamespace(statistic=stat,pvalue=p,status=status,n=n,covariates=cov,group_counts=counts)

def pair_design(data,group_col,group1,group2,outcome):
    d,X,cov,terms,omitted=group_design(data,group_col,outcome,[group1,group2])
    if len(terms)!=1:raise ValueError('Expected two groups')
    X=X.rename(columns={terms[0]:'group2'});d['group2']=d[group_col].eq(str(group2)).astype(float)
    record({'context':'pairwise design','outcome':outcome,'groups':[group1,group2],'n_model':len(d),'covariates':cov,'constant_covariates_omitted':omitted})
    return d,X,cov

def fit_trend(data,metric,pt):
    d,cov=clean(data,metric,[pt]);d[pt]=num(d[pt]);d=d.dropna().copy();d['y']=d[metric];d['pt']=d[pt]
    if len(d)<20 or d.pt.nunique()<5:raise ValueError(f'{metric}/{pt}: insufficient data for spline')
    C,omitted=cov_design(d,cov)
    formula="cr(pt, df=3, constraints='center')"+''.join(' + Q('+repr(c)+')' for c in C.columns)
    design=d[['pt']].copy()
    for c in C:design[c]=C[c]
    X=dmatrix(formula,design,return_type='dataframe');fit=ols_hc3(d.y,X,f'{metric}/{pt}')
    terms=[i for i,c in enumerate(X.columns) if c.startswith('cr(')];test=wald(fit,np.eye(X.shape[1])[terms])
    grid=np.linspace(d.pt.min(),d.pt.max(),200);avg=[]
    for t in grid:
        new=design.copy();new['pt']=t;avg.append(np.asarray(build_design_matrices([X.design_info],new)[0]).mean(axis=0))
    avg=np.asarray(avg);mean=avg@np.asarray(fit.params);covariance=np.asarray(fit.cov_params());se=np.sqrt(np.maximum(np.einsum('ij,jk,ik->i',avg,covariance,avg),0))
    # FIG6_ESTIMABLE_MEAN_V2: rank-deficient coefficients do not always preclude prediction.
    _projection = avg @ np.linalg.pinv(np.asarray(X, dtype=float)) @ np.asarray(X, dtype=float)
    _prediction_error = np.linalg.norm(avg - _projection, axis=1)
    _prediction_scale = np.maximum(1.0, np.linalg.norm(avg, axis=1))
    _estimable = _prediction_error <= 1e-8 * _prediction_scale
    mean[~_estimable] = np.nan
    record({'context': str(metric)+'/'+str(pt), 'prediction_check':'row-space estimability',
            'estimable_grid_points':int(_estimable.sum()), 'grid_points':len(_estimable),
            'inference_status':fit.adjustment_status, 'P_unchanged':True})
    curve=pd.DataFrame({'pseudotime':grid,'mean':mean,'ci_low':mean-1.959963984540054*se,'ci_high':mean+1.959963984540054*se})
    return {'n':len(d),'P':float(test.pvalue),'data':d,'curve':curve,'status':fit.adjustment_status,'covariates':cov,'constant_covariates_omitted':omitted}

def adjusted_pair(data,group_col,group1,group2,outcome):
    d,X,cov=pair_design(data,group_col,group1,group2,outcome)
    result={'model':'Rank-standardized OLS with HC3 SE','effect_measure':'Adjusted rank-standardized difference','adjusted_effect':np.nan,'adjusted_se':np.nan,'adjusted_ci_low':np.nan,'adjusted_ci_high':np.nan,'adjusted_p':np.nan,'n':len(d),'covariates':', '.join(cov),'status':'ok'}
    if len(d)<10 or d[outcome].nunique()<2:
        result['status']='NE: insufficient observations or constant outcome';record(result);return result
    y=rankdata(d[outcome]);y=(y-y.mean())/y.std(ddof=0);fit=ols_hc3(y,X,outcome+' pairwise')
    ci=fit.conf_int().loc['group2'];result.update(adjusted_effect=float(fit.params['group2']),adjusted_se=float(fit.bse['group2']),adjusted_ci_low=float(ci.iloc[0]),adjusted_ci_high=float(ci.iloc[1]),adjusted_p=float(fit.pvalues['group2']),status=fit.adjustment_status)
    record(result);return result

def adjusted_external_pair(data,group_col,g1,g2,outcome):
    result=adjusted_pair(data,group_col,g1,g2,outcome);d,X,cov=pair_design(data,group_col,g1,g2,outcome)
    row=dict(group1=g1,group2=g2,outcome=outcome,n=len(d),n1=int(d[group_col].eq(str(g1)).sum()),n2=int(d[group_col].eq(str(g2)).sum()),covariates='+'.join(cov),p=result['adjusted_p'],effect=result['adjusted_effect'],ci_low=result['adjusted_ci_low'],ci_high=result['adjusted_ci_high'],status=result['status'],model=result['model'],effect_measure=result['effect_measure'])
    return row,d

MODEL_LEGEND='Continuous/categorical CMC models use age, sex and BMI unless stated otherwise. Body composition (BMI, muscle mass, body water, fat mass, body fat percentage and VFA) uses age and sex only. An outcome is never its own covariate. General models have no medication covariates. Explicit reviewer medication sensitivity models retain their specified medications. Raw summaries are observed values, not adjusted measurements. HC3 inference and original multiplicity families are retained; unavailable tests are NE. q values correct adjusted P values for multiplicity. Stored values and missingness are not changed.'

def annotate_summary(table,tests):
    tests=pd.DataFrame(tests);unique=tests.drop_duplicates('variable').copy()
    unique['BH_q']=np.nan
    eligible=~unique['test'].str.contains('descriptive',case=False,na=False) if 'test' in unique else pd.Series(True,index=unique.index)
    unique.loc[eligible,'BH_q']=bh(unique.loc[eligible,'P'].to_numpy())
    q=unique.set_index('variable').BH_q
    tests['BH_q']=tests.variable.map(q)
    return tests


def plot_adjusted_trends(df,pt_col,features,figdir,prefix,ncols=4,figsize=None,title_map=None,scatter_size=7,scatter_alpha=.4,**kwargs):
    import matplotlib.pyplot as plt
    from common.publication_style import save_figure
    features=[f for f in features if f in df]
    if not features:return pd.DataFrame()
    fits={f:fit_trend(df,f,pt_col) for f in features}
    stats=pd.DataFrame([dict(feature=f,n=v['n'],adjusted_P=v['P'],status=v['status']) for f,v in fits.items()]);stats['BH_q']=bh(stats.adjusted_P)
    fig,axes=plt.subplots(int(np.ceil(len(features)/ncols)),ncols,figsize=figsize or (3*ncols,3*np.ceil(len(features)/ncols)),squeeze=False)
    for ax,f in zip(axes.flat,features):
        result=fits[f];d=result['data'];c=result['curve'];row=stats.loc[stats.feature.eq(f)].iloc[0]
        ax.scatter(d.pt,d.y,s=scatter_size,alpha=scatter_alpha,color='#777777',edgecolors='none',rasterized=True)
        ax.plot(c.pseudotime,c['mean'],color='#d62728');ax.fill_between(c.pseudotime,c.ci_low,c.ci_high,color='#d62728',alpha=.18)
        p='NE' if not np.isfinite(row.adjusted_P) else f'{row.adjusted_P:.3g}';q='NE' if not np.isfinite(row.BH_q) else f'{row.BH_q:.3g}'
        ax.set_title((title_map or {}).get(f,f));ax.set_xlabel('Mapped pseudotime');ax.text(.02,.98,f'Adjusted P={p}; BH q={q}\nn={int(row.n)}',transform=ax.transAxes,va='top',fontsize=8)
    for ax in list(axes.flat)[len(features):]:ax.set_visible(False)
    fig.tight_layout();out=Path(figdir);out.mkdir(parents=True,exist_ok=True)
    stats.to_csv(out/(prefix+'_adjusted_statistics.csv'),index=False)
    (out/(prefix+'_legend.txt')).write_text(MODEL_LEGEND+' Natural cubic spline with 3 df; raw untrimmed observations and marginal adjusted curve.')
    for ext in ['pdf','png']:save_figure(fig,out/(prefix+'.'+ext),bbox_inches='tight')
    plt.show();plt.close(fig);return stats

# BODY_NO_BMI_LEGEND_V1

