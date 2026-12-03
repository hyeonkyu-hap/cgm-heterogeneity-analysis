"""CGM figure updates. Run inside the existing analysis environment.
Never refit DDRTree or infer remission/category labels from glucose values.
"""
from pathlib import Path
import json
import warnings
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.collections import PathCollection
from scipy.stats import rankdata, spearmanr, wilcoxon
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from statsmodels.nonparametric.smoothers_lowess import lowess

mpl.rcParams.update({'pdf.fonttype':42, 'ps.fonttype':42, 'svg.fonttype':'none'})
PHENOTYPE_COLORS = dict(SE='#66c2a5', EHHR='#fc8d62', MH='#8da0cb', HHV='#a6d854', HLV='#e78ac3')
VISIT_COLORS = dict(V1='#4c78a8', V2='#f2c14e', V3='#e45756')
VISIT_MARKERS = dict(V1='o', V2='s', V3='^')
CATEGORY_COLORS = dict(NGT='#66c2a5', preDM='#fc8d62', DM='#8da0cb')
CGM = ['TIR','TITR','TAR','HBGI','TBR','LBGI','CV','MAGE']
CLINICAL = ['FBS','HbA1c','TG','TC','HDL','LDL','SysBP','DiaBP','AST','ALT','Medication_Count','DM_Duration']
BODY = ['BMI','musclemass','bodywater','fatmass','fatpercent','vfa']
CONTRASTS = [('SE','EHHR'), ('SE','MH'), ('HHV','HLV')]
LABELS = dict(FBS='Fasting glucose', HbA1c='HbA1c (%)', TG='Triglycerides', TC='Total cholesterol',
 HDL='HDL cholesterol', LDL='LDL cholesterol', SysBP='Systolic BP', DiaBP='Diastolic BP',
 Medication_Count='DM medication count', DM_Duration='DM duration', musclemass='Muscle mass',
 bodywater='Body water', fatmass='Fat mass', fatpercent='Body fat (%)', vfa='Visceral fat area')

def _require(df, cols):
    if df.columns.duplicated().any(): raise ValueError('Duplicate column names; resolve aliases before analysis.')
    missing = [c for c in cols if c not in df]
    if missing: raise KeyError('Missing columns: '+str(missing)+'. Rename explicitly using your original definitions.')

def _save(fig, outdir, name, table=None, settings=None):
    p=Path(outdir); p.mkdir(parents=True, exist_ok=True)
    for ext in ('pdf','svg','png'): fig.savefig(p/f'{name}.{ext}', bbox_inches='tight', dpi=300)
    if table is not None: table.to_csv(p/f'{name}_stats.csv',index=False)
    if settings is not None: (p/f'{name}_settings.json').write_text(json.dumps(settings,ensure_ascii=False,indent=2),encoding='utf-8')

def _p(v):
    if not np.isfinite(v): return 'NE'
    return '<0.001' if v<.001 else f'={v:.3f}'

def _clean_id(s):
    return s.astype('string').str.strip().str.replace(r'\.0$','',regex=True).replace('',pd.NA)

def _bh_fixed(pvalues):
    p=np.asarray(pvalues,dtype=float); valid=np.isfinite(p)
    # Keep the prespecified family size even when a model is non-estimable.
    q=multipletests(np.where(valid,p,1.),method='fdr_bh')[1]
    q[~valid]=np.nan
    return q

def plot_descriptive_cgm(data, pt_col, outdir, name, normalized=False, frac=.35, it=3):
    """Fig2D, or one Sup9 CGM block. Pass the EXACT original cohort/branch rows."""
    _require(data,[pt_col]+CGM)
    fig,axs=plt.subplots(2,4,figsize=(10,4.7)); rows=[]
    for ax,col in zip(axs.flat,CGM):
        d=data[[pt_col,col]].apply(pd.to_numeric,errors='coerce').replace([np.inf,-np.inf],np.nan).dropna()
        x,y=d[pt_col].to_numpy(),d[col].to_numpy()
        rho=spearmanr(x,y).statistic if len(d)>1 and np.ptp(x)>0 and np.ptp(y)>0 else np.nan
        ax.scatter(x,y,s=5,c='0.25',alpha=.35,rasterized=True,linewidths=0)
        if len(d)>3 and len(np.unique(x))>2:
            fit=lowess(y,x,frac=frac,it=it,return_sorted=True)
            ax.plot(fit[:,0],fit[:,1],color='#d62728',lw=1.8)
        ax.set_title(col); ax.text(.03,.97,f'Spearman ρ={rho:.2f}\nn={len(d)}',va='top',transform=ax.transAxes,fontsize=8)
        ax.spines[['top','right']].set_visible(False)
        rows.append(dict(metric=col,rho=rho,n=len(d)))
    fig.supxlabel('Normalized pathway pseudotime' if normalized else 'Pseudotime')
    fig.tight_layout(); table=pd.DataFrame(rows)
    _save(fig,outdir,name,table,dict(analysis='descriptive only',pt_col=pt_col,LOWESS_frac=frac,LOWESS_it=it,CI=False))
    return fig,table

def plot_fig2e(data, pt_col='Pseudotime', group_col='clinical_cluster', outdir='results/fig2'):
    _require(data,[pt_col,group_col]); fig,ax=plt.subplots(figsize=(4.8,3.4)); rows=[]
    for i,g in enumerate(PHENOTYPE_COLORS):
        y=pd.to_numeric(data.loc[data[group_col].eq(g),pt_col],errors='coerce').replace([np.inf,-np.inf],np.nan).dropna()
        if y.empty: raise ValueError(f'No data for {g}; confirm phenotype column/labels.')
        bp=ax.boxplot([y],positions=[i],widths=.65,patch_artist=True,medianprops={'color':'black'})
        bp['boxes'][0].set_facecolor(PHENOTYPE_COLORS[g]); rows.append(dict(phenotype=g,n=len(y)))
    ax.set_xticks(range(5),list(PHENOTYPE_COLORS)); ax.set_ylabel('Pseudotime'); ax.spines[['top','right']].set_visible(False)
    fig.tight_layout(); _save(fig,outdir,'Fig2E_descriptive',pd.DataFrame(rows),{'inference':'none'})
    return fig

def recolor_fig6b(fig, axes, panel_data, category_col, category_map=None,
                  pt_col='mapped_Pseudotime',outdir='results/fig6',colors=None):
    """Preserves existing lines/CI/statistics. axes={outcome: Axes}; panel_data={outcome: original complete-case DataFrame}.
    Data must be EXACTLY the rows used to draw each original raw scatter, not the whole cohort by guess.
    """
    colors=colors or CATEGORY_COLORS
    prepared={}
    for col,ax in axes.items():
        d=panel_data[col].copy(); _require(d,[pt_col,col,category_col])
        cats=d[category_col].map(category_map) if category_map is not None else d[category_col]
        if cats.isna().any() or not cats.isin(colors).all():
            raise ValueError(f'{col}: missing/unrecognized categories; supply an explicit category_map.')
        xy=d[[pt_col,col]].apply(pd.to_numeric,errors='raise').to_numpy(float)
        if not np.isfinite(xy).all(): raise ValueError(f'{col}: panel_data must already be complete-case.')
        # Require evidence the supplied rows match the existing scatter coordinates.
        scat=[a for a in ax.collections if isinstance(a,PathCollection)]
        old=np.concatenate([np.asarray(a.get_offsets(),dtype=float) for a in scat],axis=0) if scat else np.empty((0,2))
        order=lambda a:a[np.lexsort((a[:,1],a[:,0]))]
        if old.shape != xy.shape or not np.allclose(order(old),order(xy),rtol=1e-5,atol=1e-7):
            raise ValueError(f'{col}: supplied rows differ from existing scatter. Use the original plotting DataFrame; curves were not changed.')
        prepared[col]=(xy,cats.to_numpy(),scat)
    for col,ax in axes.items():
        xy,cats,scat=prepared[col]; lims=(ax.get_xlim(),ax.get_ylim())
        for artist in scat: artist.remove()
        for cat,color in colors.items():
            a=xy[cats==cat]; ax.scatter(a[:,0],a[:,1],s=7,c=color,alpha=.55,linewidths=0,label=f'{cat} (n={len(a)})',rasterized=True)
        ax.set_xlim(lims[0]); ax.set_ylim(lims[1])
        if ax.get_legend() is not None: ax.get_legend().remove()
    next(iter(axes.values())).legend(title='Glycemic category',frameon=False,fontsize=8)
    _save(fig,outdir,'Fig6B_recolored',settings={'refitted':False,'category_col':category_col})
    return fig

def relabel_fig5(fig,outdir='results/fig5',name='Fig5_labels_updated'):
    """For the EXISTING figure object made by the verified raw-median + adjusted-P code only."""
    from matplotlib.text import Text
    for t in fig.findobj(match=Text):
        text=t.get_text()
        text=text.replace('Adjusted P','Covariate-adjusted P').replace('BH-FDR q','BH-adjusted q')
        if text.startswith('Median difference'): text='Unadjusted median difference'+text[len('Median difference'):]
        t.set_text(text)
    _save(fig,outdir,name)
    return fig

def _fit_pair(data,group_col,g1,g2,outcome):
    cov=['Age','Sex']+([] if outcome=='BMI' else ['BMI'])
    d=data.loc[data[group_col].isin([g1,g2]),[group_col,outcome]+cov].copy()
    for c in [outcome,'Age']+([] if outcome=='BMI' else ['BMI']): d[c]=pd.to_numeric(d[c],errors='coerce')
    d=d.replace([np.inf,-np.inf],np.nan).dropna()
    row=dict(group1=g1,group2=g2,outcome=outcome,n=len(d),n1=int(d[group_col].eq(g1).sum()),n2=int(d[group_col].eq(g2).sum()),
             covariates='+'.join(cov),p=np.nan,effect=np.nan,ci_low=np.nan,ci_high=np.nan,status='ok')
    def fail(reason): row.update(status=reason); return row,d
    if min(row['n1'],row['n2'])<2: return fail('NE: fewer than 2 complete cases in a group')
    X=pd.DataFrame({'group2':d[group_col].eq(g2).astype(float),'Age':d.Age},index=d.index)
    if outcome!='BMI': X['BMI']=d.BMI
    X=pd.concat([X,pd.get_dummies(d.Sex.astype(str),prefix='Sex',drop_first=True,dtype=float)],axis=1)
    X=sm.add_constant(X,has_constant='add').astype(float)
    if np.linalg.matrix_rank(X)<X.shape[1] or len(d)<=X.shape[1]+2: return fail('NE: rank-deficient/insufficient design')
    y=d[outcome].to_numpy(float)
    if np.ptp(y)==0: return fail('NE: constant outcome')
    try:
        if outcome=='Medication_Count':
            row['model']='Poisson GLM HC3'; row['effect_measure']='Adjusted count ratio'
            if (y<0).any() or not np.allclose(y,np.round(y)): return fail('NE: medication count is not nonnegative integer')
            if any(d.loc[d[group_col].eq(g),outcome].sum()==0 for g in [g1,g2]):
                return fail('NE: all-zero counts in a group; finite Poisson group coefficient unavailable')
            fit=sm.GLM(y,X,family=sm.families.Poisson()).fit(cov_type='HC3')
            if not fit.converged: return fail('NE: Poisson did not converge')
            transform=np.exp
        else:
            row['model']='Rank-standardized OLS HC3'; row['effect_measure']='Adjusted rank-standardized difference'
            y=rankdata(y,method='average'); y=(y-y.mean())/y.std(ddof=0)
            fit=sm.OLS(y,X).fit(cov_type='HC3'); transform=lambda x:x
        estimate=float(fit.params['group2']); ci=fit.conf_int().loc['group2'].to_numpy(float)
        p=float(fit.pvalues['group2'])
        values=np.r_[transform(estimate),transform(ci),p]
        if not np.isfinite(values).all(): return fail('NE: nonfinite estimate/CI/P')
        row.update(effect=values[0],ci_low=values[1],ci_high=values[2],p=p)
    except (ValueError,np.linalg.LinAlgError) as e: return fail('NE: '+str(e))
    return row,d

def plot_sup6_adjusted(data,group_col='mapped_clinical_cluster',outdir='results/sup6',seed=20261016):
    """Sup6 D-I. Raw complete-case distributions, covariate-adjusted P and BH q.
    Does not alter panels A-C. Requires the original Medication_Count; never derives it.
    """
    _require(data,[group_col,'Age','Sex']+CLINICAL+BODY)
    labels=set(data[group_col].dropna().astype(str)); expected=set(PHENOTYPE_COLORS)
    if not labels.issubset(expected): raise ValueError('Rename phenotype labels explicitly: '+str(labels-expected))
    rows=[]; frames={}
    for family,outcomes in [('clinical',CLINICAL),('body',BODY)]:
        for g1,g2 in CONTRASTS:
            for col in outcomes:
                r,d=_fit_pair(data,group_col,g1,g2,col); r['family']=family; rows.append(r); frames[(g1,g2,col)]=d
    stats=pd.DataFrame(rows)
    for family in ['clinical','body']:
        ix=stats.family.eq(family); stats.loc[ix,'q']=_bh_fixed(stats.loc[ix,'p'])
    p=Path(outdir); p.mkdir(parents=True,exist_ok=True)
    stats.to_csv(p/'Sup6_DI_adjusted_stats.csv',index=False)
    failures=stats.loc[stats.status.ne('ok')]
    if len(failures): warnings.warn('Some models are non-estimable. Plots mark NE; inspect stats CSV. Do not submit before resolving these models.')
    rng=np.random.default_rng(seed); figs={}
    for i,(g1,g2) in enumerate(CONTRASTS):
        for family,outcomes,letter in [('clinical',CLINICAL,'DFH'[i]),('body',BODY,'EGI'[i])]:
            ncols=4 if family=='clinical' else 2
            fig,axs=plt.subplots(3,ncols,figsize=(10 if ncols==4 else 5.5,7.5),squeeze=False)
            for ax,col in zip(axs.flat,outcomes):
                d=frames[(g1,g2,col)]
                row=stats.loc[stats.group1.eq(g1)&stats.group2.eq(g2)&stats.outcome.eq(col)].iloc[0]
                for j,g in enumerate([g1,g2]):
                    vals=d.loc[d[group_col].eq(g),col].to_numpy(float)
                    if not len(vals): continue
                    if len(vals)>1 and np.ptp(vals)>0:
                        v=ax.violinplot([vals],positions=[j],widths=.8,showextrema=False)
                        for b in v['bodies']: b.set_facecolor(PHENOTYPE_COLORS[g]); b.set_edgecolor('0.3'); b.set_alpha(.7)
                    ax.scatter(j+rng.uniform(-.1,.1,len(vals)),vals,s=3,c=PHENOTYPE_COLORS[g],alpha=.25,rasterized=True)
                    ax.plot([j-.11,j+.11],[np.median(vals)]*2,color='black',lw=2)
                ax.set_xticks([0,1],[g1,g2]); ax.set_title(LABELS.get(col,col),fontsize=9)
                label=f'Covariate-adjusted P{_p(row.p)}\nBH q{_p(row.q)}' if row.status=='ok' else 'Model not estimable (NE)'
                ax.text(.02,.98,label,transform=ax.transAxes,ha='left',va='top',fontsize=7)
                ax.margins(y=.25); ax.spines[['top','right']].set_visible(False)
            fig.suptitle(f'{letter}   {g1} vs {g2}',ha='left',x=.02)
            fig.tight_layout(rect=[0,0,1,.96]); name=f'Sup6{letter}_adjusted'
            _save(fig,outdir,name,settings=dict(covariates='Age/Sex/BMI; BMI outcome: Age/Sex',BH_family=36 if family=='clinical' else 18,
                missing_tests='retained in planned BH denominator using P=1 internally; unestimable P/q reported missing',seed=seed))
            figs[letter]=fig
    return figs,stats

def plot_sup10(data,outdir='results/sup10',id_col='original_id',visit_col='visit_serial',
               visit_map=None,colors=None,markers=None,summary='mean',format_ax=None):
    """V1-V3 Wilcoxon, two-sided, zero_method=wilcox, method=auto; BH across 8 metrics.
    V2 is display-only and never a criterion for paired inclusion. Each metric has its own pairs.
    """
    _require(data,[id_col,visit_col]+CGM); d=data.copy()
    d[id_col]=_clean_id(d[id_col])
    if d[id_col].isna().any(): raise ValueError('Missing participant IDs')
    if visit_map is not None: d[visit_col]=d[visit_col].map(visit_map)
    if d[visit_col].isna().any() or not d[visit_col].isin(['V1','V2','V3']).all(): raise ValueError('Provide explicit visit_map for visit labels')
    if d.duplicated([id_col,visit_col]).any(): raise ValueError('Duplicate participant/visit rows; resolve them before analysis')
    colors=colors or VISIT_COLORS; markers=markers or VISIT_MARKERS
    if summary not in ['mean','median']: raise ValueError('summary must be mean or median')
    rows=[]; wides={}
    for col in CGM:
        d[col]=pd.to_numeric(d[col],errors='coerce').replace([np.inf,-np.inf],np.nan)
        w=d.pivot(index=id_col,columns=visit_col,values=col).reindex(columns=['V1','V2','V3'])
        pair=w[['V1','V3']].dropna(); w=w.loc[pair.index]; wides[col]=w
        delta=pair.V3-pair.V1
        if len(pair)==0: pval=np.nan; stat=np.nan
        elif np.all(delta==0): pval=1.; stat=0.
        else:
            test=wilcoxon(pair.V1,pair.V3,alternative='two-sided',zero_method='wilcox',method='auto')
            pval=float(test.pvalue); stat=float(test.statistic)
        rows.append(dict(metric=col,n_pairs=len(pair),n_nonzero=int((delta!=0).sum()),n_V2_display=int(w.V2.notna().sum()),
                         median_delta=float(delta.median()) if len(pair) else np.nan,statistic=stat,p=pval))
    stats=pd.DataFrame(rows); stats['q']=_bh_fixed(stats.p)
    fig,axs=plt.subplots(2,4,figsize=(10,5.8))
    for ax,col in zip(axs.flat,CGM):
        w=wides[col]; row=stats.loc[stats.metric.eq(col)].iloc[0]
        for _,patient in w.iterrows(): ax.plot(range(3),patient.to_numpy(),color='0.7',lw=.6,zorder=1)
        for j,v in enumerate(['V1','V2','V3']): ax.scatter(np.full(len(w),j),w[v],s=13,c=colors[v],marker=markers[v],edgecolors='0.3',linewidths=.3,zorder=2)
        center=w.mean() if summary=='mean' else w.median()
        ax.plot(range(3),center.to_numpy(),color='black',lw=2,marker='D',ms=4,zorder=3)
        ax.set_xticks(range(3),['V1','V2','V3']); ax.set_title(col)
        ax.text(.02,.98,f'V1–V3: P{_p(row.p)}\nBH q{_p(row.q)}; paired n={int(row.n_pairs)}',va='top',transform=ax.transAxes,fontsize=8)
        ax.margins(y=.3); ax.spines[['top','right']].set_visible(False)
        ax.grid(color='0.85', linewidth=.7); ax.set_axisbelow(True)
        if format_ax: format_ax(ax)
    fig.supxlabel('Visit'); fig.tight_layout()
    import scipy
    _save(fig,outdir,'Sup10_V1_V3_BH',stats,dict(test='two-sided paired Wilcoxon',zero_method='wilcox',method='auto',
        scipy_version=scipy.__version__,BH_family=8,summary=summary,V2_required=False,display='V1/V3 paired participants per metric'))
    return fig,stats

def plot_fig6b(data,category_col,category_map=None,pt_col='mapped_Pseudotime',outdir='results/fig6',colors=None):
    """Standalone redraw using the specified additive natural cubic spline model.
    This REFITS the model; exact identity to an older implementation is NOT assumed.
    y ~ centered natural cubic spline(pt, df=3); no covariate adjustment; OLS HC3.
    The curve is an average-covariate (marginal) prediction; CI is pointwise mean CI.
    Four joint spline Wald tests constitute one BH family. No group-specific fits.
    """
    from patsy import dmatrix, build_design_matrices
    from scipy.stats import norm
    outcomes=['FBS','HbA1c','Medication_Count','DM_Duration']
    _require(data,[category_col,pt_col,'Age','Sex','BMI']+outcomes)
    colors=colors or CATEGORY_COLORS
    cats=data[category_col].map(category_map) if category_map is not None else data[category_col]
    if cats.isna().any() or not cats.isin(colors).all(): raise ValueError('Category labels must be NGT/preDM/DM; provide category_map explicitly.')
    work=data.copy(); work['_category']=cats
    rows=[]; curves=[]; fitted={}
    for col in outcomes:
        d=work[[pt_col,col,'_category']].copy().rename(columns={pt_col:'pt'})
        for c in ['pt',col]: d[c]=pd.to_numeric(d[c],errors='coerce')
        d=d.replace([np.inf,-np.inf],np.nan).dropna()
        if d.pt.nunique()<4: raise ValueError(f'{col}: insufficient pseudotime variation')
        X=dmatrix("cr(pt, df=3, constraints='center')",d,return_type='dataframe')
        if np.linalg.matrix_rank(X)<X.shape[1] or len(d)<=X.shape[1]+2: raise ValueError(f'{col}: invalid design matrix')
        fit=sm.OLS(d[col].to_numpy(float),X).fit(cov_type='HC3')
        ix=[i for i,c in enumerate(X.columns) if c.startswith('cr(')]
        R=np.eye(X.shape[1])[ix]; test=fit.wald_test(R,use_f=False,scalar=True)
        grid=np.linspace(d.pt.min(),d.pt.max(),150); pred=[]
        for x in grid:
            new=d.copy(); new['pt']=x
            xx=np.asarray(build_design_matrices([X.design_info],new)[0]).mean(axis=0)
            mu=float(xx@fit.params); se=float(np.sqrt(max(0,xx@np.asarray(fit.cov_params())@xx)))
            pred.append((mu,mu-norm.ppf(.975)*se,mu+norm.ppf(.975)*se))
        pred=np.asarray(pred); fitted[col]=(d,grid,pred)
        rows.append(dict(outcome=col,n=len(d),p=float(test.pvalue),wald_chi2=float(test.statistic),df=len(ix)))
        curves.extend(dict(outcome=col,pseudotime=x,mean=v[0],ci_low=v[1],ci_high=v[2]) for x,v in zip(grid,pred))
    stats=pd.DataFrame(rows); stats['q']=_bh_fixed(stats.p)
    fig,axs=plt.subplots(2,2,figsize=(7,5.8))
    for ax,col in zip(axs.flat,outcomes):
        d,grid,pred=fitted[col]; row=stats.loc[stats.outcome.eq(col)].iloc[0]
        for cat,color in colors.items():
            a=d.loc[d._category.eq(cat)]; ax.scatter(a.pt,a[col],c=color,s=7,alpha=.45,linewidths=0,rasterized=True,label=cat)
        ax.fill_between(grid,pred[:,1],pred[:,2],color='#d62728',alpha=.18)
        ax.plot(grid,pred[:,0],color='#d62728',lw=2)
        ax.set_title(LABELS.get(col,col)); ax.set_xlabel('Mapped pseudotime')
        ax.text(.03,.98,f'P{_p(row.p)}; BH q{_p(row.q)}\nn={int(row.n)}',va='top',transform=ax.transAxes,fontsize=8)
        ax.spines[['top','right']].set_visible(False)
    handles, labels = axs[0,0].get_legend_handles_labels()
    fig.legend(handles, labels, title='Glycemic category', frameon=False, fontsize=8, ncol=3, loc='upper center')
    fig.tight_layout(rect=[0,0,1,.91])
    _save(fig,outdir,'Fig6B_colored_spline',stats,dict(model='OLS; centered natural cubic spline df=3; no covariate adjustment',
        covariance='HC3',test='joint Wald chi-square for three spline terms',BH_family=4,CI='pointwise 95% marginal mean; not prediction interval',refitted=True))
    pd.DataFrame(curves).to_csv(Path(outdir)/'Fig6B_colored_spline_predictions.csv',index=False)
    return fig,stats
