"""Restore the author's archived HbA1c-only labels and independently verified paired analyses."""
from pathlib import Path
import json,hashlib,re
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests
VISITS=['V1','V2','V3']
ORDER=['SE','EHHR','MH','HHV','HLV']
FIELD='Remission_HbA1c_calc'
METRICS={'TIR':'70_to_180','TITR':'TITR','TAR':'above_180','HBGI':'hbgi','TBR':'below_70','LBGI':'lbgi','CV':'cv_glu','MAGE':'mage'}

def id_key(value):
    if pd.isna(value):raise ValueError('Missing CREDO ID')
    m=re.fullmatch(r'(?:K)?(\d+)(?:\.0+)?',str(value).strip(),re.I)
    if not m:raise ValueError('Unsupported CREDO ID encoding: '+str(value))
    return str(int(m.group(1)))

def prepare(followup):
    f=followup.copy();f['original_id']=f.original_id.astype('string').str.strip();f['_key']=f.original_id.map(id_key)
    f['visit_serial']=f.visit_serial.astype(str).str.strip().str.upper()
    if f.groupby('_key').original_id.nunique().gt(1).any():raise ValueError('Ambiguous ID normalization')
    if f.duplicated(['_key','visit_serial']).any():raise ValueError('Duplicate CREDO ID/visit')
    if len(f)!=72 or f._key.nunique()!=24 or not f.visit_serial.isin(VISITS).all() or not f.groupby('_key').visit_serial.nunique().eq(3).all():
        raise ValueError('Expected 24 participants with V1/V2/V3: no filtering or imputation')
    return f

def binary(series):
    x=series.astype('string').str.strip().str.lower().replace({'true':'1','false':'0','1.0':'1','0.0':'0'})
    if x.isna().any() or not x.isin(['0','1']).all():raise ValueError('HbA1c remission labels must be complete 0/1')
    return x.eq('1')

def archived_hba1c(followup,outdir,session):
    f=prepare(followup);p=session.path('credo_hba1c_labels');r=pd.read_csv(p,dtype={'original_id':str})
    r['_key']=r.original_id.map(id_key)
    if r._key.duplicated().any() or set(r._key)!=set(f._key):raise ValueError('Archived HbA1c labels and current follow-up IDs differ')
    r[FIELD]=binary(r[FIELD]);labels=r.set_index('_key')[FIELD]
    if int(labels.sum())!=18:raise ValueError('Archived HbA1c-only label file changed; expected 18/6')
    expected=f._key.map(labels)
    if FIELD in f:
        valid=f[FIELD].notna()
        if valid.any() and not binary(f.loc[valid,FIELD]).eq(expected[valid]).all():raise ValueError('Current HbA1c labels conflict with uploaded HbA1c-only archive')
    for c in ['HbA1c','HBA1C','HbA1c (%)']:
        if c in f:
            selected=f.visit_serial.eq('V3') & f[c].notna();v=pd.to_numeric(f.loc[selected,c],errors='raise')
            if not np.isfinite(v).all() or not v.between(2,25).all() or not v.lt(6.5).eq(expected[selected]).all():raise ValueError('V3 measured HbA1c conflicts with archived HbA1c-only labels')
    # If the configured original workbook is present, retain the existing cross-check.
    external=session.config.get('inputs',{}).get('credo_ogtt')
    if external and session.resolve(external).is_file():
        from common.remission_hba1c import read_original_12wk
        ids=pd.Index(f.original_id.drop_duplicates(),name='original_id')
        measured,_=read_original_12wk(session.resolve(external),ids)
        exp=pd.Series([labels[id_key(x)] for x in ids],index=ids)
        if not measured.lt(6.5).eq(exp).all():raise ValueError('Configured original HbA1c source conflicts with the uploaded labels')
    result=f[['original_id','_key']].drop_duplicates().copy();result[FIELD]=result._key.map(labels);result=result[['original_id',FIELD]]
    out=Path(outdir);out.mkdir(parents=True,exist_ok=True)
    result.assign(definition='Stored author-provided 12-week HbA1c < 6.5% classification',source=str(p)).to_csv(out/'HbA1c_remission_input_audit.csv',index=False)
    (out/'HbA1c_remission_source.json').write_text(json.dumps({'source':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'source_column':'Remission_HbA1c_only','participants':24,'remission':18,'non_remission':6,'HbA1c_values_inferred':False},indent=2))
    return result

def audit_archive(followup,session,outdir,kind):
    f=prepare(followup);p=session.path('followup_redraw_archive');r=prepare(pd.read_csv(p,dtype={'original_id':str}))
    a=f.set_index(['_key','visit_serial']);b=r.set_index(['_key','visit_serial'])
    if set(a.index)!=set(b.index):raise ValueError('Current follow-up and final redraw archive have different ID/visit sets')
    b=b.reindex(a.index);cols=['mapped_Pseudotime','mapped_clinical_cluster'] if kind=='mapped' else list(METRICS.values())
    rows=[]
    for c in cols:
        if c=='mapped_clinical_cluster':same=a[c].astype(str).replace({'EHH':'EHHR'}).eq(b[c].astype(str).replace({'EHH':'EHHR'})).to_numpy();diff=np.nan
        else:
            # Workbench supplies raw canonical aliases; archived *_raw columns take precedence.
            bc=c+'_raw' if kind=='raw' and c+'_raw' in b else c
            x=pd.to_numeric(a[c],errors='raise').to_numpy(float);y=pd.to_numeric(b[bc],errors='raise').to_numpy(float)
            same=np.isclose(x,y,atol=1e-8,rtol=0,equal_nan=False);diff=float(np.max(np.abs(x-y)))
        rows.append({'column':c,'different_rows':int((~same).sum()),'max_abs_difference':diff})
    out=Path(outdir);out.mkdir(parents=True,exist_ok=True);pd.DataFrame(rows).to_csv(out/f'current_vs_final_archive_{kind}.csv',index=False)
    if any(row['different_rows'] for row in rows):
        raise ValueError('Current follow-up values differ from the author-provided final plot data. No coordinates or raw values were overwritten. See '+str(out/f'current_vs_final_archive_{kind}.csv'))
    return f

def exact_signed_rank(delta):
    """Exact two-sided sign permutation of nonzero signed ranks, ties retained.
    Dynamic programming counts all 2**n sign assignments; ranks x2 are integers.
    Equivalent full enumeration avoids Monte Carlo for the 24-person Sup10A.
    """
    d=np.round(np.asarray(delta,dtype=float),12);d=d[d!=0]
    if not len(d):return 0.0,1.0,0
    weights=np.rint(rankdata(np.abs(d),method='average')*2).astype(int)
    total=int(weights.sum());dist=np.zeros(total+1,dtype=np.int64);dist[0]=1
    for w in weights:dist[w:]+=dist[:-w].copy()
    positive=int(weights[d>0].sum());minimum=min(positive,total-positive)
    tail=int(dist[:minimum+1].sum())
    return minimum/2,min(1.0,2*tail/(2**len(d))),len(d)

def raw_statistics(followup):
    f=prepare(followup);rows=[]
    for metric,col in METRICS.items():
        f[col]=pd.to_numeric(f[col],errors='raise')
        w=f.pivot(index='_key',columns='visit_serial',values=col).reindex(columns=VISITS)
        pair=w[['V1','V3']].replace([np.inf,-np.inf],np.nan).dropna();delta=pair.V3-pair.V1
        statistic,p,nz=exact_signed_rank(delta)
        row={'metric':metric,'source_column':col,'n_pairs':len(pair),'n_nonzero':nz,'V1_median_paired':pair.V1.median(),'V3_median_paired':pair.V3.median(),'median_within_person_change':delta.median(),'wilcoxon_statistic':statistic,'P':p,'p_method':'exact_sign_permutation','difference_rounding_decimals':12}
        for v in VISITS:row['n_'+v]=int(w[v].notna().sum());row['median_'+v]=w[v].median()
        rows.append(row)
    stats=pd.DataFrame(rows);stats['BH_q']=multipletests(stats.P,method='fdr_bh')[1];stats['BH_family_size']=8
    return stats

def verify_raw_statistics(stats,session,outdir):
    expected=pd.read_csv(session.path('s10a_statistics')).set_index('metric').reindex(stats.metric)
    for c in ['n_pairs','n_nonzero','V1_median_paired','V3_median_paired','median_within_person_change','wilcoxon_statistic','P','BH_q']:
        if not np.allclose(stats[c].to_numpy(float),expected[c].to_numpy(float),atol=1e-8,rtol=0):raise ValueError('Sup10A recomputed statistic differs from supplied final CSV: '+c)
    stats.to_csv(Path(outdir)/'Sup10A_raw_paired_statistics_BH8.csv',index=False)

def draw_paired(followup,session,outdir,prefix):
    from common.fig7d_verified import plot_fig7d
    from common.publication_style import save_figure,mark_axes,VISIT_COLORS,VISIT_MARKERS
    import matplotlib.pyplot as plt
    f=audit_archive(followup,session,outdir,'mapped');labels=archived_hba1c(f,outdir,session)
    def publish(fig,path,**kwargs):
        for ax in fig.axes:mark_axes(ax,'paired')
        return save_figure(fig,Path(outdir)/(prefix+'.pdf'),**kwargs)
    fig,stats=plot_fig7d(f,labels,outdir=outdir,remission_col=FIELD,colors=VISIT_COLORS,markers=VISIT_MARKERS,show=False,save_figure=publish)
    expected=pd.read_csv(session.path('s10b_statistics')).set_index('group').reindex(stats.group)
    for c in ['n_pairs','n_nonzero','wilcoxon_statistic','p_raw','p_holm']:
        if not np.allclose(stats[c].to_numpy(float),expected[c].to_numpy(float),atol=1e-12,rtol=0):
            plt.close(fig);raise ValueError('Paired statistics differ from author archive: '+c+'. Check the recorded SciPy version/seed before interpreting results.')
    plt.close(fig)
    return stats

def draw_proportions(followup,session,outdir,prefix):
    import matplotlib.pyplot as plt
    from common.publication_style import save_figure,mark_axes,PHENOTYPE_COLORS
    f=audit_archive(followup,session,outdir,'mapped');labels=archived_hba1c(f,outdir,session)
    f=f.drop(columns=[FIELD],errors='ignore').merge(labels,on='original_id',validate='many_to_one');rows=[]
    fig,axes=plt.subplots(1,2,figsize=(8.4,4.4),sharey=True)
    for ax,status in zip(axes,[True,False]):
        sub=f[f[FIELD].eq(status)]
        table=pd.crosstab(sub.visit_serial,sub.mapped_clinical_cluster.replace({'EHH':'EHHR'})).reindex(index=VISITS,columns=ORDER,fill_value=0)
        pct=table.div(table.sum(axis=1),axis=0)*100;bottom=np.zeros(3)
        for cl in ORDER:
            ax.bar(range(3),pct[cl],bottom=bottom,color=PHENOTYPE_COLORS[cl],edgecolor='black',linewidth=.6,label=cl);bottom+=pct[cl].to_numpy()
            for visit in VISITS:rows.append({'HbA1c_below_6_5':int(status),'visit':visit,'phenotype':cl,'count':int(table.loc[visit,cl]),'visit_n':int(table.loc[visit].sum()),'percent':float(pct.loc[visit,cl])})
        ax.set(title=('Remission' if status else 'Non-remission')+f' (n={sub._key.nunique()})',xlabel='Visit',ylabel='Proportion (%)',ylim=(0,100));ax.set_xticks(range(3));ax.set_xticklabels(VISITS,rotation=90);mark_axes(ax,'bar')
    axes[1].legend(title='Clinical phenotype',bbox_to_anchor=(1.02,1),loc='upper left',frameon=False)
    stats=pd.DataFrame(rows);keys=['HbA1c_below_6_5','visit','phenotype']
    expected=pd.read_csv(session.path('s10c_counts')).set_index(keys).sort_index();actual=stats.set_index(keys).sort_index()
    if not actual.index.equals(expected.index) or not np.allclose(actual[['count','visit_n','percent']],expected[['count','visit_n','percent']],atol=1e-10,rtol=0):
        plt.close(fig);raise ValueError('Phenotype counts differ from supplied final Sup10C table')
    stats.to_csv(Path(outdir)/'HbA1c_phenotype_counts_percentages.csv',index=False)
    fig.tight_layout();save_figure(fig,Path(outdir)/(prefix+'.pdf'),bbox_inches='tight');plt.close(fig)
    return stats
