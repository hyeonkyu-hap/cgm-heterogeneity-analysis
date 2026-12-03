from common.covariate_models import group_test, bh as adjusted_bh, ols_hc3, wald as adjusted_wald, adjusted_pair, pair_design, fit_trend, MODEL_LEGEND, annotate_summary
# Used by manuscript/response entries: S7_S8_Sup05DG
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
"""S7/S8/S5D/G: one snapshot, descriptive-medication and BH30 alternatives.
Run: python prepare_two_versions.py --csv APPROVED_CMC.csv --out results
Jupyter: %run -i prepare_two_versions.py --out /path/to/results
The Jupyter form uses qobs if present; otherwise an explicit --csv is required.
"""
from pathlib import Path
import argparse
import hashlib
import json
import platform
import numpy as np
import pandas as pd
import scipy
from scipy.stats import kruskal
import matplotlib
import matplotlib.pyplot as plt
import seaborn
from plot_style import ORDER, GROUP, ALIASES, D, G, draw_panel, save

BASE = Path(__file__).resolve().parent
COLS = ['Age','BMI','SysBP','DiaBP','DM_Duration','FBS','HbA1c','TC','TG',
        'HDL','LDL','BUN','Cr','GFR','AST','ALT','insulin 0','c-peptide 0',
        'HOMA_IR','Matsuda','HOMA_B','IGI','DI','CPI','bodywater','musclemass',
        'fatmass','fatpercent','vfa']
DRUGS = ['Metformin','Dppiv','SU','SGLT2i','TZD']
MED = 'Medication_Count'
LABELS = json.loads((BASE/'labels.json').read_text())
LABELS[MED] = 'Number of oral glucose-lowering medication classes'
DOMAINS = {'Clinical and laboratory': COLS[:16],
           'Fasting and OGTT metabolic measures': COLS[16:24],
           'Body composition': COLS[24:]}

def bh(p):
    return adjusted_bh(p)

def fmt(p):
    return 'NE' if not np.isfinite(p) else '<0.001' if p < .001 else f'{p:.4f}'

def markdown_table(df):
    return '\n'.join(['| '+' | '.join(map(str,df.columns))+' |',
                      '| '+' | '.join(['---']*len(df.columns))+' |'] +
                     ['| '+' | '.join(map(str,row))+' |'
                      for row in df.itertuples(index=False,name=None)])

def export_table(df, folder, name, title, legend):
    df.to_csv(folder/f'{name}.csv',index=False)
    df.to_csv(folder/f'{name}_paste_into_Word.tsv',sep='\t',index=False)
    (folder/f'{name}.md').write_text(title+'\n\n'+markdown_table(df)+'\n\n'+legend+'\n')
    (folder/f'{name}.html').write_text(
        '<!doctype html><meta charset="utf-8"><style>body{font-family:Arial;'
        'font-size:11pt}table{border-collapse:collapse}th,td{border:1px solid #ccc;'
        'padding:5px}th{background:#eee}</style><h2>'+title+'</h2>'+
        df.to_html(index=False,escape=True)+'<p>'+legend+'</p>')

def run(source, out, individual=False):
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    from common.cmc_policy import apply_homa_policy
    data,homa_audit=apply_homa_policy(source)
    homa_audit.to_csv(out/"CMC_HOMA_eligibility.csv",index=False)
    required=['ID',GROUP,*COLS,MED,*DRUGS]
    missing=set(required)-set(data.columns)
    if missing: raise KeyError(f'Missing columns: {sorted(missing)}')
    ids=data.ID.astype('string').str.strip().str.replace(r'\.0$','',regex=True)
    if ids.isna().any() or ids.eq('').any() or ids.duplicated().any():
        raise ValueError('ID must be unique and nonmissing; do not use a repeated local ID.')
    data[GROUP]=data[GROUP].astype('string').str.strip().replace(ALIASES)
    if data[GROUP].isna().any() or not data[GROUP].isin(ORDER).all():
        raise ValueError('Unexpected phenotype labels.')
    counts=data[GROUP].value_counts().reindex(ORDER,fill_value=0)
    if counts.tolist()!=[27, 77, 109, 141, 478]:
        raise ValueError(f'Unexpected phenotype counts: {counts.to_dict()}')
    for col in COLS+[MED]+DRUGS:
        data[col]=pd.to_numeric(data[col],errors='raise').replace([np.inf,-np.inf],np.nan)
    if not data[DRUGS].isin([0,1]).all().all():
        raise ValueError('Drug-class indicators must be complete binary 0/1 values.')
    if not data[MED].eq(data[DRUGS].sum(axis=1)).all():
        raise ValueError('Medication_Count differs from the five oral-class indicators; inspect first.')
    snapshot=out/'analysis_input.csv'
    data[required].to_csv(snapshot,index=False)
    audit={'n':len(data),'phenotype_n':counts.to_dict(),
           'HOMA_source':'Stored measurements retained, including insulin users; no calculated restoration','medication_classes':DRUGS,
           'insulin_included_in_count':False,
           'input_sha256':hashlib.sha256(snapshot.read_bytes()).hexdigest(),
           'versions':{'python':platform.python_version(),'numpy':np.__version__,
                       'pandas':pd.__version__,'scipy':scipy.__version__,
                       'matplotlib':matplotlib.__version__,'seaborn':seaborn.__version__}}
    (out/'audit.json').write_text(json.dumps(audit,indent=2))

    rows=[]; group_rows=[]
    for col in COLS+[MED]:
        values=[data.loc[data[GROUP].eq(g),col].dropna().to_numpy(float) for g in ORDER]
        if any(len(v)==0 for v in values): raise ValueError(f'{col}: empty group')
        pooled=np.concatenate(values)
        adjusted=group_test(data,col,GROUP,ORDER)
        p=adjusted.pvalue
        row={'variable':col,'Variable':LABELS[col],'P':p,'model_n':adjusted.n,'status':adjusted.status}
        for g,v in zip(ORDER,values):
            q1,med,q3=np.quantile(v,[.25,.5,.75])
            row[g]=f'{med:.2f} [{q1:.2f}–{q3:.2f}] (n = {len(v)})'
            group_rows.append(dict(variable=col,phenotype=g,n=len(v),median=med,
                                   Q25=q1,Q75=q3,negative_n=int((v<0).sum())))
        rows.append(row)
    all_stats=pd.DataFrame(rows).set_index('variable',drop=False)
    pd.DataFrame(group_rows).to_csv(out/'group_statistics_exact.csv',index=False)
    versions={}
    report=[]
    for include_med,version in [(False,'A_BH29_medication_descriptive'),
                                (True,'B_BH30_medication_included')]:
        folder=out/version; folder.mkdir(exist_ok=True)
        family=COLS+([MED] if include_med else [])
        stats=all_stats.loc[family].copy()
        stats['BH_q']=bh(stats.P)
        stats['family_size']=len(family)
        stats.to_csv(folder/'S7_statistics_exact.csv',index=False)
        versions[version]=stats
        table=all_stats[['Variable',*ORDER]].copy()
        table['Overall P']=[fmt(stats.loc[c,'P']) if c in family else '—' for c in table.index]
        table['FDR q']=[fmt(stats.loc[c,'BH_q']) if c in family else '—' for c in table.index]
        # Keep a clearly marked descriptive row in A to allow direct comparison.
        if not include_med: table.loc[MED,'Variable'] += ' (descriptive only)'
        legend=(MODEL_LEGEND + f' Data are median [interquartile range], with available observations (n). '
                f'Overall differences across the five phenotypes were assessed using Covariate-adjusted rank OLS HC3 tests. '
                f'Benjamini–Hochberg correction was applied jointly to {len(family)} tests. '
                'Comparisons use rank-standardized OLS HC3 adjusted for age, sex, BMI and six medication indicators; q corrects these adjusted P values. Outcome-specific available cases '
                'were used. Stored measurements are retained irrespective of insulin use; inference uses covariate-complete cases. Medication count is the sum '
                'of use indicators for metformin, DPP-4 inhibitors, sulfonylureas, SGLT2 inhibitors, '
                'and thiazolidinediones; insulin is excluded. '+
                ('Medication count was included in the 30-test family.' if include_med else
                 'The medication-count row is descriptive only and was excluded from the 29-test family.'))
        export_table(table.reset_index(drop=True),folder,'Table_S7',
                     'Table S7. Extended baseline characteristics of the CMC-CGM cohort by CGM-derived glycemic phenotype',legend)
        domains=dict(DOMAINS)
        if include_med: domains['Medication count']=[MED]
        summary=[]
        for domain,cols in [('Overall',family),*domains.items()]:
            part=stats.loc[cols]; sig=part.BH_q.lt(.05)
            summary.append({'Domain':domain,'Significant (q < 0.05)':int(sig.sum()),
                            'Tests':len(part),'Significant variables':'; '.join(part.loc[sig,'Variable']),
                            'Nonsignificant variables':'; '.join(part.loc[part.BH_q.notna() & ~sig,'Variable']), 'NE variables':'; '.join(part.loc[part.BH_q.isna(),'Variable'])})
        s8=pd.DataFrame(summary)
        export_table(s8,folder,'Table_S8','Table S8. Summary of covariate-adjusted phenotype comparisons',
                     f'Counts and variable lists derive directly from Table S7, using BH q < 0.05 '
                     f'across the same {len(family)}-test family. Domains are reporting categories; '
                     'no separate domain-wise correction was performed.')
        fig_legend=(f'Violin plots show observed distributions, small points individual participants, '
                    'and short black horizontal bars group medians. P values are from covariate-adjusted '
                    f'five-group Covariate-adjusted rank OLS HC3 tests; BH q values are taken directly from Table S7 '
                    f'and corrected jointly across its {len(family)} tests. '+
                    ('Medication count is included in this family. ' if include_med else
                     'Medication count is shown descriptively, without P or q values. ')+
                    'Medication count comprises the five oral medication classes specified in Table S7 '
                    'and excludes insulin. HOMA-IR and HOMA-B retain recorded insulin-user measurements. Other distributions use all available finite values without trimming.')
        (folder/'Supplementary_Fig5_DG_legend.txt').write_text(fig_legend+'\n')
        with plt.rc_context({'font.family':'DejaVu Sans','font.size':8,
                             'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none'}):
            for panel,cols,ncols in [('D',D,4),('G',G,3)]:
                nrows=int(np.ceil(len(cols)/ncols))
                fig,axes=plt.subplots(nrows,ncols,figsize=(2.5*ncols,2.7*nrows),squeeze=False)
                for i,(ax,col) in enumerate(zip(axes.flat,cols)):
                    draw_panel(ax,data,stats,col,show_ticks=(i+ncols>=len(cols)))
                for ax in list(axes.flat)[len(cols):]: ax.axis('off')
                fig.tight_layout(h_pad=1.2,w_pad=1.3,rect=(.02,0,1,.98))
                fig.text(.008,.995,panel,fontsize=11,fontweight='bold',va='top')
                save(fig,folder,f'Sup5{panel}'); plt.show(); plt.close(fig)
                if individual:
                    for col in cols:
                        fig,ax=plt.subplots(figsize=(2.7,2.8))
                        draw_panel(ax,data,stats,col); fig.tight_layout()
                        save(fig,folder,f'Sup5{panel}_{col}'); plt.close(fig)
        report.append({'version':version,'family_size':len(family),
                       'significant_n':int(stats.BH_q.lt(.05).sum())})

    a,b=versions.values()
    compare=all_stats[['Variable','P']].copy()
    compare['BH_q_29']=a.BH_q.reindex(compare.index)
    compare['BH_q_30']=b.BH_q
    compare['Significant_29']=compare.BH_q_29.lt(.05).astype('boolean')
    compare.loc[MED,'Significant_29']=pd.NA
    compare['Significant_30']=compare.BH_q_30.lt(.05)
    compare.to_csv(out/'comparison_BH29_BH30.csv',index=True)
    pd.DataFrame(report).to_csv(out/'version_summary.csv',index=False)
    print(pd.DataFrame(report).to_string(index=False))
    print('\nMedication count:'); print(b.loc[MED,[*ORDER,'P','BH_q']].to_string())
    changed=compare.loc[COLS].query('Significant_29 != Significant_30')
    print('\nExisting variables changing significance:',changed.index.tolist())
    print('\nSaved:',out)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--csv')
    parser.add_argument('--out',default=str(BASE/'results'))
    parser.add_argument('--individual',action='store_true')
    args=parser.parse_args()
    if args.csv: source=pd.read_csv(args.csv)
    elif 'qobs' in globals(): source=qobs
    else: raise ValueError('Supply --csv with current CMC data or load current qobs; no bundled historical input is used')
    run(source,args.out,args.individual)
