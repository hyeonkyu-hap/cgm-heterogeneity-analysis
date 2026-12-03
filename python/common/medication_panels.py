"""Sup5E/F and Response1-2 use these same descriptive plot functions.
E: five oral medication indicators + oral-class count on fixed coordinates.
F: five oral classes + insulin prevalence, with outcome-specific denominators.
No model fit, hypothesis test, P value or FDR is changed here.
"""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import MultipleLocator,MaxNLocator
from common.publication_style import STYLE
ORDER=['SE','EHHR','MH','HHV','HLV']
DRUGS=['Metformin','Dppiv','SU','SGLT2i','TZD']

def validate(data):
    d=data.copy();ids=d['ID'].astype('string').str.strip()
    if ids.isna().any() or ids.duplicated().any():raise ValueError('Unique current CMC IDs required')
    d['mapped_clinical_cluster']=d.mapped_clinical_cluster.replace({'EHH':'EHHR'})
    n=d.mapped_clinical_cluster.value_counts().reindex(ORDER,fill_value=0)
    if len(d)!=832 or n.tolist()!=[27, 77, 109, 141, 478]:raise ValueError('CMC phenotype version differs: '+str(n.to_dict()))
    for c in DRUGS+['Insulin_Code_yes']:
        d[c]=pd.to_numeric(d[c],errors='raise')
        if d[c].isna().any() or not d[c].isin([0,1]).all():raise ValueError('Expected complete 0/1 medication codes: '+c)
    count=d[DRUGS].sum(axis=1).astype(int)
    if 'Medication_Count' in d and not pd.to_numeric(d.Medication_Count,errors='raise').eq(count).all():
        raise ValueError('Medication_Count conflicts with the five oral classes; insulin must be excluded')
    d['Medication_Count']=count
    return d

def save(fig,out,name):
    """Preserve user-specified map/bar axes; share palette/fonts with project."""
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    with plt.rc_context({'pdf.fonttype':42,'ps.fonttype':42}):
        fig.savefig(out/(name+'.pdf'),bbox_inches='tight',facecolor='white',dpi=300)
        fig.savefig(out/(name+'.tiff'),bbox_inches='tight',facecolor='white',dpi=STYLE['export']['tiff_dpi'],pil_kwargs={'compression':'tiff_lzw'})
    print('Saved:',out/(name+'.pdf'));print('Saved:',out/(name+'.tiff'))
    plt.show();plt.close(fig)

def provenance(d,out,panel):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    cols=['ID','mapped_clinical_cluster',*DRUGS,'Insulin_Code_yes','Medication_Count']
    if panel=='E':cols+=['snap_dim1','snap_dim2']
    raw=d[cols].to_csv(index=False);(out/f'Sup05{panel}_analysis_input.csv').write_text(raw)
    (out/f'Sup05{panel}_provenance.json').write_text(json.dumps({'source':'current Session CMC snapshot','sha256':hashlib.sha256(raw.encode()).hexdigest(),'n':len(d),'phenotype_n':d.mapped_clinical_cluster.value_counts().to_dict(),'oral_classes':DRUGS,'insulin_in_oral_count':False,'P_q':'descriptive only; no tests recalculated'},indent=2))

def draw_E(data,reference,out):
    d=validate(data);provenance(d,out,'E')
    q=d[['snap_dim1','snap_dim2']].apply(pd.to_numeric,errors='raise').to_numpy(float)
    ref=reference[['DDR_dim1','DDR_dim2']].apply(pd.to_numeric,errors='raise').to_numpy(float)
    if not np.isfinite(q).all() or not np.isfinite(ref).all():raise ValueError('Nonfinite coordinates')
    pooled=np.vstack([q,ref]);lo=pooled.min(axis=0);hi=pooled.max(axis=0);pad=(hi-lo)*.04
    with plt.rc_context({'font.family':STYLE['font']['family'],'font.size':8}):
        fig,axes=plt.subplots(2,3,figsize=(11.1,5.9))
        fig.subplots_adjust(left=.065,right=.86,bottom=.10,top=.94,wspace=.62,hspace=.34)
        countrows=[]
        for ax,c in zip(axes.flat,DRUGS+['Medication_Count']):
            title='Medication Count' if c=='Medication_Count' else c
            palette=STYLE['medication_count'] if c=='Medication_Count' else STYLE['medication_use']
            ax.scatter(ref[:,0],ref[:,1],s=STYLE['landscape']['background_area'],c='#D3D3D3',alpha=.4,edgecolors='none',rasterized=True,zorder=1)
            for value in sorted(d[c].unique()):
                mask=d[c].eq(value).to_numpy();label=str(int(value));n=int(mask.sum())
                ax.scatter(q[mask,0],q[mask,1],s=STYLE['landscape']['point_area'],c=palette[label],alpha=.85,edgecolors='#333333',linewidths=.2,rasterized=True,zorder=3,label=f'{label} (n={n})')
                countrows.append({'variable':c,'value':int(value),'n':n})
            ax.set_xlim(lo[0]-pad[0],hi[0]+pad[0]);ax.set_ylim(lo[1]-pad[1],hi[1]+pad[1])
            ax.xaxis.set_major_locator(MultipleLocator(.5));ax.yaxis.set_major_locator(MultipleLocator(.25))
            ax.set_title(title,fontsize=10,pad=6,fontweight='normal')
            ax.grid(True,color='#CCCCCC',linewidth=1.5);ax.set_axisbelow(True)
            ax.spines[['top','right']].set_visible(False)
            for side in ['left','bottom']:ax.spines[side].set_color('#CCCCCC');ax.spines[side].set_linewidth(2)
            ax.tick_params(length=0,labelsize=8)
            ax.legend(title=title,loc='upper left',bbox_to_anchor=(1.01,1.02),borderaxespad=0,frameon=False,fontsize=8,title_fontsize=9,handletextpad=.2,labelspacing=.2)
        fig.text(.02,.985,'E',ha='left',va='top',fontsize=12,fontweight='bold')
        fig.text(.45,.025,'DDRdim1',ha='center',fontsize=10);fig.text(.012,.5,'DDRdim2',va='center',rotation=90,fontsize=10)
        pd.DataFrame(countrows).to_csv(Path(out)/'Sup05E_medication_counts.csv',index=False)
        save(fig,out,'Sup05E_medication_maps')

def prevalence(d):
    rows=[]
    for c in DRUGS+['Insulin_Code_yes']:
        for group in ORDER:
            v=d.loc[d.mapped_clinical_cluster.eq(group),c].dropna()
            rows.append({'variable':c,'phenotype':group,'users':int(v.eq(1).sum()),'n':len(v),'percent':100*v.eq(1).mean()})
    return pd.DataFrame(rows)

def draw_F(data,out,reviewer_table=None):
    d=validate(data);provenance(d,out,'F');stats=prevalence(d)
    # When Response1-2 has run, require equality to its original R summaries.
    if reviewer_table is not None:
        old=pd.read_csv(reviewer_table).rename(columns={'clinical_phenotype':'phenotype','medication':'variable','total':'n'})
        old['variable']=old.variable.replace({'DPP4i':'Dppiv','Insulin':'Insulin_Code_yes'})
        a=stats.set_index(['variable','phenotype']).sort_index();b=old.set_index(['variable','phenotype']).sort_index()
        if set(a.index)!=set(b.index):raise ValueError('R medication summary groups differ')
        for c in ['users','n','percent']:
            if not np.allclose(a[c],b.loc[a.index,c],rtol=0,atol=1e-7):raise ValueError('R/current medication prevalence mismatch: '+c)
    stats.to_csv(Path(out)/'Sup05F_prevalence_exact.csv',index=False)
    with plt.rc_context({'font.family':STYLE['font']['family'],'font.size':9}):
        fig,axes=plt.subplots(2,3,figsize=(10.4,6.1))
        fig.subplots_adjust(left=.075,right=.99,bottom=.12,top=.93,wspace=.17,hspace=.20)
        for i,(ax,c) in enumerate(zip(axes.flat,DRUGS+['Insulin_Code_yes'])):
            v=stats.loc[stats.variable.eq(c)].set_index('phenotype').loc[ORDER,'percent'].to_numpy()
            x=np.arange(5);ax.bar(x,v,width=.72,color=[STYLE['phenotype'][g] for g in ORDER],edgecolor='black',linewidth=.8)
            for pos,value in zip(x,v):ax.annotate(f'{value:.1f}',(pos,value),xytext=(0,2),textcoords='offset points',ha='center',va='bottom',fontsize=8)
            # Screenshot-specific TZD panel uses the same 0–30 ticks as the original.
            upper=max(v.max()*1.17,1);upper=max(upper,32) if c=='TZD' else upper
            ax.set_ylim(0,upper);ax.set_xlim(-.6,4.6);ax.grid(False)
            ax.set_xticks(x);ax.set_xticklabels(ORDER if i>=3 else ['']*5,rotation=45,ha='right')
            ax.tick_params(length=0,labelsize=9)
            ax.spines[['top','right']].set_visible(False)
            for side in ['left','bottom']:ax.spines[side].set_color('black');ax.spines[side].set_linewidth(1.8)
            tick_step={'Metformin':20,'Dppiv':20,'SU':10,'SGLT2i':5,'TZD':10,'Insulin_Code_yes':10}[c]
            ax.yaxis.set_major_locator(MultipleLocator(tick_step))
            ax.add_patch(Rectangle((0,1.01),1,.075,transform=ax.transAxes,clip_on=False,facecolor='#F2F2F2',edgecolor='black',linewidth=.7))
            ax.text(.5,1.047,'Insulin' if c=='Insulin_Code_yes' else c,transform=ax.transAxes,ha='center',va='center',fontsize=10)
        fig.text(.025,.985,'F',ha='left',va='top',fontsize=12,fontweight='bold')
        fig.text(.012,.53,'Medication users (%)',va='center',rotation=90,fontsize=10)
        save(fig,out,'Sup05F_medication_prevalence')
    (Path(out)/'Sup05EF_legend.txt').write_text('E: Projected CMC coordinates colored by recorded medication use (0, non-use; 1, use) or by the number of oral glucose-lowering medication classes. Gray points show the fixed reference landscape. Oral medication count includes metformin, DPP-4 inhibitors, sulfonylureas, SGLT2 inhibitors and thiazolidinediones, excluding insulin. F: Percentages of medication users within each phenotype; labels show percentages. Insulin use is displayed separately. These panels are descriptive; no P or q values are displayed.\n')
    return stats
