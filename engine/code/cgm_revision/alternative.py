# Used by manuscript/response entries: Response04_04
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
"""Additional 4-4 A-D plotting from saved models; specifications are explicit.
The 40/5 model is a fixed supplied sensitivity preset, not asserted to be selected
solely using input geometry. Canonical 15-NN transfer is newly specified here.
"""
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
import numpy as np,pandas as pd
from pathlib import Path
from scipy.linalg import orthogonal_procrustes
from scipy.spatial.distance import pdist
from scipy.stats import spearmanr
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import KNeighborsClassifier,NearestNeighbors,KNeighborsRegressor
from sklearn.metrics import adjusted_rand_score,balanced_accuracy_score,confusion_matrix,r2_score
from sklearn.manifold import trustworthiness
from sklearn.model_selection import cross_val_predict,KFold
from sklearn.decomposition import PCA
from .core import ORDER,COLORS,normalize_ids

def read(path):
    x=pd.read_csv(path,dtype={'id':str,'id_key':str})
    if 'id' not in x and 'id_key' in x:x=x.rename(columns={'id_key':'id'})
    x['id']=normalize_ids(x.id)
    if x.id.isna().any() or x.id.duplicated().any():raise ValueError('Invalid IDs: '+str(path))
    return x.set_index('id')

def compare_alternatives(pipe):
    import matplotlib.pyplot as plt,seaborn as sns
    root=pipe.results/'reviewer_4_3_newmetrics';out=root/'response_4_4';out.mkdir(exist_ok=True)
    files={'Same settings':root/'ordering/new_8metrics_DDRTree_ordered_patient_results_7671.csv',
           'Preset ncenter=40, gamma=5':root/'selected_ncenter40_gamma5/alternative_40_5_ordered_patient_results_7671.csv'}
    frames={'Canonical':pipe.ref.set_index('id'),**{name:read(p) for name,p in files.items()}}
    common=frames['Canonical'].index
    for x in frames.values():common=common.intersection(x.index,sort=False)
    if len(common)<20:raise ValueError('Too few common REF IDs')
    frames={k:v.loc[common] for k,v in frames.items()};ref=frames['Canonical'];xy=ref[['DDR_dim1','DDR_dim2']].to_numpy(float);label=ref.clinical_cluster
    def unit(x):return (x-x.min())/(x.max()-x.min())
    def save(fig,name):
        fig.tight_layout(pad=1.2)
        cgm_savefig(fig,out/(name+'.pdf'), bbox_inches='tight')
        cgm_savefig(fig,out/(name+'.png'), dpi=300, bbox_inches='tight')
        cgm_savefig(fig,out/(name+'.tiff'), dpi=600, bbox_inches='tight',
                    pil_kwargs={'compression':'tiff_lzw'})
        plt.close(fig)
    plt.rcParams.update({'font.size':9, 'axes.titlesize':11,
                         'axes.labelsize':9, 'xtick.labelsize':8,
                         'ytick.labelsize':8})
    display_names={'Canonical':'Canonical',
                   'Same settings':'Alternative, same settings',
                   'Preset ncenter=40, gamma=5':'Alternative sensitivity'}
    fig,axes=plt.subplots(1,3,figsize=(13.2,4.1))
    for ax,(name,d) in zip(axes,frames.items()):
        for c in ORDER:
            mask=label.eq(c);ax.scatter(d.loc[mask,'DDR_dim1'],d.loc[mask,'DDR_dim2'],s=5,color=COLORS[c],label=c,alpha=.7)
        ax.set_title(display_names[name], pad=7)
        ax.set_xlabel('DDR dimension 1')
        ax.set_ylabel('DDR dimension 2')
        ax.spines[['top','right']].set_visible(False)
    handles, labels = axes[-1].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', ncol=5,
               frameon=False, markerscale=2, bbox_to_anchor=(0.5,-0.04))
    save(fig,'Response_Figure_4_4A')
    summary=[];predictions={};rng=np.random.default_rng(pipe.config.seed);sample=np.sort(rng.choice(len(xy),min(2000,len(xy)),replace=False))
    scaler=StandardScaler().fit(xy);rule=KNeighborsClassifier(n_neighbors=15,weights='distance').fit(scaler.transform(xy),label)
    fig,axes=plt.subplots(1,2,figsize=(10,4))
    ref_pt=unit(ref.Pseudotime.to_numpy(float))
    for ax,(name,d) in zip(axes,list(frames.items())[1:]):
        z=d[['DDR_dim1','DDR_dim2']].to_numpy(float);a=xy-xy.mean(0);b=z-z.mean(0);a/=np.linalg.norm(a);b/=np.linalg.norm(b);rotation,_=orthogonal_procrustes(b,a);aligned=b@rotation
        similarity=1-float(np.square(a-aligned).sum());pt=unit(d.Pseudotime.to_numpy(float))
        pred=rule.predict(scaler.transform(aligned*np.linalg.norm(xy-xy.mean(0))+xy.mean(0)));predictions[name]=pred
        row={'model':name,'n':len(d),'Procrustes_similarity_1_disparity':similarity,'distance_Spearman':spearmanr(pdist(xy[sample]),pdist(z[sample])).statistic,'pseudotime_Spearman':spearmanr(ref_pt,pt).statistic,'normalized_MAE':np.abs(ref_pt-pt).mean(),'balanced_accuracy':balanced_accuracy_score(label,pred),'ARI':adjusted_rand_score(label,pred)};summary.append(row)
        ax.scatter(ref_pt,pt,s=5,alpha=.3);ax.plot([0,1],[0,1],'k--');ax.set(xlabel='Canonical normalized pseudotime',ylabel='Alternative normalized pseudotime',title=display_names[name]+'\n'+f"ρ={row['pseudotime_Spearman']:.3f}; MAE={row['normalized_MAE']:.3f}")
    save(fig,'Response_Figure_4_4B_pseudotime');summary=pd.DataFrame(summary);summary.to_csv(out/'Response_4_4_geometry_and_assignment.csv',index=False)
    fig,axes=plt.subplots(1,2,figsize=(10,4))
    for ax,(name,pred) in zip(axes,predictions.items()):
        cm=confusion_matrix(label,pred,labels=ORDER,normalize='true')*100
        pd.DataFrame(cm,index=ORDER,columns=ORDER).to_csv(out/(name.split()[0]+'_confusion.csv'))
        sns.heatmap(cm,annot=True,fmt='.1f',vmin=0,vmax=100,xticklabels=ORDER,yticklabels=ORDER,ax=ax,cmap='viridis');ax.set_title(display_names[name], pad=7)
        ax.set_xlabel('Transferred phenotype')
        ax.set_ylabel('Canonical phenotype')
    save(fig,'Response_Figure_4_4C')
    info=root/'information_preservation'
    input_files={'Canonical':info/'canonical_8metric_exact_model_input_7671.csv','Same settings':info/'alternative_8metric_40_5_exact_model_input_7671.csv','Preset ncenter=40, gamma=5':info/'alternative_8metric_40_5_exact_model_input_7671.csv'}
    quality=[]
    for name,p in input_files.items():
        if not p.exists():raise FileNotFoundError(f'Exact model input needed for 4-4D: {p}; run Response04_04__05_export_information_matrices.R')
        x=read(p).loc[common];x=x.select_dtypes(include='number').to_numpy(float)
        if x.shape[1]!=8:raise ValueError('Expected exactly eight numeric model-input columns: '+str(p))
        z=frames[name][['DDR_dim1','DDR_dim2']].to_numpy(float);xs=x[sample];zs=z[sample];dx=pdist(xs);dz=pdist(zs);k=min(15,len(xs)//3)
        nr=NearestNeighbors(n_neighbors=k+1).fit(xs).kneighbors(xs,return_distance=False)[:,1:];nz=NearestNeighbors(n_neighbors=k+1).fit(zs).kneighbors(zs,return_distance=False)[:,1:]
        pred=cross_val_predict(KNeighborsRegressor(n_neighbors=15,weights='distance'),z,x,cv=KFold(5,shuffle=True,random_state=pipe.config.seed))
        quality.append({'model':name,'PCA2_variance':PCA(2).fit(x).explained_variance_ratio_.sum(),'distance_Spearman':spearmanr(dx,dz).statistic,'normalized_stress':np.sqrt(np.sum((dx-dz*np.dot(dx,dz)/np.dot(dz,dz))**2)/np.sum(dx**2)),'trustworthiness':trustworthiness(xs,zs,n_neighbors=k),'kNN_retention':np.mean([len(set(a)&set(b))/k for a,b in zip(nr,nz)]),'fixed_embedding_decoder_R2':r2_score(x,pred,multioutput='variance_weighted')})
    quality=pd.DataFrame(quality);quality.to_csv(out/'Response_4_4_information_preservation.csv',index=False)
    fig,axes=plt.subplots(2,3,figsize=(12.6,7.0))
    titles={
        'PCA2_variance':'Variance captured by 2D PCA',
        'distance_Spearman':'8D–2D distance Spearman ρ',
        'normalized_stress':'Normalized stress',
        'trustworthiness':'Trustworthiness (k=15)',
        'kNN_retention':'Mean kNN retention (k=15)',
        'fixed_embedding_decoder_R2':'Decoder CV R²',
    }
    colors=['#4477AA','#EE8866','#228833']
    short=['Canonical','Alternative\\nsame settings','Alternative\\nsensitivity']
    for ax,col in zip(axes.flat, quality.columns[1:]):
        vals=quality[col].to_numpy(float)
        bars=ax.bar(range(3),vals,color=colors,width=.58)
        ax.set_xticks(range(3),short)
        ax.set_title(titles.get(col,col),pad=8)
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',alpha=.15);ax.set_axisbelow(True)
        ax.set_ylim(min(0,float(vals.min())),max(1.0,float(vals.max())*1.15))
        for bar,v in zip(bars,vals):
            ax.annotate(f'{v:.3f}',(bar.get_x()+bar.get_width()/2,bar.get_height()),
                        xytext=(0,3),textcoords='offset points',
                        ha='center',va='bottom',fontsize=8)
    save(fig,'Response_Figure_4_4D')
    (out/'METHOD_DIFFERENCES.txt').write_text('40/5 is a supplied fixed preset. The grid source evaluates canonical similarity; it does not establish input-geometry-only selection. Phenotype transfer uses a newly specified canonical 15-nearest-neighbor rule after Procrustes alignment; its identity with the historical decision rule is unverified. Numerical response values must be updated only after checking these specifications.\n')
    return summary,quality
