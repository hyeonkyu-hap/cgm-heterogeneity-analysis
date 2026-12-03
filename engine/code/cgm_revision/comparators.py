# Used by manuscript/response entries: Response04_13
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
"""New Reviewer 4-13 analysis. Not a reproduction of previously reported results.
Identical complete predictor rows and folds within an outcome; preprocessing and
PCA are trained within each fold. Regression metrics use natural-log outcomes.
"""
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import StandardScaler, OneHotEncoder
from sklearn.decomposition import PCA
from sklearn.pipeline import Pipeline
from sklearn.linear_model import Ridge, LogisticRegression
from sklearn.model_selection import RepeatedKFold, RepeatedStratifiedKFold
from sklearn.metrics import r2_score,mean_squared_error,mean_absolute_error,balanced_accuracy_score,roc_auc_score,log_loss
from .core import FEATURES

PANELS={
 'Mean_CV':['mean','CV'], 'GMI_TBR':['GMI','TBR'], 'TIR_TAR_CV':['TIR','TAR','CV'],
 'GRI':['GRI'], 'PCA_2':['PC1','PC2'], 'DDRTree_2':['snap_dim1','snap_dim2'],
 'Pseudotime_State':['mapped_Pseudotime','mapped_State'],
}

def compare_models(data,output,seed=20260928,n_splits=5,n_repeats=10,outcomes=('DI','IGI','Matsuda','DM_Type'),include_clinical=False):
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    d=data.copy()
    required=set(FEATURES+['mean','GMI','GRI','snap_dim1','snap_dim2','mapped_Pseudotime','mapped_State','id'])
    if include_clinical:required.update(['Age','Sex','BMI'])
    missing=required-set(d)
    if missing:raise KeyError('Reviewer 4-13 requires measured/calculated columns (GRI is not reconstructed from total TAR/TBR): '+repr(sorted(missing)))
    if d.id.isna().any() or d.id.duplicated().any():raise ValueError('Comparator input must have one unique row per participant')
    numeric=required-{'id','mapped_State','Sex'}
    for c in numeric:d[c]=pd.to_numeric(d[c],errors='coerce')
    d[list(numeric)]=d[list(numeric)].replace([np.inf,-np.inf],np.nan)
    d['mapped_State']=d.mapped_State.astype('string')
    d=d.dropna(subset=list(required)).reset_index(drop=True)
    # A single complete predictor cohort is shared by all seven panels.
    rows=[];predictions=[];exclusions=[]
    for outcome in outcomes:
        if outcome not in d:raise KeyError('Missing outcome: '+outcome)
        categorical=outcome=='DM_Type'
        if categorical:
            y=d[outcome].astype('string').str.strip().replace({'PreDM':'preDM','1':'NGT','2':'DM','3':'preDM','1.0':'NGT','2.0':'DM','3.0':'preDM'})
            invalid=y.notna() & ~y.isin(['NGT','preDM','DM'])
            if invalid.any():raise ValueError('Unrecognized OGTT status: '+repr(y[invalid].unique().tolist()))
            mask=y.notna();y=y.loc[mask].to_numpy(str)
        else:
            y=pd.to_numeric(d[outcome],errors='coerce');mask=y.gt(0)&np.isfinite(y);y=np.log(y.loc[mask].to_numpy(float))
        x=d.loc[mask].reset_index(drop=True)
        exclusions.append({'outcome':outcome,'n_input':len(data),'n_complete_predictors':len(d),'n_analyzed':len(x),'outcome_scale':'OGTT categories' if categorical else 'natural log; nonpositive excluded'})
        if categorical:
            counts=pd.Series(y).value_counts();k=min(n_splits,int(counts.min()))
            if len(counts)!=3 or k<2:raise ValueError('Need at least two observations in each OGTT category')
            splits=list(RepeatedStratifiedKFold(n_splits=k,n_repeats=n_repeats,random_state=seed).split(x,y))
        else:
            k=min(n_splits,len(x)//5)
            if k<2:raise ValueError(f'Too few complete observations for {outcome}')
            splits=list(RepeatedKFold(n_splits=k,n_repeats=n_repeats,random_state=seed).split(x))
        for name,panel in PANELS.items():
            z=x.copy();cols=list(panel)
            if name=='PCA_2':
                cols=FEATURES.copy()
                for c in ['TAR','HBGI','TBR','LBGI','MAGE']:
                    if (z[c]<0).any():raise ValueError('Negative raw CGM value in '+c)
                    z[c]=np.log1p(z[c])
            if include_clinical:cols+=['Age','Sex','BMI']
            for fold,(tr,te) in enumerate(splits):
                if name=='PCA_2':
                    transforms=[('pca',Pipeline([('scale',StandardScaler()),('pca',PCA(n_components=2))]),FEATURES)]
                    if include_clinical:transforms += [('clinical',StandardScaler(),['Age','BMI']),('sex',OneHotEncoder(handle_unknown='ignore'),['Sex'])]
                else:
                    cat=[c for c in cols if c in ['mapped_State','Sex']];num=[c for c in cols if c not in cat]
                    transforms=[('numeric',StandardScaler(),num)]
                    if cat:transforms.append(('category',OneHotEncoder(handle_unknown='ignore'),cat))
                estimator=LogisticRegression(C=1,max_iter=3000,solver='lbfgs') if categorical else Ridge(alpha=1,solver='lsqr')
                model=Pipeline([('preprocess',ColumnTransformer(transforms)),('estimate',estimator)])
                model.fit(z.iloc[tr][cols],y[tr]);pred=model.predict(z.iloc[te][cols])
                record={'outcome':outcome,'model':name,'repeat':fold//k,'fold':fold%k,'n_train':len(tr),'n_test':len(te)}
                if categorical:
                    proba=model.predict_proba(z.iloc[te][cols]);classes=model.named_steps['estimate'].classes_
                    record.update(balanced_accuracy=balanced_accuracy_score(y[te],pred),log_loss=log_loss(y[te],proba,labels=classes),macro_auc_ovr=roc_auc_score(y[te],proba,multi_class='ovr',average='macro',labels=classes))
                else:record.update(R2=r2_score(y[te],pred),RMSE=np.sqrt(mean_squared_error(y[te],pred)),MAE=mean_absolute_error(y[te],pred),Spearman=spearmanr(y[te],pred).statistic)
                rows.append(record)
                for j,idx in enumerate(te):
                    pr={'id':x.iloc[idx].id,'outcome':outcome,'model':name,'repeat':fold//k,'observed':y[idx],'predicted':pred[j]}
                    if categorical:pr.update({f'prob_{c}':float(proba[j,ci]) for ci,c in enumerate(classes)})
                    predictions.append(pr)
    fold_metrics=pd.DataFrame(rows);oof=pd.DataFrame(predictions)
    fold_metrics.to_csv(output/'fold_metrics.csv',index=False);oof.to_csv(output/'out_of_fold_predictions.csv',index=False)
    pd.DataFrame(exclusions).to_csv(output/'cohort_and_exclusions.csv',index=False)
    # Summarize once per complete OOF repetition; folds are not independent samples.
    repeat_rows=[]
    for (outcome,name,rep),g in oof.groupby(['outcome','model','repeat'],sort=False):
        result={'outcome':outcome,'model':name,'repeat':rep,'n':len(g)}
        if outcome=='DM_Type':
            classes=sorted(g.observed.unique());p=g[['prob_'+c for c in classes]].to_numpy()
            result.update(balanced_accuracy=balanced_accuracy_score(g.observed,g.predicted),log_loss=log_loss(g.observed,p,labels=classes),macro_auc_ovr=roc_auc_score(g.observed,p,multi_class='ovr',average='macro',labels=classes))
        else:
            a=g.observed.astype(float);b=g.predicted.astype(float)
            result.update(R2=r2_score(a,b),RMSE=np.sqrt(mean_squared_error(a,b)),MAE=mean_absolute_error(a,b),Spearman=spearmanr(a,b).statistic)
        repeat_rows.append(result)
    repeats=pd.DataFrame(repeat_rows);repeats.to_csv(output/'repeat_metrics.csv',index=False)
    summary=repeats.drop(columns=['repeat']).groupby(['outcome','model']).agg(['mean','std'])
    summary.to_csv(output/'model_comparison_summary.csv')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,len(outcomes),figsize=(5*len(outcomes),4),squeeze=False)
    for ax,outcome in zip(axes[0],outcomes):
        metric='macro_auc_ovr' if outcome=='DM_Type' else 'RMSE'
        s=repeats[repeats.outcome.eq(outcome)].groupby('model')[metric].agg(['mean','std']).reindex(PANELS)
        ax.errorbar(s['mean'],np.arange(len(s)),xerr=s['std'].fillna(0),fmt='o',color='black',capsize=3)
        ax.set_yticks(np.arange(len(s)),s.index);ax.set_title(outcome);ax.set_xlabel(metric+(' (log outcome)' if metric=='RMSE' else ''));ax.invert_yaxis()
    fig.tight_layout();cgm_savefig(fig,output/'Reviewer4_13_comparator_performance.pdf');cgm_savefig(fig,output/'Reviewer4_13_comparator_performance.png',dpi=200);plt.close(fig)
    (output/'analysis_specification.json').write_text(json.dumps({'new_analysis':True,'seed':seed,'folds':n_splits,'repeats':n_repeats,'panels':PANELS,'clinical_adjustment':include_clinical,'intervals':'error bars are SD across OOF repetitions, not confidence intervals','limitations':'Cross-sectional prediction; no independent outcome validation. Fixed REF projection. Clinical phenotype State is not an inferred anatomical branch. Intervention response is not inferred from cross-sectional data.'},indent=2))
    return summary


def compare_intervention_response(baseline,outcome_changes,output,seed=20260928,outcomes=('delta_TIR',)):
    """Optional CREDO-K analysis: one row/subject, baseline predictors of signed change.
    outcome_changes: id and explicit V3 minus V1 outcome columns. No log of changes.
    This function exports cohort QC, paired OOF predictions and repeated-CV RMSE.
    """
    from sklearn.model_selection import RepeatedKFold
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    d=baseline.merge(outcome_changes,on='id',validate='one_to_one')
    required=list(set(FEATURES+['mean','GMI','GRI','snap_dim1','snap_dim2','mapped_Pseudotime','mapped_State']))
    d=d.dropna(subset=required).copy();rows=[]
    for outcome in outcomes:
        q=d.dropna(subset=[outcome]).reset_index(drop=True)
        if len(q)<12:raise ValueError('Intervention comparison needs at least 12 complete participants')
        splits=list(RepeatedKFold(n_splits=4,n_repeats=10,random_state=seed).split(q))
        for name,cols0 in PANELS.items():
            z=q.copy();cols=list(cols0)
            if name=='PCA_2':
                cols=FEATURES.copy()
                for c in ['TAR','HBGI','TBR','LBGI','MAGE']:z[c]=np.log1p(z[c])
                pre=Pipeline([('scale',StandardScaler()),('pca',PCA(n_components=2))])
            else:
                cat=['mapped_State'] if name=='Pseudotime_State' else [];num=[c for c in cols if c not in cat]
                pre=ColumnTransformer([('numeric',StandardScaler(),num)]+([('state',OneHotEncoder(handle_unknown='ignore'),cat)] if cat else []))
            for fold,(tr,te) in enumerate(splits):
                model=Pipeline([('preprocess',pre),('ridge',Ridge(alpha=1,solver='lsqr'))]);model.fit(z.iloc[tr][cols],q.iloc[tr][outcome]);pred=model.predict(z.iloc[te][cols])
                rows.extend({'id':q.iloc[idx].id,'outcome':outcome,'model':name,'repeat':fold//4,'observed':q.iloc[idx][outcome],'predicted':pred[j]} for j,idx in enumerate(te))
    oof=pd.DataFrame(rows);oof.to_csv(output/'intervention_oof_predictions.csv',index=False)
    metrics=[]
    for (outcome,model,repeat),g in oof.groupby(['outcome','model','repeat']):metrics.append({'outcome':outcome,'model':model,'repeat':repeat,'n':len(g),'RMSE':np.sqrt(mean_squared_error(g.observed,g.predicted)),'MAE':mean_absolute_error(g.observed,g.predicted),'R2':r2_score(g.observed,g.predicted)})
    m=pd.DataFrame(metrics);m.to_csv(output/'intervention_repeat_metrics.csv',index=False)
    return m


def audit_followup_response(path,output,seed=20260928):
    """Audit 72-visit CREDO-K data; compare seven panels only if all predictors exist.

    Delta TIR is exploratory and may share mathematical components with its
    baseline predictor. Clinical DI/IGI/Matsuda change needs separately supplied
    paired OGTT outcomes; this function never fabricates them.
    """
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    if path is None:raise FileNotFoundError('4-13 requires the mapped CREDO-K follow-up CSV')
    fu=pd.read_csv(path,dtype={'original_id':str,'id':str})
    required={'original_id','visit_rank','TIR','mapped_Pseudotime'}
    missing=required-set(fu)
    if missing:raise KeyError('Follow-up visits require '+repr(sorted(missing)))
    fu['visit_rank']=pd.to_numeric(fu.visit_rank,errors='coerce')
    fu['TIR']=pd.to_numeric(fu.TIR,errors='coerce')
    fu['mapped_Pseudotime']=pd.to_numeric(fu.mapped_Pseudotime,errors='coerce')
    if fu[['original_id','visit_rank']].duplicated().any():raise ValueError('Duplicated subject and visit_rank in CREDO-K')
    base=fu[fu.visit_rank.eq(1)].copy();final=fu[fu.visit_rank.eq(3)].copy()
    if not len(base) or not len(final):raise ValueError('V1 and V3 follow-up rows are required')
    paired=base[['original_id','TIR','mapped_Pseudotime']].merge(
        final[['original_id','TIR','mapped_Pseudotime']],on='original_id',how='inner',validate='one_to_one',suffixes=('_V1','_V3'))
    paired['delta_TIR']=paired.TIR_V3-paired.TIR_V1
    paired['delta_mapped_Pseudotime']=paired.mapped_Pseudotime_V3-paired.mapped_Pseudotime_V1
    paired.to_csv(output/'paired_V1_V3_CGM_changes.csv',index=False)
    predictors=set(FEATURES+['mean','GMI','GRI','snap_dim1','snap_dim2','mapped_Pseudotime','mapped_State'])
    absent=sorted(predictors-set(base))
    status={'subjects_paired':len(paired),'endpoint':'V3 minus V1 TIR (exploratory CGM response)',
            'missing_baseline_predictors':absent,
            'missing_clinical_changes':[c for c in ('DI','IGI','Matsuda') if c not in fu],
            'seven_panel_status':'not_estimable' if absent else 'eligible',
            'note':'Mapped pseudotime is a fixed REF projection; no paired OGTT response was supplied.'}
    if not absent:
        baseline=base.drop(columns=['id'],errors='ignore').rename(columns={'original_id':'id'})
        changes=paired[['original_id','delta_TIR']].rename(columns={'original_id':'id'})
        compare_intervention_response(baseline,changes,output,seed,outcomes=('delta_TIR',))
        status['seven_panel_status']='completed'
    (output/'availability.json').write_text(json.dumps(status,indent=2))
    return status
