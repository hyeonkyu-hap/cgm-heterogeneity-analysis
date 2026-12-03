"""Response 4-13: verified cross-sectional comparator, clinical follow-up pending.
Original algorithm retained in comparators.py. No delta-TIR substitute is run.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from .comparators import compare_models

# Response Table 4-13 in Revision_response_261117_이현규.docx; mean and SD.
REPORTED={
'Mean_CV':[(.7273,.0041),(.8129,.0042),(.5780,.0028),(.9071,.0009)],
'GMI_TBR':[(.9294,.0134),(.9670,.0101),(.6039,.0059),(.8921,.0022)],
'TIR_TAR_CV':[(.7821,.0055),(.8291,.0046),(.5895,.0035),(.9052,.0015)],
'GRI':[(.9125,.0044),(.9402,.0043),(.5914,.0013),(.8823,.0010)],
'PCA_2':[(.7059,.0042),(.8085,.0029),(.5686,.0019),(.9141,.0013)],
'DDRTree_2':[(.7324,.0042),(.8507,.0034),(.5650,.0009),(.8945,.0021)],
'Pseudotime_State':[(.7643,.0055),(.8783,.0058),(.5722,.0023),(.8873,.0039)]}

def run_cross_sectional(data,target,seed):
    target=Path(target);out=target/'cross_sectional';out.mkdir(parents=True,exist_ok=True)
    print('4-13: 7 representations, 5-fold x 10 repeats; shared folds per outcome.',flush=True)
    with threadpool_limits(limits=1):
        result=compare_models(data,out,seed=seed,n_splits=5,n_repeats=10)
    repeats=pd.read_csv(out/'repeat_metrics.csv');audit=[];pretty=[]
    for model,values in REPORTED.items():
        row={'CGM representation':model}
        for outcome,(old_mean,old_sd) in zip(['DI','IGI','Matsuda','DM_Type'],values):
            metric='macro_auc_ovr' if outcome=='DM_Type' else 'RMSE'
            v=repeats.loc[repeats.model.eq(model)&repeats.outcome.eq(outcome),metric]
            mean=float(v.mean());sd=float(v.std(ddof=1))
            audit.append({'outcome':outcome,'model':model,'metric':metric,
                'reported_mean':old_mean,'current_mean':mean,'difference':mean-old_mean,
                'reported_SD':old_sd,'current_SD':sd,'mean_matches_4dp':f'{mean:.4f}'==f'{old_mean:.4f}',
                'SD_matches_4dp':f'{sd:.4f}'==f'{old_sd:.4f}'})
            row[outcome+' '+metric]=f'{mean:.4f} ± {sd:.4f}'
        pretty.append(row)
    audit=pd.DataFrame(audit);audit.to_csv(out/'reported_table_comparison.csv',index=False)
    pretty=pd.DataFrame(pretty);pretty.to_csv(out/'ResponseTable04_13_current.tsv',sep='\t',index=False)
    pretty.to_html(out/'ResponseTable04_13_current.html',index=False)
    specification={'cross_sectional_status':'completed','current_input_n':len(data),
       'reported_28_means_matching_4dp':int(audit.mean_matches_4dp.sum()),
       'reported_28_SD_matching_4dp':int(audit.SD_matches_4dp.sum()),
       'maximum_absolute_mean_difference':float(audit.difference.abs().max()),
       'original_generation_provenance':'cross-sectional algorithm numerically compared with reported table; exact historical execution environment unverified',
       'credo_clinical_response_status':'pending original paired delta HbA1c/IGI/DI data and generator; not replaced with delta TIR'}
    (target/'SCOPE_AND_REPRODUCTION.json').write_text(json.dumps(specification,indent=2))
    print('Cross-sectional table saved:',out,flush=True)
    print('4-decimal mean matches:',int(audit.mean_matches_4dp.sum()),'/ 28; max absolute difference:',float(audit.difference.abs().max()))
    print('CREDO-K clinical change comparison remains pending; no delta-TIR substitution was run.')
    return result
