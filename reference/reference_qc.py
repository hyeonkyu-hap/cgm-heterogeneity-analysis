"""Apply recorded manual CGM QC decisions to a fixed reference; never refit."""
from pathlib import Path
import argparse, json, re
import pandas as pd

MODEL_N, EXCLUDED_N, FINAL_N = 7676, 5, 7671

def read_table(path):
    return pd.read_csv(path, dtype=str, keep_default_na=False)

def ids(table, label):
    if 'id' not in table:
        raise ValueError(f'{label}: missing id column')
    key = table['id'].astype(str).str.strip().str.replace(r'\.0$', '', regex=True)
    if key.str.lower().isin(['', 'na', 'nan', 'none', 'null']).any() or key.duplicated().any():
        raise ValueError(f'{label}: missing or duplicate IDs after normalization')
    return key

def exclusion_ids(table):
    key = ids(table, 'exclusions')
    if len(key) != EXCLUDED_N:
        raise ValueError('Expected exactly five author-recorded post-training exclusions')
    if 'reason' not in table or table['reason'].astype(str).str.strip().eq('').any():
        raise ValueError('Each exclusion must have a documented reason')
    return key

def validate_final(final, exclusions=None):
    key = ids(final, 'final reference')
    if len(key) != FINAL_N:
        raise ValueError('Expected 7671 final reference records')
    if exclusions is not None and set(key) & set(exclusion_ids(exclusions)):
        raise ValueError('Excluded ID remains in the final reference')
    return {'final_n': len(key), 'exclusion_identity_checked': exclusions is not None}

def select_fixed_reference(model, exclusions, final):
    key = ids(model, 'model table')
    drop = exclusion_ids(exclusions)
    target = ids(final, 'final reference')
    if len(key) != MODEL_N:
        raise ValueError('Expected 7676 records from the stored model')
    if not {'DDR_dim1','DDR_dim2','Pseudotime','State'}.issubset(model.columns):
        raise ValueError('Model table must contain the stored coordinates, State and Pseudotime')
    validate_final(final, exclusions)
    if not set(drop).issubset(set(key)):
        raise ValueError('Exclusion manifest contains IDs absent from the model')
    if set(key) - set(target) != set(drop) or not set(target).issubset(set(key)):
        raise ValueError('Model-to-final ID difference does not equal the recorded five exclusions')
    # Preserve exact stored strings, row order, State labels and pseudotime scale.
    result = model.loc[~key.isin(drop)].copy()
    if len(result) != FINAL_N:
        raise AssertionError('Unexpected retained record count')
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest='mode',required=True)
    apply=commands.add_parser('apply')
    for name in ['model-table','exclusions','final-ids','out']:
        apply.add_argument('--'+name,required=True)
    check=commands.add_parser('validate')
    check.add_argument('--final',required=True)
    check.add_argument('--exclusions')
    args=parser.parse_args()
    if args.mode=='validate':
        report=validate_final(read_table(args.final),read_table(args.exclusions) if args.exclusions else None)
    else:
        dest=Path(args.out).expanduser().resolve()
        inputs=[Path(x).expanduser().resolve() for x in [args.model_table,args.exclusions,args.final_ids]]
        if dest in inputs or dest.exists():
            raise FileExistsError('Choose a new output file; inputs and existing results are never overwritten')
        result=select_fixed_reference(read_table(args.model_table),read_table(args.exclusions),read_table(args.final_ids))
        dest.parent.mkdir(parents=True,exist_ok=True)
        with dest.open('x',encoding='utf-8',newline='') as handle:
            result.to_csv(handle,index=False)
        report={'model_n':MODEL_N,'excluded_n':EXCLUDED_N,'final_n':len(result),'model_refitted':False,'coordinates_recomputed':False,'exclusion_identity_checked':True}
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    main()
