"""Run the current package's CMC-only 6-5 source without legacy REF initialization."""
from pathlib import Path
from datetime import datetime
import ast,hashlib,json,shutil
import pandas as pd

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def run_cmc_ea1c(session,out,key):
    path=session.path('cmc');source=Path(session.root)/'engine/code/analyses/response_6_5.py'
    text=source.read_text()
    if '# R65_CMC_EA1C_FINAL_V3' not in text or 'r65_reference_formula' in text:
        raise ValueError('CMC eA1C source patch is missing at '+str(source))
    columns=pd.read_csv(path,nrows=0).columns
    if 'eA1C' not in columns:raise KeyError('Configured CMC has no eA1C column: '+str(path)+'; run fix_CMC_final_mapping_eA1C.py first')
    deps={'cmc':sha(path),'analysis':sha(source),'HOMA_policy':sha(Path(session.root)/'python/common/cmc_policy.py')}
    style=Path(session.root)/'config/plot_style.json'
    if style.exists():deps['style']=sha(style)
    cache=Path(session.output)/'CMC_eA1C_analysis';manifest=cache/'COMPLETED.json'
    reuse=manifest.is_file() and json.loads(manifest.read_text()).get('fingerprints')==deps and not session._force_revision
    if not reuse:
        if cache.exists():
            archive=Path(session.root)/'_fix_backups'/datetime.now().strftime('previous_CMC_eA1C_%Y%m%d_%H%M%S_%f')
            archive.parent.mkdir(parents=True,exist_ok=True);shutil.move(str(cache),archive)
        cache.mkdir(parents=True)
        tree=ast.parse(text)
        changed=set()
        for node in tree.body:
            if isinstance(node,ast.Assign) and len(node.targets)==1 and isinstance(node.targets[0],ast.Name):
                name=node.targets[0].id
                if name in ['PROJECT_DIR','CMC_SOURCE']:
                    value=str(cache) if name=='PROJECT_DIR' else str(path)
                    node.value=ast.Call(func=ast.Name(id='Path',ctx=ast.Load()),args=[ast.Constant(value=value)],keywords=[]);changed.add(name)
        if changed!={'PROJECT_DIR','CMC_SOURCE'}:raise ValueError('Unrecognized CMC-only source path assignments')
        from IPython.display import display
        ns={'__name__':'__cgm_cmc_ea1c__','display':display}
        print('CMC eA1C source:',source)
        print('CMC input:',path)
        exec(compile(ast.fix_missing_locations(tree),str(source),'exec'),ns)
        manifest.write_text(json.dumps({'fingerprints':deps,'analysis_source':str(source),'input':str(path),'stratification':'stored CMC eA1C; no REF formula'},indent=2))
    results=cache/'results_ref_CMC_patient_FIX/reviewer_6_5'
    figures=cache/'figures_ref_CMC_patient_FIX/reviewer_6_5'
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    for p in results.iterdir():
        if p.is_file():shutil.copy2(p,out/p.name)
    if key=='Response06_05':
        for p in figures.iterdir():
            if p.is_file():shutil.copy2(p,out/p.name)
    shutil.copy2(manifest,out/'CMC_eA1C_PROVENANCE.json')
    print('Saved tables:',out)
    return pd.read_csv(out/'TableS09_eA1c_copy_paste.tsv',sep='\t')
