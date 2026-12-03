"""Separate persistent inputs from disposable run outputs; recreate Session state."""
from pathlib import Path
from datetime import datetime
import ast,hashlib,importlib,importlib.util,json,re,shutil,sys
import pandas as pd


def resolve(root,value):
    p=Path(value).expanduser();return (p if p.is_absolute() else root/p).resolve()


def in_run(path):
    parts=Path(path).parts
    return any(p=='manuscript_runs' and i+1<len(parts) and parts[i+1].startswith('run_') for i,p in enumerate(parts))


def digest(path):
    path=Path(path);h=hashlib.sha256()
    if path.is_file():
        with path.open('rb') as f:
            for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    else:
        for p in sorted(x for x in path.rglob('*') if x.is_file()):
            h.update(str(p.relative_to(path)).encode());h.update(b'\0')
            h.update(bytes.fromhex(digest(p)))
    return h.hexdigest()


def persistent_inputs(root,config_path):
    """Copy an existing configured run-local input as-is; never guess a deleted input."""
    root=Path(root);config_path=Path(config_path);cfg=json.loads(config_path.read_text())
    rows=[];missing=[];promotions=[];changed=False
    for key,value in cfg.get('inputs',{}).items():
        if not value:
            rows.append({'input':key,'path':'','status':'not configured'});continue
        raw=Path(value).expanduser()
        raw=raw if raw.is_absolute() else root/raw
        path=resolve(root,value)
        if in_run(raw) and not in_run(path) and path.exists():
            cfg['inputs'][key]=str(path);changed=True
        if in_run(path):
            if not path.exists():
                missing.append((key,path));rows.append({'input':key,'path':str(path),'status':'deleted run-local input; original source required'});continue
            sha=digest(path)
            dest=root/'data/persistent_inputs'/key/sha/path.name
            promotions.append((key,path,dest,sha))
            rows.append({'input':key,'path':str(path),'status':'copy unchanged to persistent input','persistent_path':str(dest),'sha256':sha})
        else:rows.append({'input':key,'path':str(path),'status':'persistent input present' if path.exists() else 'persistent input missing'})
    report=root/'outputs/input_audits'/datetime.now().strftime('run_lifecycle_%Y%m%d_%H%M%S_%f');report.mkdir(parents=True)
    pd.DataFrame(rows).to_csv(report/'configured_input_paths.csv',index=False)
    if missing:
        details='; '.join(k+': '+str(p) for k,p in missing)
        raise FileNotFoundError('Configured inputs were inside deleted run directories. No replacement guessed: '+details+'. Audit: '+str(report/'configured_input_paths.csv'))
    for key,path,dest,sha in promotions:
        if not dest.exists():
            dest.parent.mkdir(parents=True,exist_ok=True)
            if path.is_dir():shutil.copytree(path,dest)
            else:shutil.copy2(path,dest)
        if digest(dest)!=sha:raise ValueError('Persistent copy verification failed: '+str(dest))
        cfg['inputs'][key]=str(dest);changed=True
    output=resolve(root,cfg['output_root'])
    if in_run(output):
        parts=output.parts;i=parts.index('manuscript_runs');output=Path(*parts[:i+1]);cfg['output_root']=str(output);changed=True
    if changed:
        backup=root/'_fix_backups'/datetime.now().strftime('persistent_input_config_%Y%m%d_%H%M%S_%f');backup.mkdir(parents=True)
        shutil.copy2(config_path,backup/config_path.name)
        config_path.write_text(json.dumps(cfg,ensure_ascii=False,indent=2)+'\n')
    return cfg,report


def audit_source_paths(root,report):
    root=Path(root);hits=[]
    pattern=re.compile(r"/[^\s'\"<>]*manuscript_runs/run_[^\s'\"<>]*")
    for folder in ['python','engine/code','R']:
        for p in (root/folder).rglob('*'):
            if not p.is_file() or p.suffix not in ['.py','.R']:continue
            text=p.read_text(encoding='utf-8')
            if p.suffix=='.py':
                try:items=[(n.lineno,n.value) for n in ast.walk(ast.parse(text)) if isinstance(n,ast.Constant) and isinstance(n.value,str)]
                except SyntaxError:continue
            else:items=[(i,line) for i,line in enumerate(text.splitlines(),1) if not line.lstrip().startswith('#')]
            for line,value in items:
                for match in pattern.finditer(value):hits.append({'file':str(p),'line':line,'run_path_literal':match.group(0)})
    result=pd.DataFrame(hits,columns=['file','line','run_path_literal']);result.to_csv(Path(report)/'source_run_path_literals.csv',index=False)
    return result


def start_new_run(session):
    """Reuse the user's session variable, but rebuild all run-specific state."""
    if getattr(session,'_run_depth',0):
        raise RuntimeError('An analysis is active. Finish or interrupt the running cell before starting a new run.')
    root=Path(session.root).resolve();config_path=Path(session.config_path).resolve()
    cfg,report=persistent_inputs(root,config_path)
    old_output=Path(session.output)
    for name in list(sys.modules):
        if name=='cgm_revision' or name.startswith('cgm_revision.') or name in ['main.fig06_metabolic_model','prepare_two_versions','plot_style','cgm_external_updates']:
            sys.modules.pop(name,None)
    importlib.invalidate_caches()
    wb=root/'python/setup/workbench.py';modname=type(session).__module__
    spec=importlib.util.spec_from_file_location(modname,wb);module=importlib.util.module_from_spec(spec)
    sys.modules[modname]=module;spec.loader.exec_module(module)
    fresh=module.Session(config_path=config_path,output=resolve(root,cfg['output_root']))
    session.__class__=type(fresh);session.__dict__.clear();session.__dict__.update(fresh.__dict__)
    manifest={'previous_output':str(old_output),'new_output':str(session.output),'source_config':str(config_path),'inputs_audit':str(report),'old_results_deleted':False,'frozen_inputs_reloaded':True,'execution_and_pipeline_caches_reset':True}
    (session.output/'RUN_RESTART.json').write_text(json.dumps(manifest,indent=2))
    print('Started new run:',session.output)
    print('Inputs reloaded from configured source files. Previous run cache cleared.')
    return session


def ensure_run_ready(session):
    """Recover at the next entry point after the user deletes a run directory."""
    output=Path(session.output)
    missing_frozen=[k for k in session.data if k in ['cmc','ref','followup'] and not (output/(k+'_frozen_input.csv')).is_file()]
    pipe=getattr(session,'revision_pipe',None)
    missing_pipe=pipe is not None and getattr(pipe,'prepared',False) and not Path(pipe.mirror).is_dir()
    if not output.is_dir() or missing_frozen or missing_pipe:
        if getattr(session,'_run_depth',0):
            raise RuntimeError('Run files were removed during an active analysis. After this cell stops, call session.start_new_run() and rerun the analysis.')
        print('Run directory or frozen inputs were removed; starting a fresh run.')
        start_new_run(session)
    for key,value in list(session.executed.items()):
        if not Path(value).is_dir() or not (Path(value)/'RUN_INFO.json').is_file():session.executed.pop(key,None)
