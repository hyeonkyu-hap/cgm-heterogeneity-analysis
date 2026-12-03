"""Load current source after kernel/notebook switches, bypassing stale workbench bytecode."""
from pathlib import Path
import importlib,sys,types

def current_session_class(root):
    root=Path(root).resolve()
    for folder in ['python','python/setup','engine/code']:
        item=str(root/folder)
        while item in sys.path:sys.path.remove(item)
        sys.path.insert(0,item)
    for name in list(sys.modules):
        if name in ['common.cmc_policy','common.covariate_models','common.cgm_summary_tables','common.medication_panels','common.cmc_ea1c_runner','common.reviewer_scope','main.fig06_metabolic_model','fig06_metabolic_model','prepare_two_versions','cgm_external_updates'] or name=='cgm_revision' or name.startswith('cgm_revision.'):
            sys.modules.pop(name,None)
    importlib.invalidate_caches()
    path=root/'python/setup/workbench.py'
    module=types.ModuleType('workbench');module.__file__=str(path);module.__package__=''
    exec(compile(path.read_text(),str(path),'exec'),module.__dict__)
    sys.modules['workbench']=module
    return module.Session
