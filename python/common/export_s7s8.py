from pathlib import Path
import shutil
import pandas as pd
from IPython.display import display

def export_table(session,out,key):
    session.run('S7_S8_Sup05DG',rerun=session._force_revision)
    parent=Path(session.output)/'S7_S8_Sup05DG';out=Path(out);out.mkdir(parents=True,exist_ok=True)
    stem='Table_S7' if key=='TableS07' else 'Table_S8'
    for version in ['A_BH29_medication_descriptive','B_BH30_medication_included']:
        src=parent/version;dest=out/version;dest.mkdir(parents=True,exist_ok=True)
        paths=list(src.glob(stem+'*'))
        if not paths:raise FileNotFoundError('Expected shared table files: '+str(src/stem))
        for p in paths:
            if p.is_file():shutil.copy2(p,dest/p.name)
        stat=src/'S7_statistics_exact.csv'
        if stat.is_file():shutil.copy2(stat,dest/stat.name)
        print(key,version,':',dest/(stem+'.html'))
        display(pd.read_csv(dest/(stem+'.csv')))
    for name in ['audit.json','group_statistics_exact.csv','version_summary.csv']:
        if (parent/name).exists():shutil.copy2(parent/name,out/name)
