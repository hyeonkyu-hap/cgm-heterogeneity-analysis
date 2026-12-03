"""Single current publication set for Response4-9 and its manuscript aliases."""
from pathlib import Path
import hashlib,json,shutil,time
import numpy as np
import pandas as pd

FIGURES=('FIGURE_PATH','CLINICAL_FIGURE_PATH','PHENOTYPE_FIGURE_PATH','SUPPORT_FIGURE_PATH')
EXPECTED_ARCHIVE_SHA='e4c924ea52837433d14f8d1f03bd93c58601bb444804140b99b1e7e394c0e24e'

def keyed(d):
    col=next((c for c in ['_id_key','id','ID'] if c in d),None)
    if col is None:raise ValueError('Missing ID for coordinate verification')
    x=d.copy();x.index=x[col].astype('string').str.strip().str.replace(r'\.0+$','',regex=True)
    if x.index.has_duplicates or x.index.isna().any():raise ValueError('Invalid coordinate IDs')
    return x

def check_coordinates(pipe,ns):
    source=Path(pipe.config.overrides['independent_cmc_dir'])/'CMC_independent_DDRTree_coordinates_robust_root.csv'
    if hashlib.sha256(source.read_bytes()).hexdigest()!=EXPECTED_ARCHIVE_SHA:
        raise ValueError('4-9 is not connected to the selected 20260929 archive. Apply the earlier coordinate patch first.')
    coords=keyed(pd.read_csv(source,dtype={'id':'string','ID':'string'}))
    names=['CMC_DDR_dim1','CMC_DDR_dim2'] if 'CMC_DDR_dim1' in coords else ['DDR_dim1','DDR_dim2']
    for name in ['comparison_data','analysis_final']:
        frame=keyed(ns[name])
        if set(frame.index)!=set(coords.index):raise ValueError('Stale 4-9 namespace IDs; rerun Response04_09')
        if not np.allclose(frame[['CMC_DDR_dim1','CMC_DDR_dim2']].to_numpy(float),coords.loc[frame.index,names].to_numpy(float),rtol=1e-10,atol=1e-10):
            raise ValueError('Stale 4-9 namespace coordinates; rerun Response04_09')
    return source

def publish(pipe,ns):
    source=check_coordinates(pipe,ns)
    candidates=[]
    for key in FIGURES:
        stem=Path(ns[key])
        for ext in ['.pdf','.tiff']:
            p=stem.with_suffix(ext)
            if not p.is_file():raise FileNotFoundError(p)
            candidates.append(p)
    target=pipe.responses/'4-9';target.mkdir(parents=True,exist_ok=True)
    figures=target/'figures'
    if figures.exists():
        old=pipe.config.output/'previous_response_runs'/('4-9-figures_'+str(time.time_ns()))
        old.parent.mkdir(parents=True,exist_ok=True);shutil.move(str(figures),str(old))
    figures.mkdir()
    rows=[]
    for p in candidates:
        dest=figures/p.name;shutil.copy2(p,dest)
        rows.append({'file':str(dest),'source':str(p),'sha256':hashlib.sha256(dest.read_bytes()).hexdigest()})
        style=Path(str(p)+'.style.json')
        if style.is_file():shutil.copy2(style,figures/style.name)
    (target/'current_figures.json').write_text(json.dumps({'coordinate_source':str(source),'files':rows,
        'independent_plot_coordinates':'original independent coordinates; no Procrustes rotation for display',
        'statistics':'unchanged; Procrustes-aligned coordinates retained for original comparison statistics'},indent=2))
    print('Current 4-9 figures:',figures)
    return figures

def visible_files(frame,manifest_path):
    """Exclude stale images from older artifact folders and name-suffixed copies."""
    if frame.empty:return frame
    path=Path(manifest_path)
    if not path.is_file():return frame
    keep={str(Path(r['file']).resolve()) for r in json.loads(path.read_text())['files']}
    images={'.pdf','.png','.tiff','.tif','.svg'}
    mask=[Path(p).suffix.lower() not in images or str(Path(p).resolve()) in keep for p in frame.file]
    return frame.loc[mask].reset_index(drop=True)

def redraw(session,root):
    pipe=getattr(session,'revision_pipe',None)
    ns=getattr(pipe,'namespaces',{}).get('4-9')
    if ns is None:raise RuntimeError('No completed 4-9 namespace. Run session.run("Response04_09", rerun=True), then session.show("Response04_09").')
    check_coordinates(pipe,ns)
    # Read only existing plot sections; no model/statistical blocks are executed.
    text=(Path(root)/'engine/code/analyses/response_4_9.py').read_text()
    import re
    chunks=re.split(r'(?m)^# %% SOURCE_BLOCK (\d+)\n',text)
    blocks=dict(zip(chunks[1::2],chunks[2::2]))
    from common.publication_style import rendering
    for number in [349,350,351,352]:
        block=blocks[str(number)]
        if number==349:start=block.index('PHENOTYPE_ORDER = [',block.index('# 12. Figure'))
        elif number==351:start=block.index('PHENOTYPE_COLORS = ',block.index('# 8. Independent embedding'))
        else:start=block.index('fig, axes = plt.subplots(')
        end=block.index('plt.close(fig)',start)+len('plt.close(fig)')
        with rendering('Response04_09'):
            exec(compile(block[start:end],f'4-9_plot_only_{number}','exec'),ns)
    publish(pipe,ns)
    pipe.output_index()
    print('Redrawn four current figures. No DDRTree refit or statistical-test recomputation; original plotting smoothers retained.')
