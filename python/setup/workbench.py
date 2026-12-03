"""Manuscript-level entry points. No raw-model refit is performed by default.
A fresh namespace per artifact prevents late notebook cells overriding earlier helpers.
"""
from pathlib import Path
from datetime import datetime
from types import SimpleNamespace
import argparse, json, hashlib, sys, importlib.util, traceback, contextlib, os, re
import numpy as np
import pandas as pd

PACKAGE_ROOT = Path(__file__).resolve().parents[2]
if str(PACKAGE_ROOT/'python') not in sys.path: sys.path.insert(0,str(PACKAGE_ROOT/'python'))
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)

ALIASES = {'TIR':'70_to_180','TITR':'TITR','TAR':'above_180','HBGI':'hbgi',
           'TBR':'below_70','LBGI':'lbgi','CV':'cv_glu','MAGE':'mage'}
ORDER = ['SE','EHHR','MH','HHV','HLV']
LABELS = {'Stable_euglycemic':'SE','Euglycemic_high-hyporisk':'EHHR','EHH':'EHHR',
          'Mild_hyperglycemic':'MH','Hyperglycemic_high-variability':'HHV',
          'Hyperglycemic_low-variability':'HLV'}
ORAL = ['Metformin','Dppiv','SU','SGLT2i','TZD']
ARTIFACT_ALIASES = {'Sup05D': 'S7_S8_Sup05DG', 'Sup05G': 'S7_S8_Sup05DG', 'Fig04B': 'Fig04BD', 'Fig04D': 'Fig04BD', **{f'Fig04{x}': 'Fig04EFG' for x in 'EFG'}, **{f'Fig06{x}': 'Fig06CEFG' for x in 'CEFG'}, **{f'Sup06{x}': 'Sup06ABC' for x in 'ABC'}, **{f'Sup06{x}': 'Sup06DI' for x in 'DEFGHI'}, **{f'Sup10{x}': 'Sup10BD' for x in 'BD'}, **{f'Sup10{x}': 'Sup10CEFG' for x in 'CEFG'}, **{f'Fig05{x}': 'Fig05' for x in 'ABCDEFGHI'}, 'Response04_06A': 'Sup03', 'ResponseTable04_06': 'TableS03', 'ResponseTable04_07': 'TableS04', 'Sup04B': 'Sup04BC', 'Sup04C': 'Sup04BC'}
# These are preserved source candidates; do not imply they reproduce the current methods.
REVIEW_GATED = {'Sup09', 'Sup10BD', 'Sup10CEFG', 'Response04_04', 'Fig07D'}

# VERIFIED_FOLLOWUP_ABC_V1: uploaded final archive labels Sup10B/C as HbA1c-only.
ARTIFACT_ALIASES.pop('Sup10B', None)
ARTIFACT_ALIASES.pop('Sup10C', None)
REVIEW_GATED.discard('Fig07D')


def artifact_key(value):
    """Accept Fig6C / Fig. 6C / S5D / Table S7 / Response 4-4."""
    text=re.sub(r'[\s./]', '', str(value)).lower()
    if match:=re.fullmatch(r'fig(?:ure)?0*(\d+)([a-z]*)',text):
        value=f'Fig{int(match[1]):02d}{match[2].upper()}'
    elif match:=re.fullmatch(r'(?:sup(?:plementary)?(?:fig(?:ure)?)?|s)0*(\d+)([a-z]*)',text):
        value=f'Sup{int(match[1]):02d}{match[2].upper()}'
    elif match:=re.fullmatch(r'table(s?)0*(\d+)',text):
        value=f'Table{match[1].upper()}{int(match[2]):02d}'
    elif match:=re.fullmatch(r'response0*(\d+)[_-]0*(\d+)([a-z]?)',text):
        value=f'Response{int(match[1]):02d}_{int(match[2]):02d}{match[3].upper()}'
    return ARTIFACT_ALIASES.get(value,value)


def normalize_ids(s):
    s=s.astype('string').str.strip().str.replace(r'\.0$','',regex=True)
    if s.isna().any() or s.eq('').any(): raise ValueError('Missing participant ID')
    return s


def canonical_raw(df, cohort, scale):
    if scale!='raw':
        raise ValueError(f'{cohort}: configure a verified RAW input. No guessed inverse log transformation is applied.')
    df=df.copy()
    for standard,alias in ALIASES.items():
        raw_candidates=list(dict.fromkeys([standard+'_raw',alias+'_raw']))
        raw_candidates=[c for c in raw_candidates if c in df]
        candidates=raw_candidates or [c for c in dict.fromkeys([standard,alias]) if c in df]
        if not candidates: raise KeyError(f'{cohort}: raw {standard} missing')
        values=pd.to_numeric(df[candidates[0]],errors='raise')
        for c in candidates[1:]:
            if not np.allclose(values,pd.to_numeric(df[c],errors='raise'),equal_nan=True):
                raise ValueError(f'{cohort}: conflicting aliases {candidates}; resolve before plotting')
        df[standard]=values.replace([np.inf,-np.inf],np.nan)
        df[alias]=df[standard]
        if df[standard].dropna().lt(0).any():raise ValueError(f'{cohort}: negative raw CGM {standard}')
    total=df[['TIR','TAR','TBR']].sum(axis=1,min_count=3).dropna()
    if total.empty or not np.allclose(total,100,atol=.15,rtol=0):
        raise ValueError(f'{cohort}: TIR+TAR+TBR not approximately 100; check raw/model mixing')
    for c in ['TIR','TITR','TAR','TBR']:
        if df[c].dropna().gt(100.01).any():raise ValueError(f'{cohort}: invalid percent {c}')
    return df


class Session:

    # RUN_LIFECYCLE_V1
    def start_new_run(self):
        from common.run_lifecycle import start_new_run
        return start_new_run(self)

    def _ensure_run_directory(self):
        from common.run_lifecycle import ensure_run_ready
        ensure_run_ready(self)

    def __init__(self,config_path=None,output=None):
        from common.publication_style import reload_style
        reload_style()
        self.root=PACKAGE_ROOT
        self.config_path=Path(config_path or self.root/'config/project.json')
        self.config=json.loads(self.config_path.read_text())
        self.registry={x['key']:x for x in json.loads((self.root/'config/artifacts.json').read_text())}
        output=output or self.config['output_root']
        self.output=self.resolve(output)/datetime.now().strftime('run_%Y%m%d_%H%M%S_%f')
        self.output.mkdir(parents=True,exist_ok=True)
        (self.output/'config_used.json').write_text(json.dumps(self.config,ensure_ascii=False,indent=2))
        self.data={}; self.executed={}; self.revision_pipe=None; self.reviewed=set()
        self._force_revision=False
        for p in [self.root/'python',self.root/'engine/code']:
            if str(p) not in sys.path:sys.path.insert(0,str(p))
        self.load_inputs()

    def resolve(self,p):
        p=Path(p).expanduser()
        return p if p.is_absolute() else self.root/p

    def path(self,key):
        # Explicit project.json paths always take precedence. These are exact
        # historical source paths, not a search for the newest file.
        defaults = {
            'structural_raw': 'results_ref_query_pipeline_v2/ddrtree_inputs/ref_ddrtree_input_8vars.csv',
            'structural_coordinates': 'results_ref_query_pipeline_v2/ddrtree_inputs/ddrtree_output.csv',
            'dimension_coordinates_dir': 'results_ref_query_pipeline_v2/ddrtree_inputs/revision/dimension_comparison',
            'dimension_statistics': 'results_ref_query_pipeline_v2/ddrtree_inputs/revision/dimension_comparison/tables/DDRTree_1D_to_4D_structural_metrics.csv',
            'embedding_statistics': 'results_ref_query_pipeline_v2/ddrtree_inputs/revision_4_7_8/tables/embedding_quality_metrics_common_7671.csv',
        }
        inputs = self.config['inputs']
        v = inputs.get(key)
        if key == 'kp' and not v:
            v = inputs.get('ref')
        if key == 'structural_labels' and not v:
            v = inputs.get('ref')
        if not v and key in defaults:
            v = self.resolve(self.config['project_root']) / defaults[key]
        if not v:
            raise FileNotFoundError(f'config/project.json inputs.{key} is empty')
        p = self.resolve(v)
        exists = p.is_dir() if key in ['dimension_coordinates_dir','independent_cmc_dir'] else p.is_file()
        if not exists:
            raise FileNotFoundError(f'{key}: {p}')
        return p

    def input_requirements(self, u):
        missing = []
        for key in u['inputs']:
            try: self.path(key)
            except FileNotFoundError: missing.append(key)
        options = u.get('input_alternatives', [])
        if options:
            option_missing = []
            for option in options:
                absent = []
                for key in option:
                    try: self.path(key)
                    except FileNotFoundError: absent.append(key)
                option_missing.append(absent)
            if not any(not group for group in option_missing):
                missing.append(' OR '.join(' + '.join(group) for group in option_missing))
        return missing

    def load_inputs(self):
        audit=[]
        for key in ['cmc','ref','followup']:
            try:p=self.path(key)
            except FileNotFoundError as e:
                audit.append({'input':key,'status':'missing','detail':str(e)});continue
            ids=self.config['id_columns'][key]
            df=pd.read_csv(p,dtype={ids:'string'})
            if ids not in df:raise KeyError(f'{key}: specified ID column {ids} is missing')
            df[ids]=normalize_ids(df[ids])
            df=canonical_raw(df,key,self.config['input_scales'][key])
            if key!='followup' and df[ids].duplicated().any():raise ValueError(f'{key}: duplicated true IDs')
            if key=='cmc':
                df['ID']=df[ids];df['id']=df[ids]
                from common.cmc_policy import mapping_digest
                expected=self.config.get('cmc_mapping_provenance',{}).get('id_mapping_sha256')
                if expected and mapping_digest(df)!=expected:
                    raise ValueError('CMC ID-aligned mapping differs from the approved latest source; counts alone are insufficient')
                g='mapped_clinical_cluster'
                df[g]=df[g].astype('string').str.strip().replace(LABELS)
                counts=df[g].value_counts().reindex(ORDER,fill_value=0)
                if len(df)!=832 or counts.tolist()!=[27, 77, 109, 141, 478]:
                    raise ValueError(f'CMC canonical version mismatch: {counts.to_dict()}')
                if not df[ORAL].isin([0,1]).all().all():raise ValueError('Oral medication use codes must be 0/1 and complete')
                nmed=df[ORAL].sum(axis=1)
                if 'Medication_Count' in df and not pd.to_numeric(df.Medication_Count,errors='raise').eq(nmed).all():
                    raise ValueError('Medication_Count is not the five oral-class count; do not silently replace')
                df['Medication_Count']=nmed
                # HOMA_B numeric parsing fix (including Unicode minus).
                homab_text = df["HOMA_B"].astype("string").str.strip().str.replace("\u2212", "-", regex=False)
                missing_homab = homab_text.str.lower().isin(["", "na", "nan", "n/a", "none", "null", "<na>"])
                df["HOMA_B"] = pd.to_numeric(homab_text.mask(missing_homab), errors="raise").astype(float)
                from common.cmc_policy import apply_homa_policy
                df,homa_audit=apply_homa_policy(df)
                homa_audit.to_csv(self.output/'CMC_HOMA_eligibility.csv',index=False)
            elif key=='ref':
                df['id']=df[ids]
                required=['DDR_dim1','DDR_dim2','Pseudotime','State','clinical_cluster']
                if not set(required).issubset(df):raise ValueError('REF must include exact stored coordinates and phenotype annotations')
                if len(df)!=7671:raise ValueError('Expected final REF 7671; do not refit or silently filter')
                df['clinical_cluster']=df.clinical_cluster.astype('string').str.strip().replace(LABELS)
                if not df.clinical_cluster.isin(ORDER).all():raise ValueError('Unknown REF labels')
            else:
                df['original_id']=df[ids]
                if 'visit_serial' not in df:raise ValueError('CREDO visit_serial required')
                if df.duplicated(['original_id','visit_serial']).any():raise ValueError('Duplicate CREDO person-visit rows')
                if len(df)!=72 or df.original_id.nunique()!=24:raise ValueError('Expected 72 visits from 24 participants')
                if not df.visit_serial.isin(['V1','V2','V3']).all():raise ValueError('Expected V1/V2/V3')
                if not df.groupby('original_id').visit_serial.nunique().eq(3).all():raise ValueError('Expected three visits for every participant')
                if 'mapped_clinical_cluster' in df:df['mapped_clinical_cluster']=df.mapped_clinical_cluster.replace(LABELS)
            self.data[key]=df
            df.to_csv(self.output/f'{key}_frozen_input.csv',index=False)
            audit.append({'input':key,'status':'loaded','n':len(df),'path':str(p),
                          'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
        pd.DataFrame(audit).to_csv(self.output/'input_audit.csv',index=False)

    def inventory(self):
        rows=[]
        for u in self.registry.values():
            missing=self.input_requirements(u)
            rows.append({'key':u['key'],'title':u['title'],'status':u['status'],
                         'missing_inputs':', '.join(missing),'edit_file':u['path']})
        df=pd.DataFrame(rows);df.to_csv(self.output/'availability.csv',index=False);return df

    def namespace(self,key):
        self._ensure_run_directory()
        import matplotlib.pyplot as plt, seaborn as sns
        from scipy.stats import wilcoxon, spearmanr, pearsonr
        from IPython.display import display
        out=self.output/key;out.mkdir(parents=True,exist_ok=True)
        from common.covariate_models import set_audit_dir
        set_audit_dir(out)
        ns={'__name__':'__cgm_panel__','SESSION':self,'PACKAGE_ROOT':self.root,'FIGDIR':out,'OUTDIR':out,
            'WORKDIR':self.resolve(self.config['project_root']),'Path':Path,'pd':pd,'np':np,
            'plt':plt,'sns':sns,'display':display,'wilcoxon':wilcoxon,'spearmanr':spearmanr,'pearsonr':pearsonr,
            'PLOT_SCALE':.8}
        for f in ['source_settings.py','source_helpers.py']:
            p=self.root/'python/common'/f;exec(compile(p.read_text(),str(p),'exec'),ns)
        ns.update(RAW_CGM_PLOT_COLS=list(ALIASES),ref_cgm_plot_cols=list(ALIASES),
                  cgm_plot_cols_raw=list(ALIASES),cgm_title_map_raw={k:k for k in ALIASES},
                  cluster2_order_raw=ORDER,cluster2_color_map_raw=ns['cluster2_color_map'],
                  patient_id_col='ID',ref_id_col='id',dm_col='OGTT_DM_Type',
                  title_map=ns['title_map_emr'])
        ns['dm_order_ref']=ns['estimated_dm_type_order']
        ns['dm_palette_ref']=ns['estimated_dm_type_palette']
        if 'ref' in self.data:
            r=self.data['ref'].copy(deep=True)
            e=next((x for x in ['eA1C','eA1c'] if x in r),None)
            if e:
                r['eA1C']=pd.to_numeric(r[e],errors='raise')
                r=ns['normalize_ref_ea1c_dm_type'](r,'eA1C')
            r['plot_cluster2']=r.clinical_cluster;r['plot_state']=r.State;r['plot_pseudotime']=r.Pseudotime
            ns.update(robs=r,robs_plot=r.copy(),ref_df=r.copy(),ref_obs=r.copy(),df_ref_raw=r.copy(),ref=SimpleNamespace(obs=r,n_obs=len(r)))
        if 'cmc' in self.data:
            q=self.data['cmc'].copy(deep=True)
            q.attrs['_cgm_cohort']='CMC'
            # Keep the source clinical DM_Type; create only the display field here.
            if 'DM_Type' in q:
                raw=q.DM_Type.astype('string').str.replace(r'\.0$','',regex=True)
                labels=raw.replace({'1':'NGT','3':'preDM','2':'DM'})
                if not labels.dropna().isin(['NGT','preDM','DM']).all():raise ValueError('Unknown CMC DM_Type coding')
                q['OGTT_DM_Type']=labels
            q['plot_cluster2']=q.mapped_clinical_cluster
            q['plot_state']=q.mapped_State;q['plot_pseudotime']=q.mapped_Pseudotime
            ns.update(qobs=q,qobs_plot=q.copy(),qobs_pt=q.copy(),df_for_violin=q.copy(),
                      df_patient_raw=q.copy(),CMC_patient=SimpleNamespace(obs=q,n_obs=len(q)),
                      branch_title_map=ns['title_map_emr'],patient_cgm_plot_cols=list(ALIASES))
        if 'followup' in self.data:
            fu=self.data['followup'].copy(deep=True)
            remission=self.config['canonical_remission_column']
            if remission in fu:
                label=fu[remission].astype('string').str.lower().replace({'true':'1','false':'0','1.0':'1','0.0':'0'})
                if not label.dropna().isin(['0','1']).all():raise ValueError('Unknown canonical remission coding')
                fu[remission]=label.map({'1':True,'0':False}).astype('boolean')
                count=fu.groupby('original_id')[remission].nunique(dropna=False)
                if not count.eq(1).all():raise ValueError('Remission classification differs across visits')
                ns['remission_df']=fu[['original_id',remission]].drop_duplicates()
            fu['visit_order']=fu.visit_serial.map({'V1':1,'V2':2,'V3':3})
            fu['plot_cluster2']=fu.mapped_clinical_cluster.replace({'EHH':'EHHR'})
            ns.update(followup_obs_model=fu,followup_plot_obs=fu.copy(),
                      VISIT_ORDER=['V1','V2','V3'],VISIT_COLORS=dict(CGM_VISIT_COLORS),
                      VISIT_LABELS={'V1':'Baseline','V2':'6 weeks','V3':'12 weeks'},
                      VISIT_MARKERS=dict(CGM_VISIT_MARKERS),
                      CLUSTER_ORDER=ORDER,CLUSTER_ORDER_ABBR=ORDER,CLUSTER_COLORS=ns['cluster2_color_map'],
                      CLUSTER_COLORS_ABBR=ns['cluster2_color_map'],
                      FU_CLUSTER_COLORS=ns['cluster2_color_map'],KEY_METRICS=list(ALIASES),
                      FU_STYLE_FIGDIR=out,FU_POINT_SIZE=48,FU_REF_POINT_SIZE=12,FU_REF_COLOR='#D3D3D3',
                      FU_REF_ALPHA=1.,FU_ALPHA=.92,FU_EDGE_LW=.35,FU_LINE_LW=.85)
            ns['FU_VISIT_COLORS_USE']=ns['VISIT_COLORS'];ns['FU_VISIT_MARKERS_USE']=ns['VISIT_MARKERS']
            p=self.root/'python/common/fu_helpers.py';exec(compile(p.read_text(),str(p),'exec'),ns)
        return ns

    def run(self,key,rerun=False,allow_unverified=False):
        self._ensure_run_directory()
        key=artifact_key(key)
        rerun=bool(rerun or self._force_revision)
        if key not in self.registry:raise KeyError(f'Unknown artifact {key}; see session.inventory()')
        if key in self.executed and not rerun:
            print('Reusing completed output:', self.executed[key])
            print('Use session.show('+repr(key)+') to display it, or rerun=True after editing.')
            return self.executed[key]
        u=self.registry[key]
        if rerun:
            group=u.get('shared_execution_group',key)
            for old in list(self.executed):
                if self.registry[old].get('shared_execution_group',old)==group:
                    self.executed.pop(old,None)
        for inp in u['inputs']:self.path(inp)
        if u['status'] == 'coauthor_excluded':
            raise RuntimeError(f'{key}: 공저자 담당으로 실행 목록에서 제외했습니다.')
        if key in REVIEW_GATED and not allow_unverified:
            raise RuntimeError(f'{key}: {u["note"]}\nReview source first. allow_unverified=True runs the preserved candidate, not a validated final implementation.')
        if rerun:
            # Reload panel implementation modules after edits in a live notebook.
            for name in ['main.fig06_metabolic_model','prepare_two_versions','plot_style']:
                sys.modules.pop(name,None)
            importlib.invalidate_caches()
        ns=self.namespace(key);p=self.root/u['path']
        ns['__file__']=str(p)
        import matplotlib.pyplot as plt,seaborn as sns
        from common.publication_style import apply_source_style, rendering, STYLE, STYLE_PATH
        previous_force=self._force_revision
        previous_outputs=set(self.executed)
        self._force_revision=rerun
        self._run_depth=getattr(self,"_run_depth",0)+1
        try:
            with plt.rc_context(), rendering(key):
                apply_source_style()
                # Legacy global RNG seed affects any code using np.random in this scope (not just jitter).
                state=np.random.get_state();np.random.seed(20261119)
                try:exec(compile(p.read_text(),str(p),'exec'),ns)
                finally:np.random.set_state(state)
            from common.reviewer_scope import scope_for
            metadata={'analysis_scope':scope_for(key), 'artifact':key,'source':u['path'],
                      'source_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),
                      'input_keys':u['inputs'],'rerun':rerun,
                      'response_sections':u.get('response_sections',[]),
                      'shared_execution_group':u.get('shared_execution_group',key),
                      'implementation_paths':u.get('implementation_paths',[]),
                      'code_tree_sha256':self.code_fingerprint(),
                      'style_version':STYLE['version'],
                      'style_sha256':hashlib.sha256(STYLE_PATH.read_bytes()).hexdigest(),
                      'related_outputs':{k:str(v) for k,v in self.executed.items()
                                         if k not in previous_outputs},
                      'reviewer_outputs':str(self.output/'reviewer_runs') if self.revision_pipe else None}
            (self.output/key/'RUN_INFO.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2))
            self.executed[key]=self.output/key
            return self.executed[key]
        except Exception:
            (self.output/key/'error.txt').write_text(traceback.format_exc());raise
        finally:
            self._force_revision=previous_force
            self._run_depth=max(0,getattr(self,"_run_depth",1)-1)

    def try_run(self,key):
        """Notebook Run All: missing inputs/known review gates are reported, not hidden."""
        k=artifact_key(key);u=self.registry[k]
        if u['status'] in ['coauthor_excluded','external_artwork','external_runtime','missing_source','missing_final_source','missing_final_table_generator','source_needed'] or k in REVIEW_GATED:
            print(f'[NOT RUN] {k}: {u["note"]}');return
        try:return self.run(key)
        except FileNotFoundError as e:print(f'[MISSING INPUT] {k}: {e}')

    def code_fingerprint(self):
        rows=[]
        for folder in ['python','R','engine/code','config']:
            for p in sorted((self.root/folder).rglob('*')):
                if p.is_file() and p.suffix in ['.py','.R','.json']:
                    rows.append(str(p.relative_to(self.root))+':'+hashlib.sha256(p.read_bytes()).hexdigest())
        return hashlib.sha256('\n'.join(rows).encode()).hexdigest()

    def trace(self,key):
        """Locate the code, inputs, reviewer relation and shared executions."""
        k=artifact_key(key);u=self.registry[k];group=u.get('shared_execution_group',k)
        rows=[{'item':'artifact','value':k}, {'item':'title','value':u['title']},
              {'item':'reviewer','value':', '.join(u.get('response_sections',[])) or 'No verified response counterpart'},
              {'item':'shared_execution','value':group},
              {'item':'related_entries','value':', '.join(a['key'] for a in self.registry.values() if a.get('shared_execution_group',a['key'])==group)},
              {'item':'status','value':u['status']},{'item':'note','value':u.get('note','')}]
        for path in u.get('implementation_paths',[u['path']]):rows.append({'item':'edit_file','value':str(self.root/path)})
        for inp in u['inputs']:rows.append({'item':'input:'+inp,'value':str(self.config['inputs'].get(inp,'<unset or fallback>'))})
        return pd.DataFrame(rows)

    def output_files(self,key):
        k=artifact_key(key);u=self.registry[k];roots=[self.output/k]
        # SUP05EF_OUTPUT_LINKS_V1
        roots.extend(self.output/a for a in u.get('output_artifacts',[]))
        for section in (u.get('response_sections',[]) if u.get('include_response_outputs',True) else []):
            roots.append(self.output/'reviewer_runs'/'responses'/section)
        for canonical in ['Fig05','Sup04A','S7_S8_Sup05DG']:
            if u.get('shared_execution_group')==canonical:roots.append(self.output/canonical)
        files=sorted(set(p for root in roots if root.exists() for p in root.rglob('*') if p.is_file()))
        frame=pd.DataFrame([{'file':str(p),'bytes':p.stat().st_size} for p in files])
        # R49_CURRENT_IMAGES_V1
        if u.get('shared_execution_group')=='revision:4-9':
            from cgm_revision.response49_plotting import visible_files
            frame=visible_files(frame,self.output/'reviewer_runs/responses/4-9/current_figures.json')
        # R410_DISPLAY_ORDER_V2: sort sibling single-outcome files for display.
        if '4-10' in u.get('response_sections',[]) and not frame.empty:
            import re as _re410
            def _key410(name):
                p=Path(name)
                hits=_re410.findall(r'(?i)(?<![a-z])(Matsuda|DI|IGI)(?![a-z])',p.stem)
                unique={h.lower() for h in hits}
                if len(unique)==1:
                    metric=next(iter(unique))
                    family=_re410.sub(r'(?i)(?<![a-z])(Matsuda|DI|IGI)(?![a-z])','OUTCOME',p.stem)
                    return (str(p.parent),family,{'matsuda':0,'di':1,'igi':2}[metric],p.suffix)
                return (str(p.parent),p.stem,-1,p.suffix)
            frame=frame.iloc[sorted(range(len(frame)),key=lambda i:_key410(frame.iloc[i]['file']))].reset_index(drop=True)
        return frame

    def show(self,key,max_figures=6):
        """Display saved results without rerunning models; no PNG file is written."""
        from IPython.display import display, HTML, Image
        from PIL import Image as PILImage
        import io
        files=self.output_files(key)
        if files.empty:print('No saved output:',key);return
        display(files)
        shown=set();n=0
        for name in files.file:
            p=Path(name)
            if p.suffix.lower() in ['.tif','.tiff'] and p.stem not in shown and n<max_figures:
                with PILImage.open(p) as im:
                    im=im.convert('RGB');im.thumbnail((1400,1400));buf=io.BytesIO();im.save(buf,format='PNG')
                display(Image(data=buf.getvalue()));shown.add(p.stem);n+=1
        tables=[Path(p) for p in files.file if p.endswith('.html')]
        if tables:
            for p in tables[:3]:display(HTML(p.read_text()))
        elif not shown:
            for name in [p for p in files.file if p.endswith('.csv')][:3]:display(pd.read_csv(name).head(40))

    def load_external(self,key):
        p=self.path(key);spec=importlib.util.spec_from_file_location('cgm_external_updates',p)
        m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m);return m

    def run_revision(self,section):
        # These comments reuse manuscript analysis exactly; legacy duplicate blocks are not called.
        self._ensure_run_directory()
        canonical={'3-2':'Fig05','6-4':'S7_S8_Sup05DG','6-6':'Sup04A'}
        if section in canonical:return self.run(canonical[section])
        if self.revision_pipe is None:
            for inp in ['cmc','ref']:self.path(inp)
            from cgm_revision.core import Config
            from cgm_revision.pipeline import RevisionPipeline
            overrides={'ref_raw':self.output/'ref_frozen_input.csv',
                       'ref_coordinates':self.output/'ref_frozen_input.csv',
                       'ref_labels':self.output/'ref_frozen_input.csv'}
            for key in ['followup','newmetrics','independent_cmc_dir']:
                try:overrides[key]=self.path(key)
                except FileNotFoundError:pass
            # CANONICAL_REF_RDS_INPUT_V1
            canonical_rds=self.config['inputs'].get('canonical_ref_rds')
            if canonical_rds:overrides['canonical_ref_rds']=self.path('canonical_ref_rds')
            graph=self.config['inputs'].get('saved_graph_rds')
            cfg=Config(project=self.resolve(self.config['project_root']),cmc_file=self.output/'cmc_frozen_input.csv',
                       output=self.output/'reviewer_runs',cmc_id_column='ID',ref_id_column='id',
                       mapping_mode='current',expected_cmc_n=832,ref_scale='raw',overrides=overrides,
                       saved_graph_rds=self.resolve(graph) if graph else None,
                       r_command=self.config.get('r_command'),run_reference_refits=self.config.get('run_reference_refits',False))
            self.revision_pipe=RevisionPipeline(cfg)
            self.revision_pipe.prepare()
        if self.revision_pipe.status.get(section,{}).get('status')=='completed' and not self._force_revision:
            return self.revision_pipe.outputs_for(section)
        return self.revision_pipe.run(section)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--config');p.add_argument('--output');p.add_argument('--run');p.add_argument('--allow-unverified',action='store_true')
    a=p.parse_args();s=Session(a.config,a.output)
    if a.run:print(s.run(a.run,allow_unverified=a.allow_unverified))
    else:print(s.inventory().to_string(index=False))
