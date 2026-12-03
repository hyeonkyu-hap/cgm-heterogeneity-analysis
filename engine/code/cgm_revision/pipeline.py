"""Ordered reviewer analyses with fresh namespaces and auditable original sources."""
from pathlib import Path
from datetime import datetime, timezone
import ast, json, re, shutil, subprocess, sys, traceback, time, hashlib
import numpy as np
import pandas as pd
from .core import *

PACKAGE = Path(__file__).resolve().parents[1]
R_SECTIONS = {
 '1-2':['Fig03C_Sup05EF__Response01_02_medication_distribution.R'],
 '1-3':['Response01_03__EA1c_OGTT_EHHR.R'],
 '4-10':['Fig04EFG_Sup06ABC__Response04_10__00_prepare_data.R','Fig04EFG__Response04_10A__01_IGI_Matsuda_plane.R',
          'Fig04EFG__Response04_10A__02_IGI_Matsuda_statistics.R','Sup06ABC__Response04_10B__03_snap_graph_GAM.R',
          'Response04_10__04_branch_physiology_GAM.R','Sup06ABC__Response04_10B__05_2D_GAM_models.R'],
 '4-11':['Fig04EFG_Sup06ABC__Response04_10__00_prepare_data.R','Sup08_TableS11__Response04_11_glycemic_coupling.R'],
 '6-3':['Response06_03__drug_naive_sensitivity.R'],
}
PY_SECTIONS = {
 '1-4':[262,263,264],
 '3-2':[268,269,270,271,272,273,274],
 '4-3':[306,307,310,311,315,317,319,322,323,324],
 '4-4':[334,335,337,338],
 '4-7':list(range(378,396)),
 '4-9':[340,341,342,343,344,345,349,350,351,352],
 '6-4':[284,285,286,287],
 '6-5':list(range(289,301)),
 '6-6':[302,303],
}
FIGURE_SECTION = {
 **{k:'1-2' for k in ['1-2A','1-2B']},**{k:'1-3' for k in ['1-3A','1-3B']},'1-4':'1-4',
 **{f'3-2{x}':'3-2' for x in 'ABC'},**{f'4-3{x}':'4-3' for x in 'ABCDE'},
 **{f'4-4{x}':'4-4' for x in 'ABCD'},**{f'4-6{x}':'4-6' for x in 'AB'},
 **{f'4-7{x}':'4-7' for x in 'ABCD'},**{f'4-9{x}':'4-9' for x in 'ABC'},
 **{f'4-10{x}':'4-10' for x in 'ABC'},**{f'4-11{x}':'4-11' for x in 'AB'},'6-3':'6-3','6-6':'6-6',
}

class Relocate(ast.NodeTransformer):
    def __init__(self, destination, n): self.destination=str(destination);self.n=n
    def visit_Constant(self,node):
        if isinstance(node.value,str):
            node.value=node.value.replace('/CGM_PROJECT',self.destination)
            node.value=node.value.replace('Expected 832','Expected '+str(self.n)).replace('n=832','n='+str(self.n))
        elif isinstance(node.value,int) and node.value==832:node.value=self.n
        return node

class RevisionPipeline:
    def __init__(self,config):
        self.config=config;self.assets=discover_inputs(config)
        # Original source scripts still need their historical directory names internally.
        self.mirror=config.output/'_working'/'project';self.results=self.mirror/'results_ref_query_pipeline_v2'
        self.responses=config.output/'responses';self.responses.mkdir(parents=True,exist_ok=True)
        self.audit=config.output/'audit';self.audit.mkdir(parents=True,exist_ok=True)
        self.logs=config.output/'logs';self.logs.mkdir(exist_ok=True)
        self.status={};self.prepared=False;self._staged=set();self.namespaces={}
        self.old_results=next((p for p in [config.project/'revision/results_ref_query_pipeline_v2',config.project/'results_ref_query_pipeline_v2'] if p.is_dir()),config.project/'revision/results_ref_query_pipeline_v2')

    def preflight(self):
        rows=[{'input':k,'path':str(v) if v else '', 'exists':v is not None and v.exists()} for k,v in self.assets.items()]
        report=pd.DataFrame(rows);report.to_csv(self.audit/'input_preflight.csv',index=False)
        return report

    def prepare(self):
        self.cmc,self.ref,self.manifest=prepare_inputs(self.config,self.assets)
        self.results.mkdir(parents=True,exist_ok=True)
        self.export_inputs()
        self.prepared=True
        return pd.DataFrame({'cohort':['REF','CMC'],'n':[len(self.ref),len(self.cmc)]})

    def export_inputs(self):
        # Both aliases refer to RAW values. Logged inputs have an explicit filename.
        for frame in [self.ref,self.cmc]:
            for c,a in RAW_ALIASES.items():frame[a]=frame[c]
        self.cmc['merge_id']=self.cmc.id
        for name in ['CMC_patient_TOTAL_FINAL_mapped_obs.csv','CMC_patient_TOTAL_FINAL.csv','0606_heterogenity_full_cohort_gmi_FIX.csv','CMC_CGM.csv']:
            self.cmc.to_csv(self.mirror/name,index=False)
        self.ref.to_csv(self.mirror/'REF_mapped_obs_with_clinical_cluster.csv',index=False)
        self.ref.to_csv(self.mirror/'0528_kakao_cgm_summary_filtered_REVISED.csv',index=False)
        d=self.results/'ddrtree_inputs';d.mkdir(exist_ok=True)
        # Older source cells disagree about this filename's scale. Keep RAW here;
        # adapt cells that explicitly require logged model input in python_source().
        self.ref.to_csv(d/'ref_ddrtree_input_8vars.csv',index=False)
        transformed=self.ref.copy()
        for c in ['TAR','HBGI','TBR','LBGI','MAGE']:
            transformed[c]=np.log1p(transformed[c]);transformed[RAW_ALIASES[c]]=transformed[c]
        transformed.to_csv(d/'REF_log1p_model_input.csv',index=False)
        self.ref.to_csv(d/'ddrtree_output.csv',index=False)
        coords=self.results/'ddrtree_TIR_ablation/coordinates';coords.mkdir(parents=True,exist_ok=True)
        self.ref.to_csv(coords/'DDRTree_canonical_coordinates_7671.csv',index=False)
        labels=self.results/'reviewer_1_2_medication_distribution';labels.mkdir(parents=True,exist_ok=True)
        self.ref[['id','clinical_cluster']].rename(columns={'clinical_cluster':'clinical_phenotype'}).to_csv(labels/'REF_7671_clinical_phenotype_labels.csv',index=False)
        phenotype_dir=self.results/'ddrtree_inputs/revision_4_7_8/tables'
        phenotype_dir.mkdir(parents=True,exist_ok=True)
        self.ref.assign(clinical_phenotype=self.ref.clinical_cluster).to_csv(phenotype_dir/'alternative_embedding_coordinates_common_7671.csv',index=False)
        if self.assets.get('newmetrics'):
            shutil.copy2(self.assets['newmetrics'],self.mirror/'0914_kakao_cgm_summary_filtered_newmetrics.csv')
        # Multiplicative zero replacement, delta=0.01 percentage points.
        ilr=self.ref.copy();comp=ilr[['TIR','TAR','TBR']].to_numpy(float)
        comp=comp/comp.sum(axis=1,keepdims=True);zeros=comp==0;nz=zeros.sum(axis=1)
        comp=np.where(zeros,0.0001,comp*(1-nz[:,None]*0.0001))
        if not np.isfinite(comp).all() or (comp<=0).any():raise ValueError('Invalid REF composition for ILR')
        ilr['range_ILR1_TAR_vs_TBR']=np.sqrt(.5)*np.log(comp[:,1]/comp[:,2])
        ilr['range_ILR2_TIR_vs_out_of_range']=np.sqrt(2/3)*np.log(comp[:,0]/np.sqrt(comp[:,1]*comp[:,2]))
        idir=self.results/'reviewer_4_3_compositional_sensitivity';idir.mkdir(exist_ok=True)
        ilr.to_csv(idir/'REF_mapped_obs_with_clinical_cluster_ILR.csv',index=False)
        scale={'raw':['CMC_current_mapped.csv','REF_current_canonical.csv','ref_ddrtree_input_8vars.csv'],
               'log1p':['REF_log1p_model_input.csv'],'skew_metrics':['TAR','HBGI','TBR','LBGI','MAGE']}
        (self.audit/'input_scales.json').write_text(json.dumps(scale,indent=2))

    def stage_reference(self,relative):
        """Copy REF-only model artifacts; never carry previous CMC analyses forward."""
        # CANONICAL_REF_RDS_PATH_V1: explicit model, never silently skip it.
        if relative == 'ddrtree_gridsearch/rds/cds_ncenter_80_gamma_10.rds':
            configured = self.config.overrides.get('canonical_ref_rds')
            source = Path(configured) if configured else self.old_results / relative
            target = self.results / relative
            if not source.is_file() or source.stat().st_size == 0:
                raise FileNotFoundError(
                    'Canonical REF RDS missing: ' + str(source) +
                    '; configure inputs.canonical_ref_rds. No replacement model will be fitted.')
            checksum = sha256(source)
            if target.exists() and sha256(target) != checksum:
                raise ValueError('Staged canonical model differs from the configured RDS: ' + str(target))
            if not target.exists():
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source, target)
            if sha256(target) != checksum:
                raise IOError('Canonical RDS copy checksum mismatch')
            self.audit.mkdir(parents=True, exist_ok=True)
            (self.audit / 'canonical_ref_rds.json').write_text(json.dumps({
                'source': str(source), 'copy': str(target), 'sha256': checksum,
                'purpose': 'original canonical REF model; no refit'}, indent=2))
            self._staged.add(relative)
            return
        if relative in self._staged:return
        source=self.old_results/relative;target=self.results/relative
        if not source.exists():
            self._staged.add(relative);return
        allowed={'.rds','.csv','.npy','.npz','.json','.txt'}
        paths=[source] if source.is_file() else source.rglob('*')
        provenance=[]
        for p in paths:
            if not p.is_file() or p.suffix.lower() not in allowed:continue
            rel=p.relative_to(self.old_results)
            if any('cmc' in part.lower() or 'projection' in part.lower() or 'credo' in part.lower() for part in rel.parts):continue
            dst=self.results/rel
            if dst.exists():continue
            dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dst)
            provenance.append({'source':str(p),'copy':str(dst),'sha256':sha256(p)})
        with (self.audit/'staged_reference_artifacts.jsonl').open('a') as f:
            for x in provenance:f.write(json.dumps(x)+'\n')
        self._staged.add(relative)

    def r_source(self,name):
        source=(PACKAGE.parent.parent/'R'/name).read_text()
        source=source.replace('/CGM_PROJECT',str(self.mirror))
        source=source.replace('nrow(analysis_data) != 832', 'nrow(analysis_data) != '+str(len(self.cmc)))
        source=source.replace('Expected 832 merged rows', 'Expected '+str(len(self.cmc))+' merged rows')
        source=source.replace('_observed_and_fitted_325.csv','_observed_and_fitted_current.csv')
        if name=='Sup08_TableS11__Response04_11_glycemic_coupling.R':
            start=source.index('expected_counts <- c(');end=source.index('outcome_correlations <- cor(',start)
            source=source[:start]+'''historical_counts <- c(435L,325L,325L,325L)
observed_counts <- as.integer(outcome_validation$n_nonmissing)
outcome_validation[, historical_n := historical_counts]
outcome_validation[, changed_from_response := n_nonmissing != historical_n]
fwrite(outcome_validation, file.path(table_dir, "current_vs_historical_outcome_counts.csv"))
print(outcome_validation)

'''+source[end:]
        # Preserve IDs as strings even for leading-zero numeric-looking identifiers.
        source=re.sub(r'\bfread\s*\(', 'read_current_csv(', source)
        header='''# Generated wrapper: current inputs and isolated outputs; original analysis follows.
read_current_csv <- function(file, ..., colClasses = NULL) {
  # Capture explicit caller classes once; infer ID classes only when omitted.
  if (is.null(colClasses)) {
    nm <- names(data.table::fread(file, nrows=0))
    ids <- intersect(nm,c("id","ID","merge_id","original_id","patient_id","id_key"))
    if(length(ids)) colClasses <- list(character=ids)
  }
  data.table::fread(file, ..., colClasses=colClasses)
}
'''
        theme_root=PACKAGE.parent.parent
        header += 'source('+json.dumps(str(theme_root/'R/common/publication_style.R'))+')\ncgm_load_style('+json.dumps(str(theme_root/'config/plot_style.json'))+')\n'
        return header+source+'\nwriteLines(capture.output(sessionInfo()), '+json.dumps(str(self.logs/(Path(name).stem+'_sessionInfo.txt')))+')\n'

    def run_r(self,name):
        cmd=r_command(self.config)
        if not cmd:raise FileNotFoundError('Rscript not found; set CONFIG.r_command=["conda","run","--no-capture-output","-n","base","Rscript"]')
        scripts=self.config.output/'R';scripts.mkdir(exist_ok=True)
        p=scripts/name;p.write_text(self.r_source(name))
        parse=subprocess.run(cmd+['--vanilla','-e','invisible(parse(file='+json.dumps(str(p))+'))'],capture_output=True,text=True)
        if parse.returncode:raise RuntimeError(parse.stderr)
        log=self.logs/(Path(name).stem+'.log')
        print('R:',name,flush=True)
        # Stdout goes to a file so large progress output does not swamp Jupyter.
        with log.open('w') as f:
            result=subprocess.run(cmd+['--vanilla',str(p)],stdout=f,stderr=subprocess.STDOUT,cwd=self.mirror)
        if result.returncode:
            raise RuntimeError(f'{name} failed; log: {log}\n'+log.read_text()[-4500:])
        print('Completed:',name,flush=True)
        return log

    def audit_graph_rds(self):
        """Inspect the exact historical RDS without reusing its stale fitted estimates."""
        p=self.assets.get('saved_graph_rds')
        if p is None:return {'status':'historical_rds_unavailable','action':'refit from original snap_graph_GAM source'}
        cmd=r_command(self.config)
        if not cmd:raise FileNotFoundError('Rscript is required to inspect the historical model')
        target=self.audit/'historical_graph_model_specifications.csv'
        code='''x<-readRDS(commandArgs(TRUE)[1]); out<-list()
for(a in names(x)) for(b in names(x[[a]])) {
 m<-x[[a]][[b]]
 out[[length(out)+1]]<-data.frame(outcome=a,model=b,formula=paste(deparse(formula(m)),collapse=" "),n=nobs(m),class=paste(class(m),collapse="/"))
}
write.csv(do.call(rbind,out),commandArgs(TRUE)[2],row.names=FALSE)
'''
        script=self.audit/'inspect_historical_RDS.R';script.write_text(code)
        result=subprocess.run(cmd+['--vanilla',str(script),str(p),str(target)],capture_output=True,text=True)
        if result.returncode:raise RuntimeError('Cannot inspect the supplied historical RDS: '+result.stderr)
        return pd.read_csv(target)

    def python_source(self,i):
        source_file = json.loads((PACKAGE/'analyses/blocks.json').read_text())[str(i)]
        text = (PACKAGE/'analyses'/source_file).read_text()
        parts = re.split(r"(?m)^# %% SOURCE_BLOCK (\d+)\n", text)
        source = dict(zip(parts[1::2], parts[2::2]))[str(i)]
        tree=ast.parse(source);tree=Relocate(self.mirror,len(self.cmc)).visit(tree)
        source=ast.unparse(ast.fix_missing_locations(tree))
        # sklearn removed squared=False in newer versions; use np.sqrt instead.
        class RMSE(ast.NodeTransformer):
            def visit_Call(self,node):
                self.generic_visit(node)
                if isinstance(node.func,ast.Name) and node.func.id=='mean_squared_error':
                    for k in list(node.keywords):
                        if k.arg=='squared' and isinstance(k.value,ast.Constant) and k.value.value is False:
                            node.keywords.remove(k)
                            return ast.Call(func=ast.Attribute(value=ast.Name(id='np',ctx=ast.Load()),attr='sqrt',ctx=ast.Load()),args=[node],keywords=[])
                return node
        source=ast.unparse(ast.fix_missing_locations(RMSE().visit(ast.parse(source))))
        if i==340:
            source+='\n# Source support routines expect transformed features; transform RAW CMC once.\nfor c in '+repr(['TAR','HBGI','TBR','LBGI','MAGE'])+': cmc_projected[c]=np.log1p(cmc_projected[c])\n'
        return 'from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)\n'+source

    def namespace(self):
        import matplotlib.pyplot as plt, seaborn as sns
        from scipy.stats import pearsonr,spearmanr
        from sklearn.preprocessing import RobustScaler
        from sklearn.neighbors import NearestNeighbors
        from sklearn.metrics import mean_squared_error,r2_score
        try:
            from IPython.display import display
        except ImportError:
            display=print
        ns=dict(np=np,pd=pd,plt=plt,sns=sns,Path=Path,pearsonr=pearsonr,spearmanr=spearmanr,
                RobustScaler=RobustScaler,NearestNeighbors=NearestNeighbors,mean_squared_error=mean_squared_error,r2_score=r2_score,display=display)
        for i in [11,13,15,16,17,18,19,20,21]:
            source=self.python_source(i)
            # Helper patch cell 20 has setup plus function definitions, all needed.
            exec(compile(source,f'original_cell_{i}', 'exec'),ns)
        ns.update(qobs=self.cmc.copy(),robs=self.ref.copy(),df_patient_raw=self.cmc.copy(),df_ref_raw=self.ref.copy(),patient_id_col='id',ref_id_col='id')
        if 'DM_Type' in ns['qobs']:ns['qobs']=ns['normalize_qobs_ogtt_dm_type'](ns['qobs'])
        e=next((x for x in ['eA1C','eA1c'] if x in ns['robs']),None)
        if e:ns['robs']=ns['normalize_ref_ea1c_dm_type'](ns['robs'],e)
        ns['robs']['plot_cluster2']=ns['robs']['clinical_cluster']
        ns['ref_df']=ns['robs'].copy()
        # REF/QOBS expose raw values and clinical metadata; no stale kernel objects.
        return ns

    def run_python(self,indices,ns=None):
        ns=self.namespace() if ns is None else ns
        for i in indices:
            print('Python source cell',i,flush=True)
            exec(compile(self.python_source(i),f'reviewer_source_cell_{i}','exec'),ns)
        return ns

    def prepare_structural(self,section):
        scopes={'4-3':['ddrtree_TIR_ablation','reviewer_4_3_compositional_sensitivity/ILR_7feature_DDRTree'],
                '4-4':['reviewer_4_3_newmetrics'],
                '4-6':['ddrtree_inputs/revision/dimension_comparison','ddrtree_dimension_comparison_original_cds','reviewer_4_6_dimension_sensitivity'],
                '4-7':['ddrtree_inputs/revision'],
                '4-9':[]}
        for relative in scopes.get(section,[]):self.stage_reference(relative)
        if self.config.run_reference_refits:
            self.stage_reference('ddrtree_gridsearch/rds/cds_ncenter_80_gamma_10.rds')
            if section=='4-3':
                for r in ['Response04_03__01_TIR_ablation_fit.R','Response04_03__02_TIR_ablation_order.R','Response04_03__03_ILR_fit.R','Response04_03__04_ILR_order.R']:self.run_r(r)

    def prepare_dimensions(self):
        root=self.results/'ddrtree_dimension_comparison_original_cds/final_orderings'
        target=self.results/'ddrtree_inputs/revision/dimension_comparison';target.mkdir(parents=True,exist_ok=True)
        stability=self.results/'reviewer_4_6_dimension_sensitivity';stability.mkdir(exist_ok=True)
        for dim in [1,2,3,4]:
            name='DDRTree_2D_canonical_exact_7671.csv' if dim==2 else f'DDRTree_{dim}D_canonical_7671.csv'
            path=root/name
            if not path.exists():raise FileNotFoundError(f'Dimension {dim}: {path}; set run_reference_refits=True to rebuild from the canonical CDS')
            frame=pd.read_csv(path,dtype={'id':str});frame['id']=normalize_ids(frame.id)
            cols=['id']+[f'DDR_dim{x}' for x in range(1,dim+1)]
            frame[cols].to_csv(target/f'DDRTree_{dim}D_coordinates.csv',index=False)
            frame=frame.drop(columns=['clinical_cluster','clinical_phenotype'],errors='ignore').merge(self.ref[['id','clinical_cluster']],on='id',validate='one_to_one')
            frame['canonical_phenotype']=frame['clinical_cluster']
            frame.to_csv(stability/f'DDRTREE_{dim}D_embedding_for_phenotype_stability.csv',index=False)

    def run(self,section):
        if section in {'4-6', '4-6A', '4-6B'}:
            raise RuntimeError('Use the current Response04_06A/B entry points in python/reviewer; see its README.md.')
        if not self.prepared:raise RuntimeError('Run pipe.prepare() first')
        started_ns=time.time_ns()
        # RESPONSE_OUTPUT_HISTORY_V1: reruns must not mix old and new figure copies.
        previous=self.responses/section
        if previous.exists():
            history=self.config.output/'previous_response_runs'/(section+'_'+str(started_ns))
            history.parent.mkdir(parents=True,exist_ok=True)
            shutil.move(str(previous),str(history))
        self.status[section]={'status':'running','started':datetime.now(timezone.utc).isoformat()}
        self.write_status()
        try:
            if section in R_SECTIONS:
                if section=='4-10':self.audit_graph_rds()
                for r in R_SECTIONS[section]:self.run_r(r)
            elif section=='4-13':
                # R413_CROSS_SECTIONAL_SCOPE_V1
                from .response413_scope import run_cross_sectional
                run_cross_sectional(self.cmc,self.responses/'4-13',self.config.seed)
            elif section in PY_SECTIONS:
                # PREFLIGHT_CANONICAL_RDS_V1: fail before expensive Python analyses.
                if section == '4-7':
                    self.stage_reference('ddrtree_gridsearch/rds/cds_ncenter_80_gamma_10.rds')
                self.prepare_structural(section)
                ns=self.namespace()
                if section=='3-7':
                    if not self.assets.get('followup'):raise FileNotFoundError('Follow-up data: set CONFIG.overrides["followup"] to the current 72-visit mapped CSV')
                    ns['fu_obs']=pd.read_csv(self.assets['followup']);ns['followup_obs_model']=ns['fu_obs'].copy()
                for i in PY_SECTIONS[section]:
                    if section=='4-4' and i==337 and self.config.run_reference_refits:
                        for r in ['Response04_04__01_alternative_metrics_fit.R','Response04_04__02_alternative_metrics_order.R']:self.run_r(r)
                    if section=='4-9' and i==349:
                        self.stage_independent_cmc()
                    ns=self.run_python([i],ns)
                if section=='4-4':
                    self.stage_reference('ddrtree_gridsearch/rds/cds_ncenter_80_gamma_10.rds')
                    if self.config.run_reference_refits:
                        self.run_r('Response04_04__03_parameter_grid.R')
                        self.run_r('Response04_04__04_selected_40_5_order.R')
                    self.run_r('Response04_04__05_export_information_matrices.R')
                    from .alternative import compare_alternatives
                    compare_alternatives(self)
                if section=='4-7':
                    self.stage_reference('ddrtree_gridsearch/rds/cds_ncenter_80_gamma_10.rds')
                    self.run_r('TableS04__Response04_07D_null_DDRTree.R')
                self.namespaces[section]=ns
            else:raise KeyError('No numeric section: '+section)
            self.collect_outputs(section,started_ns)
            # R49_CURRENT_PUBLICATION_V1
            if section=='4-9':
                from .response49_plotting import publish
                publish(self,self.namespaces[section])
            self.status[section].update(status='completed')
        except Exception as e:
            self.status[section].update(status='failed',error=str(e))
            (self.logs/(section+'_error.txt')).write_text(traceback.format_exc())
            raise
        finally:
            self.status[section]['finished']=datetime.now(timezone.utc).isoformat();self.write_status();self.output_index()
        return self.outputs_for(section)

    def stage_independent_cmc(self):
        from .historical_cmc import stage_independent_cmc
        return stage_independent_cmc(self)

    def run_independent_cmc(self):
        raise RuntimeError('Historical CMC fit source is unverified. Use stage_independent_cmc(); no substitute refit.')

    def write_status(self):
        (self.audit/'execution_status.json').write_text(json.dumps(self.status,ensure_ascii=False,indent=2))

    def output_index(self):
        rows=[]
        for p in self.responses.rglob('*'):
            if p.is_file() and p.suffix.lower() in ['.pdf','.png','.tiff','.tif','.svg','.csv','.rds','.json','.npy','.npz']:
                rows.append({'file':str(p),'type':p.suffix,'bytes':p.stat().st_size})
        out=pd.DataFrame(rows,columns=['file','type','bytes']);out.to_csv(self.audit/'output_index.csv',index=False);return out

    def outputs_for(self,section):
        out=self.output_index();prefix=str(self.responses/section)+'/';return out[out.file.str.startswith(prefix)]

    def collect_outputs(self,section,started_ns):
        """Publish only files written by this section under responses/<section>."""
        target=self.responses/section
        for p in self.mirror.rglob('*'):
            if not p.is_file() or p.stat().st_mtime_ns<started_ns:continue
            if p.suffix.lower() not in {'.csv','.pdf','.tiff','.tif','.rds','.json','.npy','.npz','.xlsx','.html','.tsv','.txt'}:continue
            group=('figures' if p.suffix.lower() in {'.pdf','.png','.tiff','.tif','.svg'}
                   else 'models' if p.suffix.lower() in {'.rds','.npy','.npz'} else 'tables')
            destination=target/group/p.name
            if destination.exists() and destination.resolve()!=p.resolve():
                digest=hashlib.sha256(str(p.relative_to(self.mirror)).encode()).hexdigest()[:8]
                destination=destination.with_name(p.stem+'_'+digest+p.suffix)
            destination.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(p,destination)

    def redraw(self,figure):
        """Run the full analysis group supplying a Response Figure, including dependencies."""
        return self.run(FIGURE_SECTION[figure])
