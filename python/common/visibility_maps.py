
'''Create the seven updated manuscript maps from approved, already-mapped inputs. No refit.'''
import io
from pathlib import Path
from tempfile import TemporaryDirectory
import fitz
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from PIL import Image

VIS = dict(background_color='#9d9d9d', background_alpha=.20,
           background_area=3.0, foreground_alpha=.93, foreground_area=9.4)

RANGES = {'TITR':(5,100),'TIR':(10,100),'TAR':(5,95),'TBR':(5,99),
          'CV':(5,98),'HBGI':(5,95),'LBGI':(5,99),'MAGE':(5,98)}

LIMITS = {'Matsuda':(1,15), 'DI':(0,8)}

METAB = [('HOMA_IR','HOMA-IR'),('Matsuda','Matsuda index'),('HOMA_B','HOMA-B'),
         ('IGI','IGI'),('DI','DI'),('CPI','CPI')]

BODY = [('bodywater','Body water'),('musclemass','Muscle mass'),
        ('fatmass','Fat mass'),('fatpercent','Body fat (%)'),('vfa','Visceral fat area')]

def seq(df, keys):
    return df[list(keys)].apply(pd.to_numeric, errors='raise').replace([np.inf,-np.inf],np.nan)

def axes_style(ax, ref, query):
    # Fixed-reference view, not a separate model fit. Keep all data in view.
    mx = pd.concat([ref.iloc[:,0],query.iloc[:,0]],ignore_index=True)
    my = pd.concat([ref.iloc[:,1],query.iloc[:,1]],ignore_index=True)
    dx,dy = mx.max()-mx.min(), my.max()-my.min()
    ax.set_xlim(mx.min()-.045*dx,mx.max()+.045*dx)
    ax.set_ylim(my.min()-.045*dy,my.max()+.045*dy)
    ax.set_xticks([-1,0,1,2])
    ax.set_yticks(np.arange(-1,.51,.25))
    ax.set_box_aspect(1)
    ax.set_axisbelow(True)
    ax.grid(True,color='#e6e6e6',linewidth=.65)
    for sp in ax.spines.values():
        sp.set_color('#6e6e6e');sp.set_linewidth(.72)
    ax.tick_params(length=2.1,width=.55,pad=2)

def background(ax, xy):
    ax.scatter(xy.iloc[:,0],xy.iloc[:,1],s=VIS['background_area'],
               c=VIS['background_color'],alpha=VIS['background_alpha'],
               linewidths=0,rasterized=True,zorder=2)

def numeric_maps(panel, ref, qxy, q, specs, nc):
    nr = (len(specs)+nc-1)//nc
    fig,axes=plt.subplots(nr,nc,figsize=(2.75*nc,2.6*nr),
                          squeeze=False,layout='constrained')
    for i,(key,title) in enumerate(specs):
        ax=axes.flat[i]
        axes_style(ax,ref,qxy)
        vals=seq(q,[key])[key]
        ok=vals.notna() & qxy.notna().all(axis=1)
        if not ok.any():
            raise ValueError(f'No finite observations for {panel} {key}')
        lo,hi = LIMITS.get(key, np.nanpercentile(vals[ok],RANGES.get(key,(5,95))))
        background(ax,ref)
        dots=ax.scatter(qxy.loc[ok].iloc[:,0],qxy.loc[ok].iloc[:,1],c=vals[ok],
                        s=VIS['foreground_area'],cmap='coolwarm',vmin=lo,vmax=hi,
                        alpha=VIS['foreground_alpha'],linewidths=0,rasterized=True,zorder=3)
        bar=fig.colorbar(dots,ax=ax,fraction=.050,pad=.035)
        bar.locator=MaxNLocator(nbins=5);bar.update_ticks()
        bar.ax.tick_params(length=2,pad=2,width=.5)
        bar.outline.set_linewidth(.5)
        ax.set_title(title)
        if i%nc:
            ax.tick_params(labelleft=False)
        if i//nc < nr-1 and i+nc<len(specs):
            ax.tick_params(labelbottom=False)
        print(panel,key,ok.sum(),f'color range {lo:.6g}..{hi:.6g}')
    for a in list(axes.flat)[len(specs):]:
        a.axis('off')
    fig.supxlabel('DDR dim 1')
    fig.supylabel('DDR dim 2')
    return fig

BRANCHES = [
    ('SE–EHHR', 'branch_eug_pt_norm', 104),
    ('SE–MH–HHV', 'branch_highCV_pt_norm', 277),
    ('SE–MH–HLV', 'branch_lowCV_pt_norm', 614),
]

PHENO = {'SE': ('#66c2a5', 27), 'EHHR': ('#fc8d62', 50),
         'MH': ('#8da0cb', 75), 'HHV': ('#a6d854', 22), 'HLV': ('#e78ac3', 88)}

def backdrop(ax, x, y, *, stronger=False):
    ax.scatter(x, y, c='#858585', s=9 if stronger else 5.5,
               alpha=.35 if stronger else .28, edgecolors='none',
               rasterized=True, zorder=2)
    ax.set_xlim(-1.53,2.43)
    ax.set_ylim(-1.01,.58)
    ax.set_box_aspect(1)
    ax.set_xticks([-1,0,1,2])
    ax.set_yticks([-1,-.75,-.5,-.25,0,.25,.5])
    ax.tick_params(length=2.3,width=.65,pad=2)
    ax.set_axisbelow(True)
    ax.grid(True, color='#e7e7e7', linewidth=.65)
    for spine in ax.spines.values():
        spine.set(color='#5b5b5b', linewidth=.78)

def f6d(q, x, y):
    fig, axs = plt.subplots(1,3, figsize=(8.8,3.3), layout='constrained')
    for i, (ax, (title, k, count)) in enumerate(zip(axs, BRANCHES)):
        backdrop(ax, x, y)
        p = pd.to_numeric(q[k], errors='raise')
        valid = p.notna()
        if int(valid.sum()) != count or p.min() != 0 or p.max() != 1:
            raise ValueError(f'{k} does not match the archived branch plot (expected n={count}, 0–1)')
        sc = ax.scatter(x[valid],y[valid],c=p[valid],norm=Normalize(0,1),
                        cmap='viridis',s=14,alpha=.96,edgecolors='none',zorder=3)
        ax.set_title(title)
        if i:
            ax.tick_params(labelleft=False)
        print('6D',title,int(valid.sum()))
    fig.supxlabel('DDR dim 1')
    fig.supylabel('DDR dim 2')
    fig.colorbar(sc,ax=axs,fraction=.03,pad=.028,shrink=.91,
                 ticks=[0,.2,.4,.6,.8,1],label='Normalized pathway pseudotime')
    return fig

def s5a(q, x, y):
    fig,ax = plt.subplots(figsize=(5.4,3.85),layout='constrained')
    backdrop(ax,x,y,stronger=True)
    flags = ['Metformin','Dppiv','SU','SGLT2i','TZD',
             'Insulin' if 'Insulin' in q else 'Insulin_Code_yes']
    drugs = q[flags].apply(pd.to_numeric,errors='raise')
    if not set(drugs.stack().unique()) <= {0,1}:
        raise ValueError('Expected binary medication flags')
    subset = drugs.eq(0).all(axis=1)
    cluster = q['mapped_clinical_cluster']
    counts = cluster[subset].value_counts().to_dict()
    if counts != {name:n for name,(_,n) in PHENO.items()}:
        raise ValueError(f'S5A does not match the manuscript n=262 and phenotype counts: {counts}')
    for name, (color, _) in PHENO.items():
        take=subset & cluster.eq(name)
        ax.scatter(x[take],y[take],c=color,s=22,alpha=.98,
                   edgecolors='none',label=name,zorder=3)
    ax.set(xlabel='DDR dim 1', ylabel='DDR dim 2')
    ax.legend(title='Phenotype', loc='center left', bbox_to_anchor=(1.04,.5),
              frameon=False,markerscale=1.05)
    print('S5A',sum(counts.values()),counts)
    return fig

def add_figure(doc, fig, label):
    with io.BytesIO() as stream:
        fig.savefig(stream,format='pdf',dpi=600,bbox_inches='tight',pad_inches=.12,
                    facecolor='white')
        with fitz.open(stream=stream.getvalue(),filetype='pdf') as source:
            r=source[0].rect
            p=doc.new_page(width=r.width+24,height=r.height+42)
            p.insert_text((12,19),label,fontsize=10,fontname='hebo')
            p.show_pdf_page(fitz.Rect(12,30,r.width+12,r.height+30),source,0)
    plt.close(fig)

def make_tiff(page):
    px=page.get_pixmap(dpi=600,alpha=False)
    return Image.frombytes('RGB',(px.width,px.height),px.samples)

CLINICAL = [
    ('BMI','BMI'), ('FBS','FBS'), ('HbA1c','HbA1c'), ('SysBP','Systolic BP'),
    ('DiaBP','Diastolic BP'), ('TC','Total cholesterol'), ('TG','Triglycerides'),
    ('HDL','HDL-C'), ('LDL','LDL-C'), ('AST','AST'), ('ALT','ALT'),
    ('Medication_Count','Medication count'), ('DM_Duration','Diabetes duration')]
CLINICAL_LIMITS = dict(
    BMI=(20,30), FBS=(80,180), HbA1c=(5,11), SysBP=(100,160), DiaBP=(50,100),
    TC=(100,260), TG=(50,300), HDL=(20,80), LDL=(20,150),
    AST=(10,80), ALT=(10,80), Medication_Count=(0,5), DM_Duration=(0,20))
CGM = [(k,k) for k in ('TIR','TITR','TAR','HBGI','TBR','LBGI','CV','MAGE')]
PANEL_LABELS = dict(Fig_3D='Fig. 3D', Fig_4A='Fig. 4A', Fig_4C='Fig. 4C',
                    Fig_6D='Fig. 6D', Supp_Fig_5A='Supplementary Fig. 5A',
                    Supp_Fig_6A='Supplementary Fig. 6A', Supp_Fig_6C='Supplementary Fig. 6C')


def medication_map(q, full_ref):
    from common import medication_panels
    captured=[]
    original_save=medication_panels.save
    medication_panels.save=lambda fig, *args, **kwargs: captured.append(fig)
    try:
        # Original helper writes a confidential provenance table. Keep that
        # intermediate private and temporary; the release writes figures only.
        with TemporaryDirectory(prefix='cgm_medication_plot_') as work:
            medication_panels.draw_E(q, full_ref, Path(work))
    finally:
        medication_panels.save=original_save
    fig, = captured
    for ax in fig.axes:
        ax.collections[0].set_alpha(.28)
        ax.grid(True,color='#e7e7e7',linewidth=.65)
    for text in fig.texts:
        if text.get_text()=='E':
            text.set_visible(False)
    return fig


def render_panel(name, reference, cmc, output, *, tiff_dpi=600):
    if name not in PANEL_LABELS:
        raise KeyError(name)
    r=seq(reference,['DDR_dim1','DDR_dim2']).dropna()
    q=cmc.copy()
    if 'Insulin_Code_yes' not in q and 'Insulin' in q:
        q['Insulin_Code_yes']=q['Insulin']
    coord=seq(q,['snap_dim1','snap_dim2'])
    if len(r)!=7671 or len(q)!=832 or coord.isna().any().any():
        raise ValueError('Expected the frozen KP-CGM (7,671) and mapped CMC-CGM (832) cohorts')
    x,y=coord['snap_dim1'],coord['snap_dim2']
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    paths=[output/(name+suffix) for suffix in ('.pdf','.tiff')]
    limits=LIMITS.copy()
    try:
        with plt.rc_context({'font.family':'DejaVu Sans','font.size':8.5,
                             'axes.titlesize':10,'pdf.fonttype':42}):
            if name in ('Fig_3D','Fig_4A','Fig_4C','Supp_Fig_6A'):
                specs,ncols={'Fig_3D':(CGM,4),'Fig_4A':(METAB,3),'Fig_4C':(BODY,3),
                             'Supp_Fig_6A':(CLINICAL,4)}[name]
                if name=='Supp_Fig_6A':
                    LIMITS.update(CLINICAL_LIMITS)
                fig=numeric_maps(name,r,coord,q,specs,ncols)
            elif name=='Fig_6D':
                fig=f6d(q,x,y)
            elif name=='Supp_Fig_5A':
                fig=s5a(q,x,y)
            else:
                fig=medication_map(q,r)
            with fitz.open() as doc:
                add_figure(doc,fig,PANEL_LABELS[name])
                doc.save(paths[0],garbage=4,deflate=True)
                # Lower dpi is available for synthetic tests but not the final export.
                if tiff_dpi==600:
                    raster=make_tiff(doc[0])
                else:
                    pix=doc[0].get_pixmap(dpi=tiff_dpi,alpha=False)
                    raster=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
                raster.save(paths[1],compression='tiff_lzw',dpi=(tiff_dpi,tiff_dpi))
    finally:
        LIMITS.clear();LIMITS.update(limits)
    return tuple(paths)
