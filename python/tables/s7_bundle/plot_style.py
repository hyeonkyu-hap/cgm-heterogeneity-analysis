# Used by manuscript/response entries: S7_S8_Sup05DG
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
"""Restyle S5D/G using current qobs and the exact S7 statistics, without new tests.
Jupyter: %run -i redraw_Sup5DG_original_style.py --stats /path/to/S7_statistics_BH29_exact.csv
"""
from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
import seaborn as sns

ORDER = ['SE','EHHR','MH','HHV','HLV']
# Original notebook: Set2 is assigned in SE/EHHR/MH/HLV/HHV order.
COLORS = dict(CGM_PHENOTYPE_COLORS)
GROUP = 'mapped_clinical_cluster'
D = ['BMI','FBS','HbA1c','SysBP','DiaBP','TC','TG','HDL','LDL',
     'AST','ALT','Medication_Count','DM_Duration']
G = ['HOMA_IR','Matsuda','HOMA_B','IGI','DI','CPI',
     'bodywater','musclemass','fatmass','fatpercent','vfa']
TITLES = {'HOMA_IR':'HOMA-IR','HOMA_B':'HOMA-B','Matsuda':'Matsuda index',
          'Medication_Count':'Medication Count','DM_Duration':'DM Duration',
          'bodywater':'Body water','musclemass':'Muscle mass','fatmass':'Fat mass',
          'fatpercent':'Body fat (%)','vfa':'VFA'}
ALIASES = {'Stable_euglycemic':'SE','Euglycemic_high-hyporisk':'EHHR',
           'Mild_hyperglycemic':'MH','Hyperglycemic_high-variability':'HHV',
           'Hyperglycemic_low-variability':'HLV'}


def ptext(x):
    return '<0.001' if x < .001 else f'={x:.3f}'


def draw_panel(ax, data, lookup, col, show_ticks=True):
    sub = data[[GROUP,col]].dropna()
    cgm_draw_violin(ax, sub, GROUP, col, ORDER, COLORS)
    if col == 'Medication_Count' and col not in lookup.index:
        note = 'Descriptive only'
    else:
        row = lookup.loc[col]
        note = f"P{ptext(row.P)}\nBH q{ptext(row.BH_q)}"
    ax.text(.97,.97,note,transform=ax.transAxes,ha='right',va='top',
            fontsize=7.5,zorder=10)
    ax.set_title(TITLES.get(col,col),pad=7,fontsize=9)
    ax.set_xlabel(''); ax.set_ylabel('')
    ax.set_xlim(-.6,4.6)
    ax.set_xticks(range(5))
    ax.set_xticklabels(ORDER,rotation=90)
    ax.tick_params(axis='x',labelbottom=show_ticks,length=0,pad=4)
    ax.tick_params(axis='y',length=0,pad=3)
    ax.set_box_aspect(1)
    ax.set_axisbelow(True)
    ax.grid(False)
    ax.grid(axis='y',color='#CCCCCC',linewidth=1.4)
    for side in ['top','right']:
        ax.spines[side].set_visible(False)
    for side in ['left','bottom']:
        ax.spines[side].set_visible(True)
        ax.spines[side].set_color('#CCCCCC')
        ax.spines[side].set_linewidth(2.0)


def save(fig,out,name):
    for ext in ['pdf','svg','png','tiff']:
        kw = dict(bbox_inches='tight',pad_inches=.08,facecolor='white',
                  dpi=600 if ext=='tiff' else 300)
        if ext=='tiff': kw['pil_kwargs']={'compression':'tiff_lzw'}
        cgm_savefig(fig,out/f'{name}.{ext}',**kw)

