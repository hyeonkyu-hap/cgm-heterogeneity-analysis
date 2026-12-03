"""Shared presentation rules. No model, data, P/q, limits or transform changes.

All managed exports explicitly call save_figure; no matplotlib monkey-patch.
Matplotlib scatter areas use pt²; line widths and text use points.
"""
from pathlib import Path
from contextlib import contextmanager
from contextvars import ContextVar
import hashlib
import json
import re
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.collections import PathCollection, PolyCollection, LineCollection, QuadMesh
from matplotlib.text import Text
import seaborn as sns

ROOT = Path(__file__).resolve().parents[2]
STYLE_PATH = ROOT / 'config/plot_style.json'
STYLE = json.loads(STYLE_PATH.read_text())
PHENOTYPE_COLORS = STYLE['phenotype']
VISIT_COLORS = STYLE['visits']
VISIT_MARKERS = STYLE['visit_markers']
CLINICAL_COLORS = STYLE['clinical_status']
_ACTIVE = ContextVar('cgm_style_artifact', default='')
PLOT_STYLE = {'bar_edgecolor': STYLE['bar']['edgecolor'],
              'bar_linewidth': STYLE['bar']['edgewidth'],
              'violin_linewidth': STYLE['violin']['linewidth'],
              'point_size': STYLE['violin']['point_area']**.5,
              'point_alpha': STYLE['violin']['point_alpha'],
              'point_jitter': STYLE['violin']['jitter'],
              'categorical_xtick_rotation': STYLE['violin']['rotation']}


def reload_style():
    """Reload the presentation JSON while preserving imported palette references."""
    fresh = json.loads(STYLE_PATH.read_text())
    def update(current, incoming):
        for key in list(current):
            if key not in incoming: del current[key]
        for key,value in incoming.items():
            if isinstance(value,dict) and isinstance(current.get(key),dict): update(current[key],value)
            else: current[key]=value
    update(STYLE,fresh)
    return STYLE


def apply_source_style():
    f = STYLE['font']
    sns.set_style('whitegrid')
    plt.rcParams.update({'font.family': f['family'], 'font.size': f['body'],
        'font.weight': 'normal', 'axes.titleweight': 'normal', 'axes.labelweight': 'normal',
        'axes.titlesize': f['title'], 'axes.labelsize': f['axis_label'],
        'xtick.labelsize': f['tick'], 'ytick.labelsize': f['tick'],
        'legend.fontsize': f['legend'], 'legend.title_fontsize': f['legend'],
        'axes.edgecolor': STYLE['axes']['color'], 'axes.linewidth': STYLE['axes']['linewidth'],
        'grid.color': STYLE['axes']['grid_color'], 'grid.linewidth': STYLE['axes']['grid_linewidth'],
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
        'text.usetex': False, 'pdf.use14corefonts': False,
        'figure.dpi': 120, 'savefig.dpi': STYLE['export']['dpi'],
        'figure.facecolor': 'white', 'axes.facecolor': 'white',
        'patch.edgecolor': 'black', 'patch.linewidth': STYLE['bar']['edgewidth']})


@contextmanager
def rendering(artifact):
    token = _ACTIVE.set(artifact)
    try:
        yield
    finally:
        _ACTIVE.reset(token)


def mark_axes(ax, family):
    ax._cgm_family = family
    return ax


def phenotype_palette():
    return dict(PHENOTYPE_COLORS)


def semantic_palette(feature, categories):
    """Fixed categorical colours. Continuous measurements never pass here."""
    name = str(feature).lower()
    cats = [str(x) for x in categories]
    if name in ['medication_count', 'medication count']:
        palette = STYLE['medication_count']
    elif name in ['metformin', 'dppiv', 'su', 'sglt2i', 'tzd', 'insulin', 'ins', 'insulin_use']:
        palette = STYLE['medication_use']
    elif 'visit' in name:
        palette = VISIT_COLORS
    elif 'cluster' in name or 'phenotype' in name:
        palette = PHENOTYPE_COLORS
    elif name in ['dm_type', 'ogtt_dm_type']:
        palette = CLINICAL_COLORS
    else:
        # Stable category-labelled fallback; independent of order and subset.
        cmap = plt.get_cmap('tab20')
        return {c: (STYLE['missing_color'] if c.lower() in ['nan','missing','na'] else
                    cmap(int(hashlib.sha256((name+'|'+c).encode()).hexdigest()[:8],16) % 20)) for c in cats}
    return {c: palette.get(re.sub(r'\.0$', '', c), STYLE['missing_color']) for c in cats}


def draw_violin(ax, data, group_col, value_col, order, palette=None,
                show_points=True, show_median=True):
    """Shared distribution display: KDE + observations + median, no inner box.
    KDE is truncated at observed extrema; no observation is removed.
    """
    s = STYLE['violin']
    order = list(order)
    palette = dict(palette or PHENOTYPE_COLORS)
    sub = data[[group_col, value_col]].dropna()
    mark_axes(ax, 'violin')
    sns.violinplot(data=sub, x=group_col, y=value_col, hue=group_col,
        order=order, hue_order=order, palette=palette, dodge=False, legend=False,
        inner=None, cut=0, bw_adjust=s['bw_adjust'], density_norm=s['density_norm'],
        common_norm=False, saturation=1, width=s['width'], linewidth=s['linewidth'], ax=ax)
    for body in ax.collections:
        if isinstance(body, PolyCollection):
            face = body.get_facecolors()
            if len(face):
                face[:, 3] = s['alpha']; body.set_facecolor(face)
            body.set_edgecolor(s['edgecolor']); body.set_linewidth(s['linewidth'])
            body.set_alpha(None)
    for pos, group in enumerate(order):
        v = sub.loc[sub[group_col].astype(str).eq(str(group)), value_col].to_numpy(float)
        if not len(v):
            continue
        # Label-keyed jitter: same group has same visual seed in every panel.
        seed = int(hashlib.sha256(str(group).encode()).hexdigest()[:8], 16)
        jitter = np.random.default_rng(seed).uniform(-s['jitter'], s['jitter'], len(v))
        if show_points:
            ax.scatter(pos+jitter, v, s=s['point_area'], color=palette[group],
                alpha=s['point_alpha'], edgecolors='none', rasterized=True, zorder=3)
        if show_median:
            ax.plot([pos-s['median_halfwidth'], pos+s['median_halfwidth']],
                [np.median(v)]*2, color='black', lw=s['median_linewidth'],
                solid_capstyle='round', zorder=5)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=s['rotation'])
    ax.set_xlim(-.6, len(order)-.4)
    ax.set_box_aspect(1)
    values=sub[value_col].to_numpy(float)
    if len(values):
        lo,hi=float(np.min(values)),float(np.max(values))
        span=max(hi-lo,1e-3)
        ax.set_ylim(lo-s['lower_padding']*span,hi+s['upper_padding']*span)
    return ax


def _family(ax, artifact):
    if hasattr(ax, '_cgm_family'):
        return ax._cgm_family
    if len(ax.images) > 0 or any(isinstance(x, QuadMesh) for x in ax.collections):
        return 'heatmap'
    if artifact in ['Fig06CEFG','Fig06B','Sup07B','Sup09','Fig02D']:
        return 'trend'
    if artifact in ['Fig07D','Sup10A','Sup10BD','Sup10CEFG']:
        return 'paired'
    if artifact in ['Fig01B','Sup05A','Fig02E','Sup07A']:
        return 'box'
    if artifact in ['Fig02B','Fig02F','Fig03C','Fig03F','Fig07C','Fig07E','Sup05F']:
        return 'bar'
    if artifact in ['Fig01A','Fig01C','Fig02A','Fig02C','Fig03B','Fig03D','Fig03E',
                    'Fig04A','Fig04C','Fig06A','Fig06D','Fig07B','Sup04A','Sup05C','Sup05E']:
        return 'landscape'
    return 'general'


def _gray(rgb):
    return len(rgb) >= 3 and max(rgb[:3])-min(rgb[:3]) < .025


def style_figure(fig, family=None):
    """Normalize presentation at every export; never modify positions or axis limits."""
    font = STYLE['font']; axes_style = STYLE['axes']
    artifact = _ACTIVE.get()
    for text in fig.findobj(Text):
        text.set_fontfamily(font['family']); text.set_fontweight('normal')
        text.set_fontsize(font['annotation'])
    for ax in fig.axes:
        kind = family or _family(ax, artifact)
        colorbar = hasattr(ax, '_colorbar') or ax.get_label() == '<colorbar>'
        ax.title.set_fontsize(font['title'])
        ax.xaxis.label.set_fontsize(font['axis_label']); ax.yaxis.label.set_fontsize(font['axis_label'])
        ax.tick_params(labelsize=font['tick'])
        if colorbar:
            ax.tick_params(length=2, width=.5)
            if hasattr(ax, '_colorbar'):
                ax._colorbar.outline.set_linewidth(.6)
            continue
        ax.set_axisbelow(True)
        edge = STYLE['trend']['axes_color'] if kind == 'trend' else axes_style['color']
        for side, spine in ax.spines.items():
            spine.set_linewidth(axes_style['linewidth']); spine.set_color(edge)
            if side in ['top','right']:
                spine.set_visible(False)
        ax.tick_params(length=3 if kind=='trend' else 0, width=1, pad=3)
        ax.grid(False)
        if kind not in ['heatmap','trend','plane']:
            ax.grid(axis='both' if kind=='landscape' else 'x' if kind=='forest' else 'y',
                    color=axes_style['grid_color'], linewidth=axes_style['grid_linewidth'])
        if kind == 'violin':
            ax.tick_params(axis='x', labelrotation=STYLE['violin']['rotation'])
            ax.set_title(ax.get_title(),pad=7,fontsize=font['title'],fontweight='normal',fontfamily=font['family'])
            for label in ax.texts:
                if re.match(r'(Adjusted P|Covariate.adjusted P|P[=< ]|FDR)',label.get_text()):
                    label.set_position((.97,.97)); label.set_ha('right'); label.set_va('top')
        for col in ax.collections:
            # EXPLICIT_POINT_STYLE_V1: retain summary markers; size all ordinary points consistently.
            if isinstance(col, PathCollection) and getattr(col, '_cgm_preserve_size', False):
                continue
            if isinstance(col, PathCollection) and hasattr(ax, '_cgm_point_style'):
                point_style=STYLE[ax._cgm_point_style]
                col.set_sizes([point_style['point_area']]); col.set_alpha(point_style['point_alpha'])
                col.set_linewidths([0])
                continue
            if isinstance(col, PathCollection) and kind in ['landscape','trend','paired','violin','distribution']:
                sizes = col.get_sizes()
                if not len(sizes) or not np.allclose(sizes, sizes[0]):
                    continue  # preserve size-encoded data
                if len(col.get_offsets()) <= 5 and sizes[0] > 60:
                    continue  # separate summary/centroid markers
                s = STYLE['violin'] if kind == 'distribution' else STYLE[kind]
                area, alpha = s['point_area'], s['point_alpha']
                if kind == 'landscape':
                    face = col.get_facecolors()
                    if len(face)==1 and _gray(face[0]) and len(col.get_offsets())>1000:
                        area, alpha = s['background_area'], s['background_alpha']
                col.set_sizes([area]); col.set_alpha(alpha)
                if kind=='trend':
                    face=col.get_facecolors()
                    if len(face)==1 and _gray(face[0]): col.set_facecolor(STYLE['trend']['point_color'])
                if kind in ['violin','distribution','trend']:
                    col.set_linewidths([0])
            if isinstance(col, LineCollection) and kind == 'forest':
                col.set_linewidths(STYLE['forest']['ci_width'])
            if isinstance(col, PolyCollection) and kind=='trend':
                col.set_alpha(STYLE['trend']['ci_alpha']); col.set_linewidth(0)
        for line in ax.lines:
            n = len(line.get_xdata())
            if kind == 'trend' and n>5:
                line.set_linewidth(STYLE['trend']['line_width'])
                rgba=to_rgba(line.get_color())
                if rgba[0]>.75 and rgba[1]<.4 and rgba[2]<.4: line.set_color(STYLE['trend']['line_color'])
            elif kind == 'paired':
                if line.get_marker() in ['D','d','o']:
                    line.set_linewidth(STYLE['paired']['summary_width'])
                    line.set_markersize(STYLE['paired']['summary_marker_size'])
                elif n in [2,3]:
                    line.set_color(STYLE['paired']['line_color'])
                    line.set_linewidth(STYLE['paired']['line_width'])
                    line.set_alpha(STYLE['paired']['line_alpha'])
            elif kind in ['violin','distribution'] and n==2:
                y = line.get_ydata()
                if len(y)==2 and y[0]==y[1]:
                    line.set_linewidth(STYLE['violin']['median_linewidth']); line.set_solid_capstyle('round')
            elif kind == 'box':
                line.set_linewidth(STYLE['box']['linewidth'])
                x,y=line.get_xdata(),line.get_ydata()
                if len(x)==2 and len(y)==2 and y[0]==y[1] and abs(x[1]-x[0])>.45:
                    line.set_linewidth(STYLE['box']['median_linewidth'])
            elif kind == 'forest':
                line.set_linewidth(STYLE['forest']['ci_width'])
                if line.get_marker() not in ['None',None,'']:
                    line.set_markersize(STYLE['forest']['point_size'])
        if kind == 'box':
            for patch in ax.patches: patch.set_linewidth(STYLE['box']['linewidth'])
        if kind == 'bar':
            for patch in ax.patches:
                patch.set_edgecolor(STYLE['bar']['edgecolor']); patch.set_linewidth(STYLE['bar']['edgewidth'])
        legend = ax.get_legend()
        if legend:
            for text in [legend.get_title(), *legend.get_texts()]:
                text.set_fontsize(font['legend']); text.set_fontweight('normal')
    for text in fig.texts:
        label = text.get_text().strip()
        if re.fullmatch(r'[A-Z]', label):
            text.set_fontweight('bold'); text.set_fontsize(font['panel_label'])
        elif text is getattr(fig,'_suptitle',None):
            text.set_fontsize(font['title'])
        else:
            text.set_fontsize(font['axis_label'])
    fig._cgm_style_version = STYLE['version']
    return fig


def save_figure(fig, *args, **kwargs):
    """Publication export: each named figure has PDF and TIFF; PNG/SVG not written."""
    style_figure(fig)
    # PHYSICAL_PANEL_V1
    from common.panel_geometry import square_panels
    panel_sizes=square_panels(fig, STYLE.get('geometry',{}).get('panel_mm',60))
    path=args[0] if args else kwargs.pop('fname',None)
    if not isinstance(path,(str,Path)):
        return fig.savefig(path,*args[1:],**kwargs)
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    kwargs.pop('format',None);kwargs.pop('dpi',None)
    pil_kwargs=kwargs.pop('pil_kwargs',{})
    meta={'style_version':STYLE['version'],'style_sha256':hashlib.sha256(STYLE_PATH.read_bytes()).hexdigest(),
          'artifact':_ACTIVE.get(),'formats':['pdf','tiff'],'physical_panels':panel_sizes}
    for ext in ['.pdf','.tiff']:
        opts=dict(kwargs,facecolor=STYLE['export']['facecolor'],transparent=False)
        opts['dpi']=STYLE['export']['tiff_dpi'] if ext=='.tiff' else STYLE['export']['dpi']
        if ext=='.tiff':opts['pil_kwargs']={**pil_kwargs,'compression':'tiff_lzw'}
        with plt.rc_context({'pdf.fonttype':42,'ps.fonttype':42}):
            fig.savefig(path.with_suffix(ext),*args[1:],**opts)
        Path(str(path.with_suffix(ext))+'.style.json').write_text(json.dumps(meta,indent=2))
    return path.with_suffix('.pdf')
