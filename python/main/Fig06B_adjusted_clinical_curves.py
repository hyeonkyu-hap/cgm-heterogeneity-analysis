# FIG6B_DURATION_CATEGORY_ONLY_V1
# Adjusted clinical splines; duration-only category colors retained.
from pathlib import Path
import sys, tempfile, shutil
from IPython.display import display
from IPython.utils.capture import capture_output
from common.publication_style import save_figure, mark_axes
from common.fig6b_coloring import duration_only_categories

parent = str(SESSION.path('figure_updates_module').parent)
if parent not in sys.path: sys.path.insert(0, parent)
module = SESSION.load_external('figure_updates_module')
# Avoid publishing the external function's pre-edit images alongside final figures.
with tempfile.TemporaryDirectory(prefix='fig6b_original_') as tmp:
    with capture_output(display=True):
        fig6b, stats6b = module.plot_fig6b(
            qobs.copy(), category_col='DM_Type',
            category_map={1:'NGT',3:'preDM',2:'DM'}, outdir=tmp)
    duration_only_categories(fig6b)
    for ax in fig6b.axes:
        mark_axes(ax, 'trend')
    for p in Path(tmp).rglob('*'):
        if p.is_file() and p.suffix.lower() not in {'.pdf','.png','.svg','.tiff','.tif','.jpg','.jpeg'}:
            dest=Path(FIGDIR)/p.relative_to(tmp)
            dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest)
    save_figure(fig6b, Path(FIGDIR)/'Fig6B_adjusted_clinical_curves.pdf',bbox_inches='tight')
display(fig6b)
display(stats6b)
print('Saved:',Path(FIGDIR)/'Fig6B_adjusted_clinical_curves.pdf')
print('Saved:',Path(FIGDIR)/'Fig6B_adjusted_clinical_curves.tiff')
