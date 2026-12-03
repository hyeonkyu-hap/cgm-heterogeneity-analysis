# SUP06D_SIX_DISPLAY_VARIABLES_V1: retain the complete original BH families.
from pathlib import Path
import tempfile,shutil,json
from IPython.display import display
from IPython.utils.capture import capture_output
from common.publication_style import save_figure,mark_axes

module=SESSION.load_external('figure_updates_module')
requested=['TC','HDL','SysBP','DiaBP','AST','DM_Duration']
with tempfile.TemporaryDirectory(prefix='sup6_original_') as temporary:
    original_save=module._save
    try:
        module._save=lambda *args,**kwargs:None
        with capture_output(display=True):
            figs6,stats6=module.plot_sup6_adjusted(qobs.copy(),outdir=temporary)
    finally:module._save=original_save
    fig=figs6['D']
    lookup={ax.get_title():ax for ax in fig.axes}
    wanted=[module.LABELS.get(c,c) for c in requested]
    if len(lookup)!=len(fig.axes) or not all(t in lookup for t in wanted):raise ValueError('Sup6D axes do not match the original metric labels')
    keep=[lookup[t] for t in wanted]
    for ax in list(fig.axes):
        if ax not in keep:fig.delaxes(ax)
    fig.set_size_inches(9,6.5)
    gs=fig.add_gridspec(2,3)
    for i,ax in enumerate(keep):
        ax.set_subplotspec(gs[i//3,i%3]);ax.set_position(gs[i//3,i%3].get_position(fig))
    fig.tight_layout(rect=[0,0,1,.95])
    stats6.to_csv(Path(FIGDIR)/'Sup6_DI_adjusted_stats.csv',index=False)
    for letter,figure in figs6.items():
        for ax in figure.axes:mark_axes(ax,'violin')
        save_figure(figure,Path(FIGDIR)/f'Sup6{letter}_adjusted.pdf',bbox_inches='tight')
    (Path(FIGDIR)/'Sup6D_display_selection.json').write_text(json.dumps({'displayed':requested,'display_order':'row-major, 2 rows x 3 columns','statistical_family_changed':False,'clinical_BH_family':36,'body_BH_family':18},indent=2))
display(figs6['D'])
display(stats6)
print('Sup6D: TC, HDL, SysBP, DiaBP, AST, DM_Duration. Full original model results and BH families retained.')

# SUP6_CLOSE_SAVED_FIGURES_V1
import matplotlib.pyplot as _cgm_plt
for _cgm_figure in figs6.values():
    _cgm_plt.close(_cgm_figure)
