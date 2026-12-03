"""Presentation-only Fig6B edit: glycemic colours belong to DM duration only."""
from matplotlib.collections import PathCollection

def duration_only_categories(fig):
    targets={}
    for ax in fig.axes:
        title=ax.get_title().lower().strip()
        if 'duration' in title:targets['duration']=ax
        elif 'fasting' in title and 'glucose' in title:targets['glucose']=ax
        elif 'hba1c' in title:targets['hba1c']=ax
        elif 'medication' in title:targets['medication']=ax
    if set(targets)!={'duration','glucose','hba1c','medication'}:
        raise ValueError('Unexpected Fig6B titles; refusing to recolour an unidentified panel')
    duration=targets['duration']
    handles,labels=duration.get_legend_handles_labels()
    if not labels and fig.legends:
        legend=fig.legends[0]
        handles=getattr(legend,'legend_handles',getattr(legend,'legendHandles',[]))
        labels=[t.get_text() for t in legend.get_texts()]
    for key,ax in targets.items():
        if key!='duration':
            for col in ax.collections:
                if isinstance(col,PathCollection):
                    col.set_facecolor('#777777');col.set_edgecolor('none')
        if ax.get_legend() is not None:ax.get_legend().remove()
    for legend in list(fig.legends):legend.remove()
    if labels:
        duration.legend(handles,labels,title='Glycemic category',frameon=False,
                        loc='upper left',bbox_to_anchor=(1.02,1),borderaxespad=0)
    return fig
