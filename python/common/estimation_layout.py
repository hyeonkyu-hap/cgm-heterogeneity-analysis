"""Compact distribution + median-difference pairs, without altering data."""
import numpy as np

def compact_estimation_panels(fig, side_mm=60):
    pairs=getattr(fig,'_cgm_estimation_pairs',None)
    if not pairs or len(pairs)!=6:
        raise ValueError('Expected six explicitly registered clinical estimation pairs')
    if hasattr(fig,'set_layout_engine'):fig.set_layout_engine(None)
    side=float(side_mm)/25.4
    gap=3/25.4
    raw_w=(side-gap)*3.3/4.55
    effect_w=(side-gap)*1.25/4.55
    left=np.full(3,.30);right=np.full(3,.30)
    top=np.full(2,.35);bottom=np.full(2,.30)
    for i,(raw,effect) in enumerate(pairs):
        raw.set_ylabel('')  # The feature is already given by the panel title.
        effect.yaxis.tick_right();effect.yaxis.set_label_position('right')
        if i%3!=2:effect.set_ylabel('')
        for ax in (raw,effect):
            ax.set_aspect('auto');ax.set_box_aspect(None)
            ax.grid(False,which='both')
            ax.grid(axis='y',color='#E5E5E5',linewidth=.7)
            ax.tick_params(axis='both',labelsize=8,length=2.5,width=.8)
            for spine in ax.spines.values():spine.set_color('black');spine.set_linewidth(1.1)
            ax.spines['top'].set_visible(False)
        raw.spines['right'].set_visible(False)
        effect.spines['left'].set_visible(False)
        effect.spines['right'].set_visible(True)
        for line in raw.lines:
            y=line.get_ydata()
            if len(y)==2 and y[0]==y[1]:line.set_linewidth(2.7)
        raw.title.set_fontsize(9)
        for text in raw.texts:text.set_fontsize(8)
        effect.yaxis.label.set_fontsize(8)
    # Decorations sit outside each 60 x 60 mm composite panel.
    for _ in range(4):
        widths=left+side+right+.12
        heights=top+side+bottom+.15
        title_space=.35 if fig._suptitle else .1
        W=widths.sum()+.16;H=heights.sum()+title_space+.16
        fig.set_size_inches(W,H,forward=True)
        for i,(raw,effect) in enumerate(pairs):
            row,col=divmod(i,3)
            x=.08+widths[:col].sum()+left[col]
            y=H-title_space-.08-heights[:row].sum()-top[row]-side
            raw.set_position([x/W,y/H,raw_w/W,side/H])
            effect.set_position([(x+raw_w+gap)/W,y/H,effect_w/W,side/H])
        fig.canvas.draw();renderer=fig.canvas.get_renderer()
        for i,(raw,effect) in enumerate(pairs):
            row,col=divmod(i,3)
            a=raw.get_window_extent(renderer);b=effect.get_window_extent(renderer)
            for ax in (raw,effect):
                t=ax.get_tightbbox(renderer)
                left[col]=max(left[col],(a.x0-t.x0)/fig.dpi+.06)
                right[col]=max(right[col],(t.x1-b.x1)/fig.dpi+.06)
                top[row]=max(top[row],(t.y1-a.y1)/fig.dpi+.06)
                bottom[row]=max(bottom[row],(a.y0-t.y0)/fig.dpi+.06)
    fig.canvas.draw()
    records=[]
    for raw,effect in pairs:
        a=raw.get_window_extent();b=effect.get_window_extent()
        dims=np.array([b.x1-a.x0,a.height,b.height])/fig.dpi*25.4
        if not np.allclose(dims,side_mm,rtol=0,atol=.02):
            raise ValueError('Composite estimation-panel size check failed')
        records.append({'layout':'distribution_and_difference',
                        'title':raw.get_title(),'width_mm':float(dims[0]),
                        'height_mm':float(dims[1]),'raw_to_effect_width_ratio':3.3/1.25})
    return records
