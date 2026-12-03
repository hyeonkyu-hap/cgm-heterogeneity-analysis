"""Physical plot panels; labels and legends are outside the specified square."""
import numpy as np

def square_panels(fig, side_mm=60):
    # COMPACT_ESTIMATION_DISPATCH_V1
    if getattr(fig, '_cgm_estimation_pairs', None):
        from common.estimation_layout import compact_estimation_panels
        return compact_estimation_panels(fig, side_mm)
    side = float(side_mm)/25.4
    if not 20 <= side_mm <= 150:
        raise ValueError('panel_mm must be between 20 and 150')
    axes = [a for a in fig.axes if a.get_visible() and a.axison and a.has_data()
            and not hasattr(a, '_colorbar') and a.get_label() != '<colorbar>']
    if not axes:
        return []
    if any(a.name != 'rectilinear' for a in axes):
        raise ValueError('Non-rectangular axes require an explicit layout; no silently resized export.')
    if hasattr(fig, 'set_layout_engine'):
        fig.set_layout_engine(None)
    else:
        fig.set_constrained_layout(False); fig.set_tight_layout(False)
    # Keep the original grid order, including twin axes at the same location.
    positions = [a.get_position(original=True).frozen() for a in axes]
    xs = sorted(set(round(p.x0, 4) for p in positions))
    ys = sorted(set(round(p.y0, 4) for p in positions), reverse=True)
    cells = [(xs.index(round(p.x0,4)), ys.index(round(p.y0,4))) for p in positions]
    bars = [a for a in fig.axes if a.get_visible() and hasattr(a, '_colorbar')]
    barparents = {}
    for b in bars:
        parent = getattr(b._colorbar.mappable, 'axes', None)
        if parent not in axes:
            parent = min(axes, key=lambda a: abs(a.get_position().y0-b.get_position().y0))
        barparents[b] = parent
    # Preserve numeric limits. set_aspect('auto') changes physical unit scaling only.
    for a in axes:
        a.set_aspect('auto'); a.set_box_aspect(1)
    margin = .12
    left = np.full(len(xs), .45); right = np.full(len(xs), .15)
    bottom = np.full(len(ys), .4); top = np.full(len(ys), .3)
    for b,p in barparents.items():
        j,i = cells[axes.index(p)]
        if b._colorbar.orientation == 'vertical': right[j] = max(right[j], .65)
        else: bottom[i] = max(bottom[i], .65)
    # Measure decorations at their final size; two passes allow legend placement to settle.
    for iteration in range(3):
        widths = left+side+right+.18
        heights = top+side+bottom+.18
        title_space = .45 if fig._suptitle is not None else .12
        legend_space = 1.2 if fig.legends else 0
        W = float(widths.sum()+2*margin+legend_space)
        H = float(heights.sum()+2*margin+title_space)
        fig.set_size_inches(W,H,forward=True)
        for a,(j,i) in zip(axes,cells):
            x = margin+sum(widths[:j])+left[j]
            y = H-title_space-margin-sum(heights[:i])-top[i]-side
            a.set_position([x/W,y/H,side/W,side/H])
        for b,p in barparents.items():
            q = p.get_position()
            if b._colorbar.orientation == 'vertical':
                b.set_position([q.x1+.10/W,q.y0,.12/W,side/H])
            else:
                b.set_position([q.x0,q.y0-.52/H,side/W,.12/H])
        for leg in fig.legends:
            leg.set_bbox_to_anchor((1-margin/W, .5), transform=fig.transFigure)
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        for a,(j,i) in zip(axes,cells):
            p = a.get_window_extent(renderer); t = a.get_tightbbox(renderer)
            if t is None: continue
            left[j] = max(left[j],(p.x0-t.x0)/fig.dpi+.08)
            right[j] = max(right[j],(t.x1-p.x1)/fig.dpi+.08)
            top[i] = max(top[i],(t.y1-p.y1)/fig.dpi+.08)
            bottom[i] = max(bottom[i],(p.y0-t.y0)/fig.dpi+.08)
    fig.canvas.draw()
    report=[]
    for a in axes:
        bbox=a.get_window_extent()
        w,h=np.array([bbox.width,bbox.height])/fig.dpi*25.4
        if not np.allclose([w,h],side_mm,atol=.02,rtol=0):
            raise ValueError('Panel physical size verification failed')
        report.append({'xlabel':a.get_xlabel(),'ylabel':a.get_ylabel(),
                       'width_mm':float(w),'height_mm':float(h)})
    return report
