from common.publication_style import (save_figure as cgm_savefig, PHENOTYPE_COLORS as CGM_PHENOTYPE_COLORS, VISIT_COLORS as CGM_VISIT_COLORS, VISIT_MARKERS as CGM_VISIT_MARKERS, CLINICAL_COLORS as CGM_CLINICAL_COLORS, STYLE as CGM_STYLE, draw_violin as cgm_draw_violin, mark_axes as cgm_mark_axes, semantic_palette as cgm_semantic_palette)
# 원본 notebook cell123의 함수 정의만 추출.
def fu_format_ax(ax):
    """Apply the common FU figure style."""

    ax.tick_params(
        axis="both",
        labelsize=8,
    )

    ax.xaxis.label.set_size(9)
    ax.yaxis.label.set_size(9)
    ax.title.set_size(10)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

def fu_save(fig, name):
    """Save each figure as PDF, TIFF and PNG."""

    save_base = (
        FU_STYLE_FIGDIR
        / name
    )

    cgm_savefig(fig,
        save_base.with_suffix(".pdf"),
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
    )

    cgm_savefig(fig,
        save_base.with_suffix(".tiff"),
        dpi=600,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
        pil_kwargs={
            "compression": "tiff_lzw",
        },
    )

    cgm_savefig(fig,
        save_base.with_suffix(".png"),
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
    )