# Used by manuscript/response entries: Fig07B
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Fig07B | CREDO-K visits on fixed REF
# Response: No verified counterpart
# Shared execution group: Fig07B (same run may contain DIFFERENT panels)
# Input keys: ref, followup
# Edit / trace: session.trace("Fig07B")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
# 담당: 제공 코드에서 연결
# 연결: 
"""Fig07B: CREDO-K visits on fixed REF
원본 셀: [124, 148]
필요 입력: ['ref', 'followup']
상태: source_available
저장된 canonical 매핑 그대로 사용; 방문별72행/개인24명 확인.

실행: Workbench의 session.run("Fig07B")
스타일/지표/검정 설정은 아래 코드를 편집합니다.
"""

# ============================================================
# 345) FU Fig1A
# REF background + FU observations by visit
# ============================================================

def fu_draw_ref_background(
    ax,
    label=REF_NAME,
):
    """Draw the reference DDRTree observations."""

    ax.scatter(
        ref_obs["DDR_dim1"],
        ref_obs["DDR_dim2"],
        s=FU_REF_POINT_SIZE,
        color=FU_REF_COLOR,
        alpha=FU_REF_ALPHA,
        edgecolors="none",
        label=label,
        rasterized=True,
        zorder=1,
    )


fig, ax = plt.subplots(
    figsize=(6.0, 5.0)
)

fu_draw_ref_background(ax)


for visit in VISIT_ORDER:

    sub = followup_obs_model.loc[
        followup_obs_model[
            "visit_serial"
        ].astype(str) == visit
    ].copy()

    ax.scatter(
        sub["snap_dim1"],
        sub["snap_dim2"],
        s=FU_POINT_SIZE,
        marker=VISIT_MARKERS[visit],
        color=VISIT_COLORS[visit],
        edgecolors="black",
        linewidths=FU_EDGE_LW,
        alpha=FU_ALPHA,
        label=(
            f"{VISIT_LABELS[visit]} "
            f"(n={len(sub)})"
        ),
        rasterized=False,
        zorder=4,
    )


ax.set_xlabel("DDRTree dimension 1")
ax.set_ylabel("DDRTree dimension 2")

ax.set_title(
    "Follow-up cohort on the reference trajectory"
)

ax.legend(
    frameon=False,
    fontsize=8,
    title="Visit",
    title_fontsize=9,
    loc="best",
    markerscale=0.9,
)

fu_format_ax(ax)

fig.tight_layout()

fu_save(
    fig,
    "FU_Fig1A_all_visits_on_REF_style_matched",
)

plt.show()
plt.close(fig)
# ============================================================
# 347) FU Fig1C - Split by visit
# ============================================================

fig, axes = plt.subplots(1, 3, figsize=(12.0, 4.0), sharex=True, sharey=True)

for ax, visit in zip(axes, VISIT_ORDER):
    fu_draw_ref_background(ax)

    sub = followup_obs_model[
        followup_obs_model["visit_serial"].astype(str) == str(visit)
    ].copy()

    ax.scatter(
        sub["snap_dim1"],
        sub["snap_dim2"],
        s=42,
        marker=FU_VISIT_MARKERS_USE.get(visit, "o"),
        color=FU_VISIT_COLORS_USE.get(visit, "gray"),
        edgecolors="black",
        linewidths=0.30,
        alpha=0.85,
        rasterized=True,
        zorder=4,
    )

    ax.set_title(f"{visit} (n={len(sub)})")
    ax.set_xlabel("DDR_dim1")
    fu_format_ax(ax)

axes[0].set_ylabel("DDR_dim2")

fig.tight_layout()

fu_save(fig, "FU_Fig1C_split_by_visit_style_matched")
plt.show()
plt.close(fig)
