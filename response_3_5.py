#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.spatial.distance import pdist
from scipy.cluster.hierarchy import linkage, dendrogram, fcluster
from matplotlib.lines import Line2D

df_cgm_path = "C:/Users/moont/PAPER_CGM_heterogenity/0610_ref_all_metrics.csv"
df_cgm = pd.read_csv(df_cgm_path)

metrics_data = df_cgm.drop(
    columns=["id", "active_percent", "roc", "X0", "CVmean"]
)
metrics_transposed = metrics_data.T.copy()

metrics_transposed.replace([np.inf, -np.inf], np.nan, inplace=True)
metrics_transposed = metrics_transposed.apply(
    lambda row: row.fillna(row.mean()), axis=1
)
metrics_transposed = metrics_transposed.dropna(axis=0, how="any")
metrics_transposed = metrics_transposed.loc[
    metrics_transposed.std(axis=1) > 0
].copy()

distance_matrix = pdist(metrics_transposed, metric="correlation")
linkage_matrix = linkage(distance_matrix, method="ward")

print("Remaining metrics:", metrics_transposed.shape[0])
print("Linkage matrix:", linkage_matrix.shape)


# In[ ]:


from scipy.cluster.hierarchy import fcluster
from matplotlib.lines import Line2D

# ----------------------------
# 3) Four domains and colors
# ----------------------------
cut_height = 0.88
cluster_ids = fcluster(linkage_matrix, t=cut_height, criterion="distance")

if len(np.unique(cluster_ids)) != 4:
    raise ValueError(
        f"At height {cut_height}, {len(np.unique(cluster_ids))} clusters were found, "
        "rather than four. Check the input data and linkage matrix."
    )

metric_names = list(map(str, metrics_transposed.index))
name_lookup = {name.lower(): i for i, name in enumerate(metric_names)}

def anchor_index(*candidates):
    for candidate in candidates:
        if candidate.lower() in name_lookup:
            return name_lookup[candidate.lower()]
    raise KeyError(f"Anchor metric not found: {candidates}")

# Use a representative metric to identify each of the four clusters.
anchors = {
    "Hyperglycemia": anchor_index("above_180", "TAR"),
    "Glycemic variability": anchor_index("cv_glu", "CV"),
    "Euglycemia": anchor_index("TITR", "TTIR", "70_to_180", "TIR"),
    "Hypoglycemia": anchor_index("below_70", "TBR"),
}

domain_colors = {
    "Hyperglycemia": "#DC322F",
    "Glycemic variability": "#E67E22",
    "Euglycemia": "#27AE60",
    "Hypoglycemia": "#2962FF",
}
above_cluster_color = "#808080"

cluster_by_domain = {
    domain: int(cluster_ids[idx])
    for domain, idx in anchors.items()
}
if len(set(cluster_by_domain.values())) != 4:
    raise ValueError(
        f"Anchor metrics do not belong to four distinct clusters: {cluster_by_domain}"
    )

color_by_cluster = {
    cluster_by_domain[domain]: color
    for domain, color in domain_colors.items()
}
domain_by_cluster = {
    cluster_by_domain[domain]: domain
    for domain in domain_colors
}

# SciPy uses 0...(n-1) for leaves and n...(2n-2) for merged nodes.
n_metrics = len(metric_names)
node_cluster = {
    i: int(cluster_ids[i])
    for i in range(n_metrics)
}

for merge_idx, (left, right, _, _) in enumerate(linkage_matrix):
    left_cluster = node_cluster[int(left)]
    right_cluster = node_cluster[int(right)]

    # A branch has a domain color only if all its leaves
    # belong to the same cluster at the selected cut height.
    node_cluster[n_metrics + merge_idx] = (
        left_cluster if left_cluster == right_cluster else None
    )

def branch_color(node_id):
    cluster = node_cluster[int(node_id)]
    return (
        color_by_cluster[cluster]
        if cluster is not None
        else above_cluster_color
    )

# ----------------------------
# 4) Plot and save
# ----------------------------
fig, ax = plt.subplots(figsize=(16, 7))

dendrogram(
    linkage_matrix,
    labels=metric_names,
    leaf_rotation=90,
    leaf_font_size=8,
    color_threshold=0,
    link_color_func=branch_color,
    ax=ax,
)

ax.axhline(cut_height, color="#AAAAAA", linestyle="--", linewidth=0.8)
ax.set_title("Hierarchical Clustering of CGM Metrics (REF)")
ax.set_xlabel("CGM Metric")
ax.set_ylabel("Ward linkage height (correlation dissimilarities)")
ax.grid(False)

legend_handles = [
    Line2D([0], [0], color=color, lw=3, label=domain)
    for domain, color in domain_colors.items()
]
ax.legend(handles=legend_handles, frameon=False, loc="upper right")

fig.tight_layout()

fig_dir = r"C:\Users\moont\PAPER_CGM_heterogenity\revision response"
os.makedirs(fig_dir, exist_ok=True)
out_path = os.path.join(fig_dir, "Reviewer_3_5_Figure_S2A_hierarchical_clustering.tif")
# TIFF 저장
fig.savefig(out_path, dpi=600, bbox_inches="tight")

# PDF 저장: 같은 폴더와 파일명, 확장자만 .pdf
pdf_path = os.path.splitext(out_path)[0] + ".pdf"
fig.savefig(pdf_path, format="pdf", bbox_inches="tight")

print("Saved PDF:", pdf_path)

plt.show()
plt.close(fig)

# Check the actual metric membership before updating Figure S2C.
membership = pd.DataFrame({
    "metric": metric_names,
    "domain": [domain_by_cluster[int(c)] for c in cluster_ids],
})
print(membership.groupby("domain")["metric"].apply(list).to_string())
print("Saved:", out_path)


# In[ ]:


# ----------------------------
# 4) Save
# ----------------------------
fig_dir = "C:/Users/moont/PAPER_CGM_heterogenity/Main_figures/0610_hierarchical_clustering_REF"
os.makedirs(fig_dir, exist_ok=True)

out_path = os.path.join(fig_dir, "hierarchical_clustering_of_ref_CGM_Metrics_REF.tif")
fig.savefig(out_path, dpi=600, bbox_inches="tight")

plt.show()
plt.close(fig)

print("Saved to:", out_path)

