
import scanpy as sc
import pandas as pd

# Load verified marker results
markers = pd.read_csv(
    "data/processed/M14_all_cluster_markers_verified.csv"
)

# Load expression and cluster information
expr = sc.read_h5ad(
    "data/processed/M14_HVG_annotated.h5ad"
)

clusters = sc.read_h5ad(
    "data/processed/M14_UMAP_Leiden.h5ad"
)

# Transfer verified cluster labels
labels = clusters.obs["leiden"].reindex(expr.obs_names)

if labels.isna().any():
    raise ValueError("Cell ID mismatch")

expr.obs["leiden"] = labels.astype(str).values

# --------------------------------
# 1. Top positive markers in cluster 6
# --------------------------------

cluster6 = markers[
    (markers["group"].astype(str) == "6") &
    (markers["scores"] > 0) &
    (markers["logfoldchanges"] > 0)
].copy()

cluster6 = cluster6.sort_values(
    "scores",
    ascending=False
)

print("\n========== TOP 30 CLUSTER 6 MARKERS ==========")

print(
    cluster6[
        [
            "names",
            "scores",
            "logfoldchanges",
            "pvals_adj",
            "pct_nz_group",
            "pct_nz_reference"
        ]
    ].head(30).to_string(index=False)
)

cluster6.to_csv(
    "data/processed/M14_cluster6_positive_markers.csv",
    index=False
)

# --------------------------------
# 2. OD composition of cluster 6
# --------------------------------

print("\n========== CLUSTER 6 OD COMPOSITION ==========")

subset = expr.obs[
    expr.obs["leiden"] == "6"
]

od_counts = subset["OD"].value_counts().sort_index()

od_percent = (
    od_counts / od_counts.sum() * 100
).round(2)

od_summary = pd.DataFrame({
    "cell_count": od_counts,
    "percentage": od_percent
})

print(od_summary.to_string())

od_summary.to_csv(
    "data/processed/M14_cluster6_OD_composition.csv"
)

print("\nCluster 6 total cells:", len(subset))

print("\nSaved:")
print("data/processed/M14_cluster6_positive_markers.csv")
print("data/processed/M14_cluster6_OD_composition.csv")
