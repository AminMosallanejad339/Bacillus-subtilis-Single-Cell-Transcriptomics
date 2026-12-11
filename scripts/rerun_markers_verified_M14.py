
import scanpy as sc
import pandas as pd
import numpy as np
from scipy import sparse

# --------------------------------
# 1. Load normalized expression
# --------------------------------

expr = sc.read_h5ad(
    "data/processed/M14_HVG_annotated.h5ad"
)

clusters = sc.read_h5ad(
    "data/processed/M14_UMAP_Leiden.h5ad"
)

# --------------------------------
# 2. Transfer verified labels
# --------------------------------

labels = clusters.obs["leiden"].reindex(
    expr.obs_names
)

if labels.isna().any():
    raise ValueError("Cell ID mismatch.")

expr.obs["leiden"] = pd.Categorical(
    labels.astype(str).values
)

print("Cells:", expr.n_obs)
print("Genes:", expr.n_vars)

print("\nCluster sizes:")
print(expr.obs["leiden"].value_counts().sort_index())

# --------------------------------
# 3. Verify expression matrix
# --------------------------------

X = expr.X

if sparse.issparse(X):
    min_value = float(X.data.min()) if X.nnz else 0
else:
    min_value = float(np.min(X))

if min_value < -1e-8:
    raise ValueError("Negative expression values detected.")

# --------------------------------
# 4. Run marker analysis
# --------------------------------

print("\nRunning verified marker analysis...")

sc.tl.rank_genes_groups(
    expr,
    groupby="leiden",
    groups="all",
    reference="rest",
    method="wilcoxon",
    use_raw=False,
    pts=True,
    tie_correct=True
)


# --------------------------------
# 5. Export all marker results
# --------------------------------

all_results = []

for cluster in sorted(
    expr.obs["leiden"].cat.categories,
    key=int
):
    df = sc.get.rank_genes_groups_df(
        expr,
        group=cluster
    )

    # Add cluster identity explicitly
    df["group"] = str(cluster)

    all_results.append(df)

markers = pd.concat(
    all_results,
    ignore_index=True
)

markers.to_csv(
    "data/processed/M14_all_cluster_markers_verified.csv",
    index=False
)

# --------------------------------
# 6. Filter significant markers
# --------------------------------

significant = markers[
    (markers["pvals_adj"] < 0.05) &
    (markers["scores"] > 0) &
    (markers["logfoldchanges"] > 0.25)
].copy()

significant.to_csv(
    "data/processed/M14_significant_markers_verified.csv",
    index=False
)
# --------------------------------
# 7. Check iol genes in clusters 4 and 6
# --------------------------------

iol_genes = [
    "iolF_BSUBT",
    "iolB_BSUBT",
    "iolD_BSUBT",
    "iolG_BSUBT",
    "iolE_BSUBT",
    "iolH_BSUBT",
    "iolC_BSUBT",
    "iolI_BSUBT"
]

print("\n========== IOL MARKER VALIDATION ==========")

for cluster in ["4", "6"]:

    print(f"\nCluster {cluster}")

    subset = markers[
        (markers["group"].astype(str) == cluster) &
        (markers["names"].isin(iol_genes))
    ]

    print(
        subset[
            [
                "names",
                "scores",
                "logfoldchanges",
                "pvals_adj",
                "pct_nz_group",
                "pct_nz_reference"
            ]
        ].to_string(index=False)
    )

# --------------------------------
# 8. Display significant marker counts
# --------------------------------

print("\n========== SIGNIFICANT MARKERS ==========")

counts = (
    significant.groupby("group")
    .size()
    .reindex(
        expr.obs["leiden"].cat.categories,
        fill_value=0
    )
)

print(counts.to_string())

print("\nSaved:")
print(
    "data/processed/"
    "M14_all_cluster_markers_verified.csv"
)
print(
    "data/processed/"
    "M14_significant_markers_verified.csv"
)
