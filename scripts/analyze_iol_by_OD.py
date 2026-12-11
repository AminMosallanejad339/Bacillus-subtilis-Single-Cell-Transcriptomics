
import scanpy as sc
import pandas as pd
import numpy as np
from scipy import sparse

# Load normalized expression
adata = sc.read_h5ad(
    "data/processed/M14_HVG_annotated.h5ad"
)

# Load verified cluster labels
clusters = sc.read_h5ad(
    "data/processed/M14_UMAP_Leiden.h5ad"
)

labels = clusters.obs["leiden"].reindex(adata.obs_names)

if labels.isna().any():
    raise ValueError("Cell ID mismatch")

adata.obs["leiden"] = labels.astype(str).values

# Iol pathway genes
iol_genes = [
    "iolF_BSUBT", "iolB_BSUBT",
    "iolD_BSUBT", "iolG_BSUBT",
    "iolE_BSUBT", "iolH_BSUBT",
    "iolC_BSUBT", "iolI_BSUBT",
    "iolJ_BSUBT", "iolT_BSUBT",
    "iolS_BSUBT", "iolR_BSUBT",
    "mmsA_BSUBT"
]

available = [
    gene for gene in iol_genes
    if gene in adata.var_names
]

print("Available Iol genes:", available)

results = []

# Analyze all cells and cluster 6 separately
for population in ["all_cells", "cluster_6"]:

    if population == "all_cells":
        subset = adata
    else:
        subset = adata[
            adata.obs["leiden"] == "6"
        ]

    print(f"\nAnalyzing {population}: {subset.n_obs} cells")

    for od in sorted(subset.obs["OD"].unique()):

        od_subset = subset[
            subset.obs["OD"] == od
        ]

        for gene in available:

            values = od_subset[:, gene].X

            if sparse.issparse(values):
                values = values.toarray()

            values = np.asarray(values).ravel()

            results.append({
                "population": population,
                "OD": od,
                "gene": gene,
                "n_cells": len(values),
                "mean_log_expression": float(values.mean()),
                "pct_expressing": float(
                    (values > 0).mean() * 100
                )
            })

result = pd.DataFrame(results)

result.to_csv(
    "data/processed/M14_iol_expression_by_OD.csv",
    index=False
)

# Export mean expression matrix
mean_matrix = result.pivot_table(
    index=["population", "gene"],
    columns="OD",
    values="mean_log_expression"
)

mean_matrix.to_csv(
    "data/processed/M14_iol_mean_expression_by_OD.csv"
)

# Export percentage expressing matrix
pct_matrix = result.pivot_table(
    index=["population", "gene"],
    columns="OD",
    values="pct_expressing"
)

pct_matrix.to_csv(
    "data/processed/M14_iol_pct_expression_by_OD.csv"
)

print("\n========== IOL EXPRESSION BY OD ==========")

print(
    result[
        result["population"] == "all_cells"
    ].to_string(index=False)
)

print("\n========== IOL EXPRESSION IN CLUSTER 6 ==========")

print(
    result[
        result["population"] == "cluster_6"
    ].to_string(index=False)
)

print("\nSaved:")
print("data/processed/M14_iol_expression_by_OD.csv")
print("data/processed/M14_iol_mean_expression_by_OD.csv")
print("data/processed/M14_iol_pct_expression_by_OD.csv")
