import scanpy as sc
import pandas as pd
import numpy as np
from scipy import sparse

# Load normalized AnnData with HVG annotations
adata = sc.read_h5ad(
    "data/processed/M14_HVG_annotated.h5ad"
)

print("========== DATA OVERVIEW ==========")
print("Cells:", adata.n_obs)
print("Genes:", adata.n_vars)

# Check HVG annotation
print("\nHVG column:")
print(adata.var["highly_variable"].value_counts())

# Select HVGs without removing other genes
hvg = adata.var_names[
    adata.var["highly_variable"]
]

print("\nNumber of HVGs:", len(hvg))

# Calculate mean normalized expression per OD group
results = []

for od in sorted(adata.obs["OD"].unique()):

    cell_mask = adata.obs["OD"] == od
    X = adata[cell_mask, hvg].X

    if sparse.issparse(X):
        means = np.asarray(X.mean(axis=0)).ravel()
    else:
        means = np.asarray(X).mean(axis=0)

    for gene, mean_value in zip(hvg, means):
        results.append({
            "OD": od,
            "gene": gene,
            "mean_log_expression": float(mean_value)
        })

summary = pd.DataFrame(results)

# Save group-level expression summary
summary.to_csv(
    "data/processed/M14_HVG_mean_expression_by_OD.csv",
    index=False
)

# Create a wide-format table
wide = summary.pivot(
    index="gene",
    columns="OD",
    values="mean_log_expression"
)

wide.to_csv(
    "data/processed/M14_HVG_expression_matrix_by_OD.csv"
)

# Display genes with the largest variation between OD groups
wide["OD_range"] = (
    wide.max(axis=1) - wide.min(axis=1)
)

top_genes = wide.sort_values(
    "OD_range",
    ascending=False
).head(20)

print("\n========== TOP 20 OD-VARIABLE HVGs ==========")
print(top_genes.round(3).to_string())

print("\nSaved:")
print("- M14_HVG_mean_expression_by_OD.csv")
print("- M14_HVG_expression_matrix_by_OD.csv")
