import scanpy as sc
import pandas as pd
import numpy as np

adata = sc.read_h5ad(
    "data/processed/M14_PCA.h5ad"
)

print("========== PCA SUMMARY ==========")

# Explained variance
variance = adata.uns["pca"]["variance_ratio"]

print("\nExplained variance:")
print(f"PC1: {variance[0]*100:.3f}%")
print(f"PC2: {variance[1]*100:.3f}%")
print(f"PC1 + PC2: {variance[:2].sum()*100:.3f}%")

# Extract PCA coordinates
pca = pd.DataFrame(
    adata.obsm["X_pca"][:, :2],
    columns=["PC1", "PC2"],
    index=adata.obs_names
)

pca["OD"] = adata.obs["OD"].values

# Summary by OD
summary = pca.groupby("OD").agg(
    n_cells=("PC1", "count"),
    PC1_mean=("PC1", "mean"),
    PC1_std=("PC1", "std"),
    PC2_mean=("PC2", "mean"),
    PC2_std=("PC2", "std")
)

print("\n========== PCA BY OD ==========")
print(summary.round(4).to_string())

# Save numerical results
summary.to_csv(
    "data/processed/M14_PCA_summary_by_OD.csv"
)

pca.to_csv(
    "data/processed/M14_PCA_coordinates.csv"
)

print("\nSaved:")
print("M14_PCA_summary_by_OD.csv")
print("M14_PCA_coordinates.csv")
