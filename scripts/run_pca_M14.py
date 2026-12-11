import scanpy as sc
import matplotlib.pyplot as plt
from scipy import sparse

# Load normalized data with HVG annotations
adata = sc.read_h5ad(
    "data/processed/M14_HVG_annotated.h5ad"
)

print("========== PCA ANALYSIS ==========")
print("Cells:", adata.n_obs)
print("Genes:", adata.n_vars)

# Select the 500 highly variable genes
adata_hvg = adata[:, adata.var["highly_variable"]].copy()

print("HVGs used:", adata_hvg.n_vars)

# Scale genes for PCA
sc.pp.scale(
    adata_hvg,
    zero_center=True,
    max_value=10
)

# Calculate PCA
sc.tl.pca(
    adata_hvg,
    n_comps=30,
    svd_solver="arpack"
)

# Explained variance
variance = adata_hvg.uns["pca"]["variance_ratio"]

print("\n========== EXPLAINED VARIANCE ==========")

for i, value in enumerate(variance[:10], start=1):
    print(f"PC{i}: {value * 100:.2f}%")

print(
    "First 10 PCs combined:",
    f"{variance[:10].sum() * 100:.2f}%"
)

# Plot PCA colored by OD
sc.pl.pca(
    adata_hvg,
    color="OD",
    components=["1,2"],
    title="M14 PCA colored by OD",
    show=False
)

plt.savefig(
    "figures/M14_PCA_by_OD.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()

# Save PCA object
adata_hvg.write_h5ad(
    "data/processed/M14_PCA.h5ad"
)

print("\nSaved:")
print("- figures/M14_PCA_by_OD.png")
print("- data/processed/M14_PCA.h5ad")
