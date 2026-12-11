
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from scipy.sparse import csr_matrix, csr_array
import umap.umap_ as umap_module


# =====================================================
# 1. COMPATIBILITY FIXES
# =====================================================

# Compatibility fix for SciPy csr_array and Scanpy
if not hasattr(csr_array, "getnnz"):
    csr_array.getnnz = csr_array._getnnz


# Compatibility fix for non-contiguous arrays passed to Numba
_original_compute_membership_strengths = (
    umap_module.compute_membership_strengths
)


def _contiguous_membership_strengths(
    knn_indices,
    knn_dists,
    sigmas,
    rhos,
    *args,
    **kwargs
):
    knn_indices = np.ascontiguousarray(knn_indices)
    knn_dists = np.ascontiguousarray(knn_dists)
    sigmas = np.ascontiguousarray(sigmas)
    rhos = np.ascontiguousarray(rhos)

    return _original_compute_membership_strengths(
        knn_indices,
        knn_dists,
        sigmas,
        rhos,
        *args,
        **kwargs
    )


umap_module.compute_membership_strengths = (
    _contiguous_membership_strengths
)


# =====================================================
# 2. LOAD DATA
# =====================================================

print("\n========== LOAD DATA ==========")

adata = sc.read_h5ad(
    "data/processed/M14_PCA.h5ad"
)

print("Cells:", adata.n_obs)
print("Genes:", adata.n_vars)
print("PCA shape:", adata.obsm["X_pca"].shape)

adata.obsm["X_pca"] = np.asarray(
    adata.obsm["X_pca"]
)


# =====================================================
# 3. COMPUTE NEIGHBOR GRAPH
# =====================================================

print("\n========== COMPUTE NEIGHBORS ==========")

sc.pp.neighbors(
    adata,
    n_neighbors=15,
    n_pcs=20,
    random_state=42,
    method="umap"
)

# Ensure standard CSR matrices
adata.obsp["distances"] = csr_matrix(
    adata.obsp["distances"]
)

adata.obsp["connectivities"] = csr_matrix(
    adata.obsp["connectivities"]
)

print("Neighbor graph created successfully.")


# =====================================================
# 4. COMPUTE UMAP
# =====================================================

print("\n========== COMPUTE UMAP ==========")

sc.tl.umap(
    adata,
    random_state=42
)

print("UMAP completed successfully.")


# =====================================================
# 5. LEIDEN CLUSTERING
# =====================================================

print("\n========== LEIDEN CLUSTERING ==========")

sc.tl.leiden(
    adata,
    resolution=0.5,
    random_state=42,
    key_added="leiden"
)

print("Leiden clustering completed.")


# =====================================================
# 6. CLUSTER COUNTS
# =====================================================

print("\n========== CLUSTER COUNTS ==========")

cluster_counts = (
    adata.obs["leiden"]
    .value_counts()
    .sort_index()
)

print(cluster_counts.to_string())


# =====================================================
# 7. CLUSTER DISTRIBUTION BY OD
# =====================================================

print("\n========== CLUSTER BY OD ==========")

cluster_od = pd.crosstab(
    adata.obs["leiden"],
    adata.obs["OD"]
)

print(cluster_od.to_string())

cluster_od.to_csv(
    "data/processed/M14_cluster_by_OD.csv"
)


# =====================================================
# 8. UMAP PLOT - LEIDEN CLUSTERS
# =====================================================

print("\n========== SAVE UMAP FIGURES ==========")

sc.pl.umap(
    adata,
    color="leiden",
    title="M14 UMAP - Leiden clusters",
    show=False
)

plt.savefig(
    "figures/M14_UMAP_leiden.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close("all")


# =====================================================
# 9. UMAP PLOT - OD GROUPS
# =====================================================

sc.pl.umap(
    adata,
    color="OD",
    title="M14 UMAP - OD groups",
    show=False
)

plt.savefig(
    "figures/M14_UMAP_by_OD.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close("all")


# =====================================================
# 10. SAVE ANNDATA
# =====================================================

print("\n========== SAVE ANNDATA ==========")

adata.write_h5ad(
    "data/processed/M14_UMAP_Leiden.h5ad"
)


# =====================================================
# 11. FINAL OUTPUT
# =====================================================

print("\n========== ANALYSIS COMPLETED ==========")

print("Saved files:")
print("1. data/processed/M14_UMAP_Leiden.h5ad")
print("2. data/processed/M14_cluster_by_OD.csv")
print("3. figures/M14_UMAP_leiden.png")
print("4. figures/M14_UMAP_by_OD.png")
