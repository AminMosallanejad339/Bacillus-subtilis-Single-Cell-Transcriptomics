import scanpy as sc
import numpy as np
from scipy import sparse

# Load QC-filtered data
adata = sc.read_h5ad(
    "data/processed/M14_nonzero_cells.h5ad"
)

print("========== BEFORE NORMALIZATION ==========")
print("Cells:", adata.n_obs)
print("Genes:", adata.n_vars)

# Preserve the original expression matrix
adata.layers["counts"] = adata.X.copy()

# Normalize each cell to a common total
sc.pp.normalize_total(
    adata,
    target_sum=10000
)

# Logarithmic transformation
sc.pp.log1p(adata)

print("\n========== AFTER NORMALIZATION ==========")
print("Matrix type:", type(adata.X))
print("Is sparse:", sparse.issparse(adata.X))

# Check values
if sparse.issparse(adata.X):
    values = adata.X.data
else:
    values = np.asarray(adata.X).ravel()

print("Minimum:", float(values.min()))
print("Maximum:", float(values.max()))

# Save normalized data
output_path = "data/processed/M14_normalized.h5ad"
adata.write_h5ad(output_path)

print("\nSaved:", output_path)
print("Original counts preserved in adata.layers['counts']")
