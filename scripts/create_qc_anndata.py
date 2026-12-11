import scanpy as sc
import pandas as pd

# Load original AnnData
adata = sc.read_h5ad("data/processed/M14_initial.h5ad")

print("========== BEFORE QC ==========")
print("Cells:", adata.n_obs)
print("Genes:", adata.n_vars)

# Keep cells with at least one detected gene
keep_cells = adata.obs["n_genes_by_counts"] > 0

# Create a separate copy; original remains unchanged
adata_qc = adata[keep_cells].copy()

print("\n========== AFTER QC ==========")
print("Cells:", adata_qc.n_obs)
print("Genes:", adata_qc.n_vars)
print("Removed cells:", adata.n_obs - adata_qc.n_obs)

# Summarize retained cells by OD
summary = (
    adata_qc.obs.groupby("OD", observed=True)
    .size()
    .rename("retained_cells")
    .to_frame()
)

print("\n========== RETAINED CELLS BY OD ==========")
print(summary)

# Save filtered AnnData
output_path = "data/processed/M14_nonzero_cells.h5ad"
adata_qc.write_h5ad(output_path)

print("\nSaved:", output_path)
print("Original AnnData was not modified.")
