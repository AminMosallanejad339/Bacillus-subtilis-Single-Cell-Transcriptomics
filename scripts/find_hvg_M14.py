import scanpy as sc
import pandas as pd

# Load normalized data
adata = sc.read_h5ad(
    "data/processed/M14_normalized.h5ad"
)

print("========== HIGHLY VARIABLE GENES ==========")
print("Cells:", adata.n_obs)
print("Genes:", adata.n_vars)

# Identify highly variable genes
sc.pp.highly_variable_genes(
    adata,
    flavor="seurat",
    n_top_genes=500
)

# Count selected genes
n_hvg = int(adata.var["highly_variable"].sum())

print("\nNumber of highly variable genes:", n_hvg)

# Display top genes by normalized dispersion
hvg_table = (
    adata.var.loc[adata.var["highly_variable"]]
    .sort_values("dispersions_norm", ascending=False)
)

print("\nTop 20 highly variable genes:")
print(
    hvg_table[
        ["means", "dispersions", "dispersions_norm"]
    ].head(20).round(3).to_string()
)

# Save gene statistics
adata.var.to_csv(
    "data/processed/M14_gene_variability.csv"
)

# Save the annotated AnnData without removing any genes
adata.write_h5ad(
    "data/processed/M14_HVG_annotated.h5ad"
)

# Plot
sc.pl.highly_variable_genes(
    adata,
    show=False
)

import matplotlib.pyplot as plt

plt.savefig(
    "figures/M14_highly_variable_genes.png",
    dpi=300,
    bbox_inches="tight"
)
plt.close()

print("\nSaved:")
print("- data/processed/M14_gene_variability.csv")
print("- data/processed/M14_HVG_annotated.h5ad")
print("- figures/M14_highly_variable_genes.png")

print("\nNo genes or cells were removed.")
