import scanpy as sc
import pandas as pd
import numpy as np

adata = sc.read_h5ad(
    "data/processed/M14_PCA.h5ad"
)

# PCA loadings
loadings = pd.DataFrame(
    adata.varm["PCs"],
    index=adata.var_names,
    columns=[
        f"PC{i+1}"
        for i in range(adata.varm["PCs"].shape[1])
    ]
)

print("========== PCA LOADINGS ==========")

for pc in ["PC1", "PC2"]:

    print(f"\n========== {pc} ==========")

    # Highest positive loadings
    positive = loadings[pc].sort_values(
        ascending=False
    ).head(15)

    # Highest negative loadings
    negative = loadings[pc].sort_values(
        ascending=True
    ).head(15)

    print("\nTop positive genes:")
    print(positive.round(5).to_string())

    print("\nTop negative genes:")
    print(negative.round(5).to_string())

# Save all loadings
loadings.to_csv(
    "data/processed/M14_PCA_loadings.csv"
)

print("\nSaved:")
print("data/processed/M14_PCA_loadings.csv")
