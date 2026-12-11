
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# Load the already pivoted mean-expression matrix
matrix = pd.read_csv(
    "data/processed/M14_iol_mean_expression_by_OD.csv",
    index_col=[0, 1]
)

# Keep only all-cell population
matrix = matrix.loc["all_cells"]

# Order OD groups
od_order = [
    "OD0.4", "OD1.0", "OD1.7",
    "OD2.0", "OD2.7", "OD3.2"
]

matrix = matrix.reindex(columns=od_order)

# Remove missing values if any
matrix = matrix.fillna(0)

# Plot heatmap
plt.figure(figsize=(10, 7))

sns.heatmap(
    matrix,
    cmap="YlOrRd",
    linewidths=0.4,
    linecolor="white",
    cbar_kws={
        "label": "Mean log-normalized expression"
    }
)

plt.title(
    "M14: Iol-related gene expression across OD groups"
)

plt.xlabel("OD group")
plt.ylabel("Gene")
plt.tight_layout()

plt.savefig(
    "figures/M14_iol_expression_by_OD_heatmap.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()

print("Heatmap saved successfully:")
print(
    "figures/M14_iol_expression_by_OD_heatmap.png"
)
