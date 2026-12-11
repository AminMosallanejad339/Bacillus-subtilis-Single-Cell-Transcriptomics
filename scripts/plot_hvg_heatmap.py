import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# Load mean expression matrix
df = pd.read_csv(
    "data/processed/M14_HVG_expression_matrix_by_OD.csv",
    index_col=0
)

# Keep OD groups in the correct order
od_order = [
    "OD0.4", "OD1.0", "OD1.7",
    "OD2.0", "OD2.7", "OD3.2"
]

df = df[od_order]

# Select 20 genes with the largest expression range
df["OD_range"] = df.max(axis=1) - df.min(axis=1)

top20 = df.sort_values(
    "OD_range",
    ascending=False
).head(20)

# Remove the range column
plot_data = top20[od_order]

# Standardize each gene across OD groups
row_mean = plot_data.mean(axis=1)
row_std = plot_data.std(axis=1).replace(0, 1)

zscore = plot_data.sub(row_mean, axis=0).div(
    row_std, axis=0
)

# Plot heatmap
fig, ax = plt.subplots(figsize=(10, 9))

im = ax.imshow(
    zscore.values,
    aspect="auto",
    cmap="RdBu_r",
    vmin=-2,
    vmax=2
)

ax.set_xticks(range(len(od_order)))
ax.set_xticklabels(od_order)

ax.set_yticks(range(len(zscore.index)))
ax.set_yticklabels(zscore.index)

ax.set_xlabel("OD group")
ax.set_ylabel("Gene")
ax.set_title("Top 20 OD-variable HVGs in M14")

cbar = fig.colorbar(im, ax=ax)
cbar.set_label("Expression z-score across OD groups")

plt.tight_layout()

plt.savefig(
    "figures/M14_top20_HVG_heatmap.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()

print("Saved: figures/M14_top20_HVG_heatmap.png")
