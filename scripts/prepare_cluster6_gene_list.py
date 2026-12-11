
import pandas as pd

markers = pd.read_csv(
    "data/processed/M14_all_cluster_markers_verified.csv"
)

cluster6 = markers[
    (markers["group"].astype(str) == "6") &
    (markers["scores"] > 0) &
    (markers["logfoldchanges"] > 0.25) &
    (markers["pvals_adj"] < 0.05)
].copy()

cluster6 = cluster6.sort_values(
    "scores",
    ascending=False
)

cluster6.to_csv(
    "data/processed/M14_cluster6_significant_markers.csv",
    index=False
)

cluster6["names"].to_csv(
    "data/processed/M14_cluster6_gene_list.txt",
    index=False,
    header=False
)

print("Significant positive markers:", len(cluster6))

print("\nTop 20 genes:")
print(
    cluster6[
        ["names", "logfoldchanges", "pvals_adj"]
    ].head(20).to_string(index=False)
)

print("\nSaved:")
print("data/processed/M14_cluster6_significant_markers.csv")
print("data/processed/M14_cluster6_gene_list.txt")
