
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt

from scipy.sparse import csr_array
from sklearn.metrics import adjusted_rand_score


# ============================================================
# 1. PATHS AND SETTINGS
# ============================================================

PROCESSED = Path("data/processed")
OUT = PROCESSED / "final_validation"
FIG = Path("figures/final_validation")

OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

EXPR_FILE = PROCESSED / "M14_normalized.h5ad"
CLUSTER_FILE = PROCESSED / "M14_UMAP_Leiden.h5ad"

RESOLUTIONS = [0.2, 0.3, 0.5, 0.7]
BASELINE_RESOLUTION = 0.5
MIN_CLUSTER_SIZE = 30

CORE_IOL_GENES = [
    "iolB", "iolC", "iolD", "iolE", "iolF",
    "iolG", "iolH", "iolI", "iolJ"
]


# ============================================================
# 2. HELPER FUNCTIONS
# ============================================================

def print_section(title):
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70)


def make_gene_lookup(adata):
    lookup = {}

    for var in adata.var_names:
        original = str(var).strip()
        key = original.lower()

        if key.endswith("_bsubt"):
            key = key[:-6]

        lookup[key] = original

    return lookup


def jaccard(set_a, set_b):
    union = len(set_a | set_b)

    if union == 0:
        return np.nan

    return len(set_a & set_b) / union


# ============================================================
# 3. LOAD DATA
# ============================================================

print_section("LOADING DATA")

if not EXPR_FILE.exists():
    raise FileNotFoundError(EXPR_FILE)

if not CLUSTER_FILE.exists():
    raise FileNotFoundError(CLUSTER_FILE)

adata_expr = sc.read_h5ad(EXPR_FILE)
adata_cluster = sc.read_h5ad(CLUSTER_FILE)

if "leiden" not in adata_cluster.obs:
    raise KeyError("Original Leiden labels not found.")

if set(adata_expr.obs_names) != set(adata_cluster.obs_names):
    raise ValueError("Cell IDs do not match.")

adata_expr = adata_expr[adata_cluster.obs_names, :].copy()

if not adata_expr.obs_names.equals(adata_cluster.obs_names):
    raise ValueError("Cell ordering mismatch.")

if "neighbors" not in adata_cluster.uns:
    raise KeyError("Neighbor graph not found in AnnData.")

print("Cells:", adata_expr.n_obs)
print("Expression genes:", adata_expr.n_vars)

gene_lookup = make_gene_lookup(adata_expr)

matched_genes = [
    g for g in CORE_IOL_GENES
    if g.lower() in gene_lookup
]

if len(matched_genes) < 5:
    raise ValueError(
        f"Too few core Iol genes found: {matched_genes}"
    )

print("Core Iol genes matched:", matched_genes)


# ============================================================
# 4. PREPARE EXPRESSION MATRIX FOR IOL GENES
# ============================================================

print_section("PREPARING IOL EXPRESSION")

positions = [
    adata_expr.var_names.get_loc(gene_lookup[g.lower()])
    for g in matched_genes
]

X = adata_expr.X[:, positions]

if hasattr(X, "toarray"):
    X = X.toarray()

X = np.asarray(X, dtype=np.float32)

print("Iol expression matrix:", X.shape)


# ============================================================
# 5. RUN LEIDEN AT EACH RESOLUTION
# ============================================================

print_section("IDENTIFYING IOL-HIGH CLUSTERS")

if not hasattr(csr_array, "getnnz"):
    csr_array.getnnz = csr_array._getnnz

cluster_sets = {}
cluster_summary = []
all_cluster_scores = []

for resolution in RESOLUTIONS:

    print(f"\nResolution: {resolution}")

    temp = adata_cluster.copy()

    sc.tl.leiden(
        temp,
        resolution=resolution,
        random_state=42,
        flavor="leidenalg",
        key_added="leiden_test"
    )

    labels = temp.obs["leiden_test"].astype(str).values

    unique_clusters = sorted(
        np.unique(labels),
        key=lambda x: int(x)
    )

    scores = []

    for cluster in unique_clusters:

        mask = labels == cluster
        n_cells = int(mask.sum())

        if n_cells < MIN_CLUSTER_SIZE:
            continue

        cluster_expression = X[mask, :]

        gene_means = np.mean(
            cluster_expression,
            axis=0
        )

        score = float(np.mean(gene_means))

        row = {
            "resolution": resolution,
            "cluster": cluster,
            "n_cells": n_cells,
            "mean_core_Iol_score": score,
        }

        scores.append(row)
        all_cluster_scores.append(row)

    score_df = pd.DataFrame(scores)

    if score_df.empty:
        raise RuntimeError(
            f"No eligible cluster at resolution {resolution}"
        )

    best = score_df.sort_values(
        "mean_core_Iol_score",
        ascending=False
    ).iloc[0]

    best_cluster = str(best["cluster"])

    # Store cell IDs, not row positions.
    selected_cells = set(
        adata_expr.obs_names[labels == best_cluster]
    )

    cluster_sets[resolution] = selected_cells

    cluster_summary.append({
        "resolution": resolution,
        "n_clusters": len(unique_clusters),
        "selected_cluster": best_cluster,
        "selected_cluster_size": len(selected_cells),
        "mean_core_Iol_score": float(
            best["mean_core_Iol_score"]
        ),
    })

    print(
        f"Selected cluster: {best_cluster} | "
        f"Cells: {len(selected_cells)} | "
        f"Iol score: {best['mean_core_Iol_score']:.4f}"
    )


# Save cluster selection summary.
cluster_summary = pd.DataFrame(cluster_summary)

cluster_summary.to_csv(
    OUT / "M14_Iol_high_cluster_selection.csv",
    index=False
)

pd.DataFrame(all_cluster_scores).to_csv(
    OUT / "M14_Iol_cluster_scores_all_resolutions.csv",
    index=False
)

print("\nSelected clusters:")
print(cluster_summary.to_string(index=False))


# ============================================================
# 6. PAIRWISE JACCARD SIMILARITY
# ============================================================

print_section("PAIRWISE JACCARD SIMILARITY")

jaccard_matrix = pd.DataFrame(
    index=RESOLUTIONS,
    columns=RESOLUTIONS,
    dtype=float
)

pairwise_rows = []

for res_a in RESOLUTIONS:

    for res_b in RESOLUTIONS:

        set_a = cluster_sets[res_a]
        set_b = cluster_sets[res_b]

        intersection = len(set_a & set_b)
        union = len(set_a | set_b)

        similarity = jaccard(set_a, set_b)

        jaccard_matrix.loc[res_a, res_b] = similarity

        if res_a < res_b:

            pairwise_rows.append({
                "resolution_A": res_a,
                "resolution_B": res_b,
                "cluster_A": cluster_summary.loc[
                    cluster_summary["resolution"] == res_a,
                    "selected_cluster"
                ].iloc[0],
                "cluster_B": cluster_summary.loc[
                    cluster_summary["resolution"] == res_b,
                    "selected_cluster"
                ].iloc[0],
                "cells_A": len(set_a),
                "cells_B": len(set_b),
                "intersection_cells": intersection,
                "union_cells": union,
                "jaccard_similarity": similarity,
                "percent_A_in_B": (
                    100 * intersection / len(set_a)
                ),
                "percent_B_in_A": (
                    100 * intersection / len(set_b)
                ),
            })

pairwise_df = pd.DataFrame(pairwise_rows)

pairwise_df.to_csv(
    OUT / "M14_Iol_cluster_pairwise_Jaccard.csv",
    index=False
)

jaccard_matrix.to_csv(
    OUT / "M14_Iol_cluster_Jaccard_matrix.csv"
)

print("\nPairwise comparisons:")
print(pairwise_df.to_string(index=False))

print("\nJaccard matrix:")
print(jaccard_matrix.to_string())


# ============================================================
# 7. COMPARE EACH RESOLUTION WITH BASELINE 0.5
# ============================================================

print_section("COMPARISON WITH BASELINE RESOLUTION 0.5")

baseline_set = cluster_sets[BASELINE_RESOLUTION]

baseline_rows = []

for resolution in RESOLUTIONS:

    current_set = cluster_sets[resolution]

    intersection = len(baseline_set & current_set)
    union = len(baseline_set | current_set)

    baseline_rows.append({
        "baseline_resolution": BASELINE_RESOLUTION,
        "comparison_resolution": resolution,
        "baseline_cells": len(baseline_set),
        "comparison_cells": len(current_set),
        "shared_cells": intersection,
        "union_cells": union,
        "jaccard_similarity": jaccard(
            baseline_set,
            current_set
        ),
        "baseline_recovery_percent": (
            100 * intersection / len(baseline_set)
        ),
        "comparison_overlap_percent": (
            100 * intersection / len(current_set)
        ),
    })

baseline_df = pd.DataFrame(baseline_rows)

baseline_df.to_csv(
    OUT / "M14_Iol_cluster_Jaccard_vs_baseline.csv",
    index=False
)

print(baseline_df.to_string(index=False))


# ============================================================
# 8. COMPARE CLUSTER LABEL PARTITIONS WITH ARI
# ============================================================

print_section("ARI COMPARISON")

baseline_labels = None
ari_rows = []

for resolution in RESOLUTIONS:

    temp = adata_cluster.copy()

    sc.tl.leiden(
        temp,
        resolution=resolution,
        random_state=42,
        flavor="leidenalg",
        key_added="leiden_test"
    )

    labels = temp.obs["leiden_test"].astype(str).values

    if resolution == BASELINE_RESOLUTION:
        baseline_labels = labels.copy()

    ari = adjusted_rand_score(
        baseline_labels
        if baseline_labels is not None
        else labels,
        labels
    )

    ari_rows.append({
        "resolution": resolution,
        "ARI_vs_baseline": float(ari),
    })

# Ensure baseline is available for all comparisons.
baseline_temp = adata_cluster.copy()

sc.tl.leiden(
    baseline_temp,
    resolution=BASELINE_RESOLUTION,
    random_state=42,
    flavor="leidenalg",
    key_added="leiden_baseline"
)

baseline_labels = (
    baseline_temp.obs["leiden_baseline"].astype(str).values
)

ari_rows = []

for resolution in RESOLUTIONS:

    temp = adata_cluster.copy()

    sc.tl.leiden(
        temp,
        resolution=resolution,
        random_state=42,
        flavor="leidenalg",
        key_added="leiden_test"
    )

    labels = temp.obs["leiden_test"].astype(str).values

    ari_rows.append({
        "resolution": resolution,
        "ARI_vs_baseline_0.5": float(
            adjusted_rand_score(baseline_labels, labels)
        ),
    })

ari_df = pd.DataFrame(ari_rows)

ari_df.to_csv(
    OUT / "M14_Leiden_ARI_vs_baseline.csv",
    index=False
)

print(ari_df.to_string(index=False))


# ============================================================
# 9. JACCARD HEATMAP
# ============================================================

print_section("GENERATING JACCARD HEATMAP")

fig, ax = plt.subplots(figsize=(7, 6))

im = ax.imshow(
    jaccard_matrix.values,
    vmin=0,
    vmax=1,
    cmap="viridis"
)

ax.set_xticks(range(len(RESOLUTIONS)))
ax.set_xticklabels(RESOLUTIONS)

ax.set_yticks(range(len(RESOLUTIONS)))
ax.set_yticklabels(RESOLUTIONS)

ax.set_xlabel("Leiden resolution")
ax.set_ylabel("Leiden resolution")
ax.set_title("Jaccard similarity of Iol-high cell populations")

for i in range(len(RESOLUTIONS)):
    for j in range(len(RESOLUTIONS)):
        ax.text(
            j,
            i,
            f"{jaccard_matrix.iloc[i, j]:.3f}",
            ha="center",
            va="center",
            color="white"
        )

fig.colorbar(
    im,
    ax=ax,
    label="Jaccard similarity"
)

fig.tight_layout()

fig.savefig(
    FIG / "M14_Iol_cluster_Jaccard_heatmap.png",
    dpi=300
)

plt.close(fig)


# ============================================================
# 10. FINAL INTERPRETATION SUMMARY
# ============================================================

print_section("FINAL JACCARD SUMMARY")

baseline_comparisons = baseline_df[
    baseline_df["comparison_resolution"] != BASELINE_RESOLUTION
]

mean_jaccard = float(
    baseline_comparisons["jaccard_similarity"].mean()
)

min_jaccard = float(
    baseline_comparisons["jaccard_similarity"].min()
)

max_jaccard = float(
    baseline_comparisons["jaccard_similarity"].max()
)

summary = [
    "M14 IOL-HIGH POPULATION JACCARD VALIDATION",
    "==========================================",
    "",
    "Selected Iol-high clusters:",
    cluster_summary.to_string(index=False),
    "",
    "Jaccard comparisons against resolution 0.5:",
    baseline_df.to_string(index=False),
    "",
    f"Mean non-baseline Jaccard: {mean_jaccard:.4f}",
    f"Minimum non-baseline Jaccard: {min_jaccard:.4f}",
    f"Maximum non-baseline Jaccard: {max_jaccard:.4f}",
    "",
    "Interpretation:",
    "- Jaccard measures overlap between selected cell populations.",
    "- It is distinct from ARI, which compares complete partitions.",
    "- A high Jaccard indicates that similar cells remain grouped.",
    "- Similar cluster sizes alone do not prove cell identity overlap.",
    "- Results depend on the selected Iol genes and cluster selection rule.",
    "- This is computational robustness evidence, not biological replication.",
]

summary_file = OUT / "M14_Iol_Jaccard_validation_summary.txt"

summary_file.write_text(
    "\n".join(summary),
    encoding="utf-8"
)


# ============================================================
# 11. FINISH
# ============================================================

print_section("ANALYSIS COMPLETED")

print("Output directory:", OUT)
print("Figure directory:", FIG)
print("Summary:", summary_file)

print("\nGenerated files:")

for path in sorted(OUT.glob("*Jaccard*")):
    print(" -", path.name)

print("\nGenerated figure:")
print(" - M14_Iol_cluster_Jaccard_heatmap.png")

print("\nAll Jaccard comparisons completed.")
