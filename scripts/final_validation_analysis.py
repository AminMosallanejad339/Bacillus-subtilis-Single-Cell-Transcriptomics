
from pathlib import Path
import gzip
import warnings

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt

from scipy.sparse import csr_array
from sklearn.metrics import adjusted_rand_score
from Bio import SeqIO


# ============================================================
# 1. PROJECT PATHS AND SETTINGS
# ============================================================

ROOT = Path(".")
PROCESSED = ROOT / "data" / "processed"
RAW = ROOT / "data" / "raw"

OUT = PROCESSED / "final_validation"
FIG = ROOT / "figures" / "final_validation"

OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

NORMALIZED_FILE = PROCESSED / "M14_normalized.h5ad"
CLUSTER_FILE = PROCESSED / "M14_UMAP_Leiden.h5ad"

RESOLUTIONS = [0.2, 0.3, 0.5, 0.7]

IOL_GENES = [
    "iolB", "iolC", "iolD", "iolE", "iolF",
    "iolG", "iolH", "iolI", "iolJ", "iolR",
    "iolS", "iolT", "yisS", "mmsA"
]

CORE_IOL_GENES = [
    "iolB", "iolC", "iolD", "iolE", "iolF",
    "iolG", "iolH", "iolI", "iolJ"
]

IOL_LOCUS = {
    "iolB": "U712_20105",
    "iolC": "U712_20100",
    "iolD": "U712_20095",
    "iolE": "U712_20090",
    "iolF": "U712_20085",
    "iolG": "U712_20080",
    "iolH": "U712_20075",
    "iolI": "U712_20070",
    "iolJ": "U712_20065",
    "iolR": "U712_20115",
    "iolS": "U712_20120",
    "iolT": "U712_03130",
}

IOL_FUNCTIONS = {
    "iolB": "5-deoxy-glucuronate isomerase",
    "iolC": "5-dehydro-2-deoxygluconokinase",
    "iolD": "Trihydroxycyclohexane-dione hydrolase",
    "iolE": "Inosose dehydratase",
    "iolF": "Minor myo-inositol transporter",
    "iolG": "Myo-inositol 2-dehydrogenase",
    "iolH": "Putative sugar-phosphate epimerase",
    "iolI": "Inosose isomerase",
    "iolJ": "6-phospho-5-dehydro-2-deoxy-D-gluconate aldolase",
    "iolR": "IolR transcriptional regulator",
    "iolS": "IolS protein",
    "iolT": "Major myo-inositol transporter",
}


# ============================================================
# 2. HELPER FUNCTIONS
# ============================================================

def print_section(title):
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70)


def make_gene_lookup(adata):
    """
    Build a lookup that accepts both iolB and iolB_BSUBT.
    Original var_names are retained.
    """
    lookup = {}

    for var in adata.var_names:
        original = str(var).strip()
        key = original.lower()

        if key.endswith("_bsubt"):
            key = key[:-6]

        lookup[key] = original

    return lookup


def dense_gene_matrix(adata, genes, lookup=None):
    """Return cell-by-gene matrix for requested genes."""

    if lookup is None:
        lookup = make_gene_lookup(adata)

    available = [
        gene for gene in genes
        if gene.lower() in lookup
    ]

    if not available:
        print("WARNING: No requested genes were matched.")
        return [], np.empty((adata.n_obs, 0), dtype=np.float32)

    positions = [
        adata.var_names.get_loc(lookup[gene.lower()])
        for gene in available
    ]

    X = adata.X[:, positions]

    if hasattr(X, "toarray"):
        X = X.toarray()

    print(f"Matched {len(available)} of {len(genes)} requested genes.")

    return available, np.asarray(X, dtype=np.float32)


def get_genbank_path():
    candidates = [
        RAW / "PY79_genomic.gbff.gz",
        RAW / "PY79_genomic.gbff",
    ]

    for path in candidates:
        if path.exists():
            return path

    raise FileNotFoundError(
        "GenBank file not found. Expected "
        "data/raw/PY79_genomic.gbff.gz"
    )


def extract_genbank_annotations(path):
    """Extract CDS annotations from PY79 GenBank file."""

    if str(path).endswith(".gz"):
        handle = gzip.open(path, "rt")
    else:
        handle = open(path, "r")

    rows = []

    with handle:
        for record in SeqIO.parse(handle, "genbank"):

            for feature in record.features:

                if feature.type != "CDS":
                    continue

                q = feature.qualifiers

                def first_value(key):
                    values = q.get(key, [])
                    return values[0] if values else ""

                rows.append({
                    "locus_tag": first_value("locus_tag"),
                    "gene": first_value("gene"),
                    "product": first_value("product"),
                    "protein_id": first_value("protein_id"),
                    "EC_number": ";".join(q.get("EC_number", [])),
                    "old_locus_tag": ";".join(
                        q.get("old_locus_tag", [])
                    ),
                    "note": ";".join(q.get("note", [])),
                    "start": int(feature.location.start),
                    "end": int(feature.location.end),
                })

    return pd.DataFrame(rows)


# ============================================================
# 3. LOAD INPUT DATA
# ============================================================

print_section("LOADING INPUT DATA")

for path in [NORMALIZED_FILE, CLUSTER_FILE]:
    if not path.exists():
        raise FileNotFoundError(f"Missing file: {path}")

adata_expr = sc.read_h5ad(NORMALIZED_FILE)
adata_cluster = sc.read_h5ad(CLUSTER_FILE)

print("Normalized data:", adata_expr.shape)
print("Cluster data:", adata_cluster.shape)

if "OD" not in adata_expr.obs.columns:
    raise KeyError("OD annotation is missing.")

if "leiden" not in adata_cluster.obs.columns:
    raise KeyError("Leiden labels are missing.")

# Confirm cell identity and ordering.
if set(adata_expr.obs_names) != set(adata_cluster.obs_names):
    raise ValueError("Cell IDs do not match between input files.")

adata_expr = adata_expr[adata_cluster.obs_names, :].copy()

if not adata_expr.obs_names.equals(adata_cluster.obs_names):
    raise ValueError("Cell ordering synchronization failed.")

adata_cluster.obs["OD"] = (
    adata_expr.obs["OD"].astype(str).values
)

adata_cluster.obs["leiden"] = (
    adata_cluster.obs["leiden"].astype(str)
)

gene_lookup = make_gene_lookup(adata_expr)

print("Matched cells:", adata_expr.n_obs)
print("Expression genes:", adata_expr.n_vars)
print("Original clusters:", adata_cluster.obs["leiden"].nunique())


# ============================================================
# 4. MATCH IOL GENES
# ============================================================

print_section("MATCHING IOL GENES")

available_iol, X_iol = dense_gene_matrix(
    adata_expr,
    IOL_GENES,
    gene_lookup
)

print("Matched genes:", available_iol)

if not available_iol:
    raise ValueError(
        "No Iol genes found. Check var_names and gene identifiers."
    )

pd.DataFrame({
    "requested_gene": IOL_GENES,
    "matched_var_name": [
        gene_lookup.get(g.lower(), "")
        for g in IOL_GENES
    ]
}).to_csv(
    OUT / "M14_Iol_gene_name_mapping.csv",
    index=False
)


# ============================================================
# 5. ORIGINAL CLUSTER 6 EXPRESSION
# ============================================================

print_section("ORIGINAL CLUSTER 6: IOL EXPRESSION")

labels_original = adata_cluster.obs["leiden"].values

if "6" not in set(labels_original):
    raise ValueError("Original cluster 6 was not found.")

cluster6_mask = labels_original == "6"

print("Cluster 6 cells:", int(cluster6_mask.sum()))
print("Other cells:", int((~cluster6_mask).sum()))

rows = []

for j, gene in enumerate(available_iol):

    values = X_iol[:, j]

    in_cluster = values[cluster6_mask]
    outside = values[~cluster6_mask]

    rows.append({
        "gene": gene,
        "mean_log1p_cluster6": float(np.mean(in_cluster)),
        "mean_log1p_other_cells": float(np.mean(outside)),
        "difference_mean_log1p": float(
            np.mean(in_cluster) - np.mean(outside)
        ),
        "pct_expressing_cluster6": float(
            np.mean(in_cluster > 0) * 100
        ),
        "pct_expressing_other_cells": float(
            np.mean(outside > 0) * 100
        ),
        "n_cluster6": int(len(in_cluster)),
        "n_other_cells": int(len(outside)),
    })

cluster6_evidence = pd.DataFrame(rows)

cluster6_evidence.to_csv(
    OUT / "M14_cluster6_Iol_expression_recomputed.csv",
    index=False
)

print(cluster6_evidence.to_string(index=False))


# ============================================================
# 6. IOL EXPRESSION ACROSS OD GROUPS
# ============================================================

print_section("IOL EXPRESSION ACROSS OD GROUPS")

od_values = adata_expr.obs["OD"].astype(str).values

od_order = sorted(
    pd.unique(od_values),
    key=lambda x: float(x.replace("OD", ""))
)

od_rows = []
od_cluster_rows = []

for od in od_order:

    od_mask = od_values == od
    od_cluster_mask = od_mask & cluster6_mask

    for j, gene in enumerate(available_iol):

        values = X_iol[:, j]

        group_values = values[od_mask]
        cluster_values = values[od_cluster_mask]

        od_rows.append({
            "OD": od,
            "gene": gene,
            "n_cells": int(od_mask.sum()),
            "mean_log1p_expression": float(
                np.mean(group_values)
            ),
            "pct_expressing": float(
                np.mean(group_values > 0) * 100
            ),
        })

        od_cluster_rows.append({
            "OD": od,
            "gene": gene,
            "n_cluster6_cells": int(od_cluster_mask.sum()),
            "mean_log1p_expression_cluster6": (
                float(np.mean(cluster_values))
                if len(cluster_values) else np.nan
            ),
            "pct_expressing_cluster6": (
                float(np.mean(cluster_values > 0) * 100)
                if len(cluster_values) else np.nan
            ),
        })

od_expression = pd.DataFrame(od_rows)
od_cluster_expression = pd.DataFrame(od_cluster_rows)

od_expression.to_csv(
    OUT / "M14_Iol_expression_by_OD_recomputed.csv",
    index=False
)

od_cluster_expression.to_csv(
    OUT / "M14_Iol_expression_in_cluster6_by_OD.csv",
    index=False
)

# Fraction of each OD group belonging to cluster 6.
od_cluster_summary = []

for od in od_order:

    od_mask = od_values == od
    total = int(od_mask.sum())
    n_cluster = int((od_mask & cluster6_mask).sum())

    od_cluster_summary.append({
        "OD": od,
        "total_cells": total,
        "cluster6_cells": n_cluster,
        "cluster6_percent_within_OD": (
            100 * n_cluster / total if total else np.nan
        ),
    })

od_cluster_summary = pd.DataFrame(od_cluster_summary)

od_cluster_summary.to_csv(
    OUT / "M14_cluster6_fraction_by_OD_recomputed.csv",
    index=False
)

print("\nCluster 6 representation by OD:")
print(od_cluster_summary.to_string(index=False))


# ============================================================
# 7. PLOT IOL EXPRESSION HEATMAPS
# ============================================================

print_section("GENERATING IOL FIGURES")

heatmap_genes = [
    g for g in CORE_IOL_GENES
    if g in available_iol
]

mean_matrix = (
    od_expression[
        od_expression["gene"].isin(heatmap_genes)
    ]
    .pivot(
        index="gene",
        columns="OD",
        values="mean_log1p_expression"
    )
    .reindex(index=heatmap_genes, columns=od_order)
)

fig, ax = plt.subplots(figsize=(10, 6))

im = ax.imshow(
    mean_matrix.values,
    aspect="auto",
    cmap="viridis"
)

ax.set_xticks(range(len(od_order)))
ax.set_xticklabels(od_order)

ax.set_yticks(range(len(heatmap_genes)))
ax.set_yticklabels(heatmap_genes)

ax.set_xlabel("OD group")
ax.set_ylabel("Iol gene")
ax.set_title("Mean normalized Iol expression across OD groups")

fig.colorbar(
    im,
    ax=ax,
    label="Mean log1p-normalized expression"
)

fig.tight_layout()

fig.savefig(
    FIG / "M14_Iol_mean_expression_by_OD.png",
    dpi=300
)

plt.close(fig)


pct_matrix = (
    od_expression[
        od_expression["gene"].isin(heatmap_genes)
    ]
    .pivot(
        index="gene",
        columns="OD",
        values="pct_expressing"
    )
    .reindex(index=heatmap_genes, columns=od_order)
)

fig, ax = plt.subplots(figsize=(10, 6))

im = ax.imshow(
    pct_matrix.values,
    aspect="auto",
    cmap="magma"
)

ax.set_xticks(range(len(od_order)))
ax.set_xticklabels(od_order)

ax.set_yticks(range(len(heatmap_genes)))
ax.set_yticklabels(heatmap_genes)

ax.set_xlabel("OD group")
ax.set_ylabel("Iol gene")
ax.set_title("Percentage of cells expressing Iol genes")

fig.colorbar(
    im,
    ax=ax,
    label="Cells expressing gene (%)"
)

fig.tight_layout()

fig.savefig(
    FIG / "M14_Iol_pct_expressing_by_OD.png",
    dpi=300
)

plt.close(fig)


# ============================================================
# 8. LEIDEN RESOLUTION SENSITIVITY
# ============================================================

print_section("LEIDEN RESOLUTION SENSITIVITY")

if "neighbors" not in adata_cluster.uns:
    raise KeyError("Neighbor graph is missing from AnnData.")

if not hasattr(csr_array, "getnnz"):
    csr_array.getnnz = csr_array._getnnz

resolution_summary = []
resolution_cluster_tables = []

for resolution in RESOLUTIONS:

    print(f"\nRunning Leiden resolution {resolution}...")

    temp = adata_cluster.copy()

    sc.tl.leiden(
        temp,
        resolution=resolution,
        random_state=42,
        flavor="leidenalg",
        key_added="leiden_test"
    )

    labels = temp.obs["leiden_test"].astype(str).values

    unique_clusters = np.unique(labels)

    cluster_sizes = pd.Series(labels).value_counts()

    # Find the cluster with the highest mean core-Iol score.
    scores = []

    for cluster in sorted(
        unique_clusters,
        key=lambda x: int(x)
    ):

        mask = labels == cluster
        n_cells = int(mask.sum())

        # Exclude very small clusters from candidate selection.
        if n_cells < 30:
            continue

        gene_means = []

        for gene in CORE_IOL_GENES:

            if gene.lower() not in gene_lookup:
                continue

            pos = adata_expr.var_names.get_loc(
                gene_lookup[gene.lower()]
            )

            values = adata_expr.X[mask, pos]

            if hasattr(values, "toarray"):
                values = values.toarray()

            gene_means.append(float(np.mean(values)))

        if gene_means:

            scores.append({
                "resolution": resolution,
                "cluster": cluster,
                "n_cells": n_cells,
                "mean_core_Iol_score": float(
                    np.mean(gene_means)
                ),
            })

    score_df = pd.DataFrame(scores)

    if not score_df.empty:

        best_row = score_df.sort_values(
            "mean_core_Iol_score",
            ascending=False
        ).iloc[0]

        best_cluster = str(best_row["cluster"])
        best_score = float(best_row["mean_core_Iol_score"])
        best_n = int(best_row["n_cells"])

    else:

        best_cluster = None
        best_score = np.nan
        best_n = 0

    ari = adjusted_rand_score(
        labels_original,
        labels
    )

    resolution_summary.append({
        "resolution": resolution,
        "n_clusters": len(unique_clusters),
        "smallest_cluster": int(cluster_sizes.min()),
        "largest_cluster": int(cluster_sizes.max()),
        "ARI_vs_original": float(ari),
        "highest_Iol_cluster": best_cluster,
        "highest_Iol_cluster_cells": best_n,
        "highest_Iol_score": best_score,
    })

    for cluster in sorted(
        unique_clusters,
        key=lambda x: int(x)
    ):

        mask = labels == cluster
        n_cells = int(mask.sum())

        for od in od_order:

            n_od = int(np.sum(mask & (od_values == od)))

            resolution_cluster_tables.append({
                "resolution": resolution,
                "cluster": cluster,
                "cluster_size": n_cells,
                "OD": od,
                "cells_in_OD": n_od,
                "percent_of_cluster": (
                    100 * n_od / n_cells
                    if n_cells else np.nan
                ),
            })

    print(
        f"Clusters: {len(unique_clusters)} | "
        f"Largest: {cluster_sizes.max()} | "
        f"Smallest: {cluster_sizes.min()} | "
        f"Highest-Iol cluster: {best_cluster}"
    )


resolution_summary = pd.DataFrame(resolution_summary)

resolution_summary.to_csv(
    OUT / "M14_Leiden_Iol_resolution_sensitivity.csv",
    index=False
)

pd.DataFrame(resolution_cluster_tables).to_csv(
    OUT / "M14_Leiden_cluster_OD_composition_by_resolution.csv",
    index=False
)

print("\nResolution summary:")
print(resolution_summary.to_string(index=False))


# Resolution sensitivity plot.
fig, ax = plt.subplots(figsize=(7, 5))

ax.plot(
    resolution_summary["resolution"],
    resolution_summary["n_clusters"],
    marker="o"
)

ax.set_xlabel("Leiden resolution")
ax.set_ylabel("Number of clusters")
ax.set_title("Leiden cluster-number sensitivity")
ax.grid(True, alpha=0.3)

fig.tight_layout()

fig.savefig(
    FIG / "M14_Leiden_resolution_sensitivity.png",
    dpi=300
)

plt.close(fig)


# ============================================================
# 9. GENBANK ANNOTATION
# ============================================================

print_section("GENBANK FUNCTIONAL ANNOTATION")

genbank_path = get_genbank_path()

print("Using GenBank:", genbank_path)

genbank_df = extract_genbank_annotations(genbank_path)

if genbank_df.empty:
    raise RuntimeError("No CDS records extracted from GenBank.")

genbank_df.to_csv(
    OUT / "PY79_all_CDS_annotations.csv",
    index=False
)

# Curated Iol mapping validation.
curated_rows = []

for gene, locus in IOL_LOCUS.items():

    match = genbank_df[
        genbank_df["locus_tag"] == locus
    ]

    if len(match):

        row = match.iloc[0]

        product = row["product"]
        protein_id = row["protein_id"]

        status = "locus_tag_matched"

    else:

        product = ""
        protein_id = ""

        status = "locus_tag_not_found"

    curated_rows.append({
        "gene_symbol": gene,
        "locus_tag": locus,
        "functional_role_reference": IOL_FUNCTIONS.get(
            gene, ""
        ),
        "genbank_product": product,
        "protein_id": protein_id,
        "validation_status": status,
    })


curated_iol = pd.DataFrame(curated_rows)

curated_iol.to_csv(
    OUT / "M14_PY79_curated_Iol_annotation.csv",
    index=False
)

print("\nCurated Iol annotation:")
print(curated_iol.to_string(index=False))


# ============================================================
# 10. SEARCH ACO AND MMSA CANDIDATES
# ============================================================

print_section("ACO AND MMSA ANNOTATION SEARCH")

search_terms = [
    "acetoin",
    "methylmalonate semialdehyde",
    "acetolactate",
    "dihydrolipoyl",
    "aco",
    "mmsa",
    "inositol",
    "inosose",
]

def relevant_annotation(row):

    combined = " ".join([
        str(row["gene"]),
        str(row["product"]),
        str(row["note"]),
        str(row["old_locus_tag"]),
    ]).lower()

    return any(term in combined for term in search_terms)


candidate_mask = genbank_df.apply(
    relevant_annotation,
    axis=1
)

genbank_candidates = genbank_df[
    candidate_mask
].copy()

genbank_candidates.to_csv(
    OUT / "PY79_Aco_MmsA_Iol_annotation_candidates.csv",
    index=False
)

target_symbols = {
    "acoa", "acob", "acoc", "acol", "mmsa"
}

exact_symbol_matches = genbank_df[
    genbank_df["gene"]
    .astype(str)
    .str.lower()
    .isin(target_symbols)
].copy()

exact_symbol_matches.to_csv(
    OUT / "PY79_exact_Aco_MmsA_gene_symbol_matches.csv",
    index=False
)

print("\nRelevant GenBank candidates:")

print(
    genbank_candidates[
        ["locus_tag", "gene", "product", "EC_number"]
    ].to_string(index=False)
)

print("\nExact Aco/MmsA gene-symbol matches:")

if exact_symbol_matches.empty:

    print("No exact gene qualifier matches found.")

else:

    print(
        exact_symbol_matches[
            ["locus_tag", "gene", "product", "EC_number"]
        ].to_string(index=False)
    )


# ============================================================
# 11. FINAL SUMMARY REPORT
# ============================================================

print_section("FINAL VALIDATION SUMMARY")

summary_lines = [
    "M14 FINAL VALIDATION ANALYSIS",
    "============================",
    "",
    f"Cells analyzed: {adata_expr.n_obs}",
    f"Genes in normalized matrix: {adata_expr.n_vars}",
    f"Original Leiden clusters: "
    f"{adata_cluster.obs['leiden'].nunique()}",
    f"Original cluster 6 cells: "
    f"{int(cluster6_mask.sum())}",
    f"Matched Iol genes: {len(available_iol)}",
    "",
    "Leiden resolution sensitivity:",
    resolution_summary.to_string(index=False),
    "",
    "Cluster 6 representation by OD:",
    od_cluster_summary.to_string(index=False),
    "",
    "Important interpretation notes:",
    "- Expression values are descriptive normalized log1p values.",
    "- Percentage expressing means percentage of cells with value > 0.",
    "- Cluster numbers can change across Leiden resolutions.",
    "- The highest-Iol cluster is not necessarily cluster 6.",
    "- A single M14 sample does not provide biological replication.",
    "- Cell-level marker p-values may be affected by pseudoreplication.",
    "- GenBank product matches support annotation, not pathway activity.",
    "- AcoA/B/C/L and MmsA are not assigned to locus tags",
    "  without direct supporting evidence.",
    "- OD groups are treated as supplied annotations, not",
    "  automatically as definitive growth phases.",
]

summary_file = OUT / "M14_final_validation_summary.txt"

summary_file.write_text(
    "\n".join(summary_lines),
    encoding="utf-8"
)


# ============================================================
# 12. FINISH
# ============================================================

print_section("ANALYSIS COMPLETED")

print("Output directory:", OUT)
print("Figure directory:", FIG)

print("\nGenerated data files:")

for path in sorted(OUT.iterdir()):
    print(" -", path.name)

print("\nGenerated figures:")

for path in sorted(FIG.iterdir()):
    print(" -", path.name)

print("\nSummary file:", summary_file)
print("\nAll steps completed successfully.")
