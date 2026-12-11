import requests
import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
from collections import defaultdict
import time

# --------------------------------------------------
# 1. Load gene mappings
# --------------------------------------------------

marker_file = "data/processed/M14_cluster6_KEGG_mapping.csv"
background_file = "data/processed/M14_background_KEGG_mapping.csv"

markers = pd.read_csv(marker_file)
background = pd.read_csv(background_file)

valid_status = [
    "unique_match",
    "curated_genbank_match"
]

markers = markers[
    markers["mapping_status"].isin(valid_status)
].copy()

background = background[
    background["mapping_status"].isin(valid_status)
].copy()

markers["kegg_gene_id"] = markers["kegg_gene_id"].astype(str)
background["kegg_gene_id"] = background["kegg_gene_id"].astype(str)

# Remove duplicate KEGG IDs
markers = markers.drop_duplicates(subset="kegg_gene_id")
background = background.drop_duplicates(subset="kegg_gene_id")

# The marker universe must be a subset of the background
background_ids = set(background["kegg_gene_id"])
marker_ids_before = set(markers["kegg_gene_id"])

marker_ids = marker_ids_before.intersection(background_ids)

# Map KEGG IDs back to gene symbols
id_to_symbol = (
    background.drop_duplicates("kegg_gene_id")
    .set_index("kegg_gene_id")["gene_symbol"]
    .to_dict()
)

print("=" * 65)
print("GENE MAPPING SUMMARY")
print("=" * 65)
print("Mapped background genes:", len(background_ids))
print("Mapped marker genes before intersection:", len(marker_ids_before))
print("Mapped marker genes in background:", len(marker_ids))
print("Marker genes excluded from background:",
      len(marker_ids_before - background_ids))

if len(marker_ids) == 0:
    raise ValueError("No mapped marker genes overlap the background.")

# --------------------------------------------------
# 2. Download KEGG pathway-gene relationships
# --------------------------------------------------

print("\nDownloading KEGG pathway-gene relationships...")

url = "https://rest.kegg.jp/link/pathway/bsp"
response = requests.get(url, timeout=60)
response.raise_for_status()

gene_to_pathways = defaultdict(set)
pathway_to_genes = defaultdict(set)

for line in response.text.strip().splitlines():

    parts = line.split("\t")

    if len(parts) != 2:
        continue

    gene_id, pathway_id = parts

    gene_to_pathways[gene_id].add(pathway_id)
    pathway_to_genes[pathway_id].add(gene_id)

print("KEGG pathways retrieved:", len(pathway_to_genes))

# --------------------------------------------------
# 3. Download pathway names
# --------------------------------------------------

print("\nDownloading KEGG pathway names...")

url = "https://rest.kegg.jp/list/pathway/bsp"
response = requests.get(url, timeout=60)
response.raise_for_status()

pathway_names = {}

for line in response.text.strip().splitlines():

    parts = line.split("\t")

    if len(parts) >= 2:
        pathway_names[parts[0]] = parts[1]

# --------------------------------------------------
# 4. Restrict pathways to measured background genes
# --------------------------------------------------

background_pathways = {}

for pathway_id, genes in pathway_to_genes.items():

    measured_genes = genes.intersection(background_ids)

    if len(measured_genes) >= 1:
        background_pathways[pathway_id] = measured_genes

print("Pathways with at least one measured background gene:",
      len(background_pathways))

# --------------------------------------------------
# 5. Hypergeometric enrichment
# --------------------------------------------------

M = len(background_ids)
N = len(marker_ids)

results = []

for pathway_id, pathway_genes in background_pathways.items():

    K = len(pathway_genes)

    overlap = marker_ids.intersection(pathway_genes)
    k = len(overlap)

    # Include pathways with zero or one marker overlap.
    pvalue = hypergeom.sf(k - 1, M, K, N)

    overlap_symbols = sorted(
        id_to_symbol.get(gene_id, gene_id)
        for gene_id in overlap
    )

    results.append({
        "pathway_id": pathway_id,
        "pathway_name": pathway_names.get(
            pathway_id, "Unknown pathway"
        ),
        "overlap_count": k,
        "marker_count": N,
        "pathway_background_count": K,
        "background_count": M,
        "pvalue": pvalue,
        "gene_ratio": k / N,
        "overlap_genes": ";".join(overlap_symbols)
    })

results = pd.DataFrame(results)

# --------------------------------------------------
# 6. Benjamini-Hochberg correction
# Apply to ALL tested pathways
# --------------------------------------------------

results["p_adj_BH"] = multipletests(
    results["pvalue"].values,
    method="fdr_bh"
)[1]

results = results.sort_values(
    ["p_adj_BH", "pvalue", "overlap_count"],
    ascending=[True, True, False]
)

# --------------------------------------------------
# 7. Save complete results
# --------------------------------------------------

output_file = (
    "data/processed/"
    "M14_cluster6_KEGG_enrichment_final.csv"
)

results.to_csv(output_file, index=False)

# --------------------------------------------------
# 8. Save pathways with at least one marker overlap
# --------------------------------------------------

overlap_results = results[
    results["overlap_count"] >= 1
].copy()

overlap_file = (
    "data/processed/"
    "M14_cluster6_KEGG_enrichment_with_overlap.csv"
)

overlap_results.to_csv(overlap_file, index=False)

# --------------------------------------------------
# 9. Print summary
# --------------------------------------------------

print("\n" + "=" * 65)
print("FINAL KEGG ENRICHMENT SUMMARY")
print("=" * 65)

print("Background genes:", M)
print("Marker genes:", N)
print("Pathways tested:", len(results))
print("Pathways with marker overlap:", len(overlap_results))
print(
    "Pathways with adjusted p-value < 0.05:",
    int((results["p_adj_BH"] < 0.05).sum())
)

print("\nTop 20 pathways:")

columns = [
    "pathway_id",
    "pathway_name",
    "overlap_count",
    "pathway_background_count",
    "pvalue",
    "p_adj_BH",
    "overlap_genes"
]

print(
    overlap_results[columns]
    .head(20)
    .to_string(index=False)
)

print("\nSaved files:")
print(output_file)
print(overlap_file)
