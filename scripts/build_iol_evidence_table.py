
import gzip
import pandas as pd
import numpy as np
import scanpy as sc
from Bio import SeqIO

# --------------------------------------------------
# 1. Input files
# --------------------------------------------------

expression_file = "data/processed/M14_normalized.h5ad"
cluster_file = "data/processed/M14_UMAP_Leiden.h5ad"
mapping_file = "data/processed/M14_cluster6_KEGG_mapping.csv"
genbank_file = "data/raw/PY79_genomic.gbff.gz"

output_file = (
    "data/processed/M14_cluster6_Iol_integrated_evidence.csv"
)

genes_of_interest = [
    "iolB", "iolC", "iolD", "iolE",
    "iolG", "iolI", "iolJ", "yisS"
]

# --------------------------------------------------
# 2. Curated functional annotations
# --------------------------------------------------

functional_roles = {
    "iolB": "5-deoxy-glucuronate isomerase",
    "iolC": "5-dehydro-2-deoxygluconokinase",
    "iolD": "THcHDO hydrolase",
    "iolE": "Inosose dehydratase",
    "iolG": "Myo-inositol 2-dehydrogenase",
    "iolI": "Inosose isomerase",
    "iolJ": "6-phospho-5-dehydro-2-deoxy-D-gluconate aldolase",
    "yisS": "Scyllo-inositol dehydrogenase (IolX; literature annotation)"
}

known_locus_tags = {
    "iolB": "U712_20105",
    "iolC": "U712_20100",
    "iolD": "U712_20095",
    "iolE": "U712_20090",
    "iolG": "U712_20080",
    "iolI": "U712_20070",
    "iolJ": "U712_20065"
}

# --------------------------------------------------
# 3. Read PY79 GenBank annotation
# --------------------------------------------------

print("Reading PY79 GenBank annotation...")

genbank_annotations = {}

with gzip.open(genbank_file, "rt") as handle:

    for record in SeqIO.parse(handle, "genbank"):

        for feature in record.features:

            if feature.type != "CDS":
                continue

            qualifiers = feature.qualifiers

            gene_names = [
                str(x).lower()
                for x in qualifiers.get("gene", [])
            ]

            products = [
                str(x)
                for x in qualifiers.get("product", [])
            ]

            locus_tags = qualifiers.get("locus_tag", [])

            if not locus_tags:
                continue

            locus = locus_tags[0]

            searchable = " ".join(
                gene_names + [x.lower() for x in products]
            )

            for gene in genes_of_interest:

                aliases = {
                    "yisS": ["yisS", "iolX"],
                    "iolB": ["iolb"],
                    "iolC": ["iolc"],
                    "iolD": ["iold"],
                    "iolE": ["iole"],
                    "iolG": ["iolg"],
                    "iolI": ["ioli"],
                    "iolJ": ["iolj"]
                }

                if any(alias in gene_names for alias in aliases[gene]):
                    genbank_annotations[gene] = {
                        "locus_tag": locus,
                        "product": "; ".join(products)
                    }

                elif gene == "yisS" and (
                    "scyllo-inositol" in searchable
                    or "inositol dehydrogenase" in searchable
                ):
                    # Do not assign by product alone:
                    # retain only exact gene-name/alias matches.
                    pass

# --------------------------------------------------
# 4. Load normalized expression data
# --------------------------------------------------

print("Loading normalized expression matrix...")

expr = sc.read_h5ad(expression_file)

# Remove the suffix from gene identifiers if present
expr.var_names = [
    str(x).replace("_BSUBT", "")
    for x in expr.var_names
]

# --------------------------------------------------
# 5. Load Leiden cluster assignments
# --------------------------------------------------

print("Loading cluster assignments...")

clusters = sc.read_h5ad(cluster_file)

if "leiden" not in clusters.obs.columns:
    raise ValueError("The Leiden column was not found.")

# Match cells by their names
common_cells = expr.obs_names.intersection(
    clusters.obs_names
)

if len(common_cells) == 0:
    raise ValueError("No matching cell IDs were found.")

expr = expr[common_cells, :].copy()
clusters = clusters[common_cells, :].copy()

cluster_labels = clusters.obs["leiden"].astype(str)

is_cluster6 = cluster_labels == "6"

print("Matched cells:", len(common_cells))
print("Cluster 6 cells:", int(is_cluster6.sum()))
print("Other cells:", int((~is_cluster6).sum()))

# --------------------------------------------------
# 6. Load KEGG gene mapping
# --------------------------------------------------

mapping = pd.read_csv(mapping_file)

mapping["gene_symbol"] = (
    mapping["gene_symbol"]
    .astype(str)
    .str.lower()
)

# --------------------------------------------------
# 7. Calculate expression statistics
# --------------------------------------------------

rows = []

for gene in genes_of_interest:

    if gene not in expr.var_names:
        print("Gene not found in expression matrix:", gene)
        continue

    gene_idx = expr.var_names.get_loc(gene)

    values = np.asarray(
        expr.X[:, gene_idx].toarray()
        if hasattr(expr.X, "toarray")
        else expr.X[:, gene_idx]
    ).ravel()

    cluster_values = values[is_cluster6.to_numpy()]
    other_values = values[(~is_cluster6).to_numpy()]

    mean_cluster6 = float(cluster_values.mean())
    mean_other = float(other_values.mean())

    pct_cluster6 = float((cluster_values > 0).mean() * 100)
    pct_other = float((other_values > 0).mean() * 100)

    mapping_row = mapping[
        mapping["gene_symbol"] == gene
    ]

    kegg_id = (
        mapping_row.iloc[0]["kegg_gene_id"]
        if len(mapping_row) else ""
    )

    locus = known_locus_tags.get(gene, "")
    product = ""

    if gene in genbank_annotations:
        locus = genbank_annotations[gene]["locus_tag"]
        product = genbank_annotations[gene]["product"]

    rows.append({
        "gene": gene,
        "locus_tag": locus,
        "kegg_gene_id": kegg_id,
        "functional_role": functional_roles[gene],
        "genbank_product": product,
        "mean_log1p_cluster6": mean_cluster6,
        "mean_log1p_other_cells": mean_other,
        "difference_mean_log1p": mean_cluster6 - mean_other,
        "pct_expressing_cluster6": pct_cluster6,
        "pct_expressing_other_cells": pct_other,
        "n_cluster6": len(cluster_values),
        "n_other_cells": len(other_values)
    })

# --------------------------------------------------
# 8. Save integrated table
# --------------------------------------------------

result = pd.DataFrame(rows)

result = result.sort_values(
    "mean_log1p_cluster6",
    ascending=False
)

result.to_csv(output_file, index=False)

print("\n" + "=" * 70)
print("INTEGRATED IOL GENE EVIDENCE")
print("=" * 70)

print(result.to_string(index=False))

print("\nSaved:")
print(output_file)
