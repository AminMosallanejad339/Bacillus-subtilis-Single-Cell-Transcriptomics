import re
import requests
import pandas as pd

input_file = (
    "data/processed/"
    "M14_cluster6_KEGG_enrichment_final.csv"
)

output_file = (
    "data/processed/"
    "M14_cluster6_KEGG_enrichment_final_named.csv"
)

df = pd.read_csv(input_file)

def download_pathway_names(url):
    response = requests.get(url, timeout=60)
    response.raise_for_status()

    names = {}

    for line in response.text.strip().splitlines():
        parts = line.split("\t")

        if len(parts) < 2:
            continue

        pathway_id = parts[0].strip()
        pathway_name = parts[1].strip()

        # Extract the five-digit pathway number
        match = re.search(r"(\d{5})$", pathway_id)

        if match:
            number = match.group(1)
            names[number] = pathway_name

    return names


print("Downloading organism-specific pathway names...")
organism_names = download_pathway_names(
    "https://rest.kegg.jp/list/pathway/bsp"
)

print("Downloading reference pathway names...")
reference_names = download_pathway_names(
    "https://rest.kegg.jp/list/pathway"
)

# Prefer organism-specific names, then reference names
pathway_names = reference_names.copy()
pathway_names.update(organism_names)

resolved_names = []
name_sources = []

for pathway_id in df["pathway_id"]:

    match = re.search(r"(\d{5})$", str(pathway_id))

    if not match:
        resolved_names.append("Invalid pathway ID")
        name_sources.append("unresolved")
        continue

    number = match.group(1)

    if number in organism_names:
        resolved_names.append(organism_names[number])
        name_sources.append("organism_specific")

    elif number in reference_names:
        resolved_names.append(reference_names[number])
        name_sources.append("reference_map")

    else:
        resolved_names.append("Name not found")
        name_sources.append("unresolved")

df["pathway_name"] = resolved_names
df["name_source"] = name_sources

df.to_csv(output_file, index=False)

print("\nPathway name validation:")
print(
    df[
        [
            "pathway_id",
            "pathway_name",
            "name_source",
            "overlap_count",
            "pvalue",
            "p_adj_BH",
            "overlap_genes"
        ]
    ]
    .sort_values("p_adj_BH")
    .head(25)
    .to_string(index=False)
)

print("\nName resolution summary:")
print(df["name_source"].value_counts())

print("\nUnresolved pathways:")
print(
    df.loc[
        df["name_source"] == "unresolved",
        "pathway_id"
    ].tolist()
)

print("\nSaved:", output_file)
