import pandas as pd

files = [
    "data/processed/M14_cluster6_KEGG_mapping.csv",
    "data/processed/M14_background_KEGG_mapping.csv"
]

# Curated mapping based on PY79 GenBank annotation
# and established B. subtilis iol gene functions.
iol_mapping = {
    "iola": ("U712_20110", "Methylmalonate semialdehyde dehydrogenase"),
    "iolb": ("U712_20105", "5-deoxy-glucuronate isomerase"),
    "iolc": ("U712_20100", "5-dehydro-2-deoxygluconokinase"),
    "iold": ("U712_20095", "Trihydroxycyclohexane-dione hydrolase"),
    "iole": ("U712_20090", "Inosose dehydratase"),
    "iolf": ("U712_20085", "Minor myo-inositol transporter"),
    "iolg": ("U712_20080", "Inositol 2-dehydrogenase"),
    "iolh": ("U712_20075", "Protein IolH"),
    "ioli": ("U712_20070", "Inosose isomerase"),
    "iolj": ("U712_20065", "6-phospho-5-dehydro-2-deoxy-D-gluconate aldolase"),
    "iolr": ("U712_20115", "HTH-type transcriptional regulator IolR"),
    "iols": ("U712_20120", "Protein IolS"),
    "iolt": ("U712_03130", "Major myo-inositol transporter"),
}

for file in files:
    df = pd.read_csv(file)

    updated = []

    for idx, row in df.iterrows():
        gene = str(row["gene_symbol"]).strip().lower()

        if gene in iol_mapping:
            locus, definition = iol_mapping[gene]

            df.at[idx, "kegg_gene_id"] = f"bsp:{locus}"
            df.at[idx, "mapping_status"] = "curated_genbank_match"
            df.at[idx, "kegg_definition"] = definition

            updated.append(gene)

    df.to_csv(file, index=False)

    print("\nFile:", file)
    print("Curated Iol mappings found:", len(updated))
    print("Genes:", ", ".join(updated))
    print("Saved.")
