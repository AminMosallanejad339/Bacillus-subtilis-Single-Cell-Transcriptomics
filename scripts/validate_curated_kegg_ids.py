import requests
import pandas as pd
import time

mapping_file = "data/processed/M14_cluster6_KEGG_mapping.csv"

df = pd.read_csv(mapping_file)

curated = df[
    df["mapping_status"] == "curated_genbank_match"
].copy()

results = []

for _, row in curated.iterrows():

    gene = row["gene_symbol"]
    kegg_id = row["kegg_gene_id"]

    url = f"https://rest.kegg.jp/get/{kegg_id}"

    print(f"\nChecking {gene}: {kegg_id}")

    try:
        response = requests.get(url, timeout=30)

        if response.status_code == 200 and response.text.strip():

            text = response.text

            name = ""
            definition = ""
            pathways = []

            for line in text.splitlines():

                if line.startswith("NAME"):
                    name = line.replace("NAME", "", 1).strip()

                elif line.startswith("DEFINITION"):
                    definition = line.replace(
                        "DEFINITION", "", 1
                    ).strip()

                elif line.startswith("PATHWAY"):
                    pathways.append(line.strip())

            status = "valid_kegg_entry"

        else:
            status = "not_found"
            name = ""
            definition = ""
            pathways = []

        results.append({
            "gene_symbol": gene,
            "kegg_gene_id": kegg_id,
            "validation_status": status,
            "kegg_name": name,
            "kegg_definition": definition,
            "pathways": "; ".join(pathways)
        })

        print("Status:", status)
        print("Name:", name)
        print("Definition:", definition)

    except Exception as error:

        print("ERROR:", error)

        results.append({
            "gene_symbol": gene,
            "kegg_gene_id": kegg_id,
            "validation_status": "request_error",
            "kegg_name": "",
            "kegg_definition": "",
            "pathways": ""
        })

    time.sleep(0.5)

out = pd.DataFrame(results)

out.to_csv(
    "data/processed/M14_curated_KEGG_ID_validation.csv",
    index=False
)

print("\n" + "=" * 60)
print("VALIDATION SUMMARY")
print(out["validation_status"].value_counts())
print("\nSaved:")
print("data/processed/M14_curated_KEGG_ID_validation.csv")
