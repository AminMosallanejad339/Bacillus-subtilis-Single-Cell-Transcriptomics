import gzip
import re
import pandas as pd
from Bio import SeqIO

input_file = "data/raw/PY79_genomic.gbff.gz"
output_file = "data/processed/PY79_Iol_Aco_annotation.csv"

# ژن‌هایی که می‌خواهیم بررسی کنیم
target_genes = {
    "iolA", "iolB", "iolC", "iolD", "iolE",
    "iolF", "iolG", "iolH", "iolI", "iolJ",
    "iolR", "iolS", "iolT", "mmsA",
    "acoA", "acoB", "acoC", "acoL"
}

records = []

print("Reading PY79 GenBank annotation...")

with gzip.open(input_file, "rt") as handle:
    for record in SeqIO.parse(handle, "genbank"):

        print("Genome record:", record.id)
        print("Genome length:", len(record.seq))

        for feature in record.features:

            if feature.type not in ["CDS", "gene"]:
                continue

            q = feature.qualifiers

            gene = q.get("gene", [""])[0]
            locus_tag = q.get("locus_tag", [""])[0]
            product = q.get("product", [""])[0]
            old_locus_tag = ";".join(q.get("old_locus_tag", []))
            protein_id = q.get("protein_id", [""])[0]
            note = ";".join(q.get("note", []))

            searchable = " ".join([
                gene, locus_tag, product,
                old_locus_tag, protein_id, note
            ])

            # انتخاب ژن‌های هدف یا annotationهای مرتبط
            is_target = gene in target_genes

            is_related = re.search(
                r"myo.?inositol|inositol|iol[ABCDEFGH IJRST]|"
                r"acetoin|acetolactate|mmsA|aco[ABCL]",
                searchable,
                flags=re.IGNORECASE
            )

            if is_target or is_related:

                records.append({
                    "feature_type": feature.type,
                    "gene": gene,
                    "locus_tag": locus_tag,
                    "old_locus_tag": old_locus_tag,
                    "product": product,
                    "protein_id": protein_id,
                    "start": int(feature.location.start) + 1,
                    "end": int(feature.location.end),
                    "strand": feature.location.strand,
                    "note": note
                })

df = pd.DataFrame(records)

if df.empty:
    print("No matching annotations found.")
else:
    df = df.drop_duplicates()

    df.to_csv(output_file, index=False)

    print("\nAnnotation search completed.")
    print("Number of matching features:", len(df))
    print("Saved:", output_file)

    print("\n=== MATCHING PY79 GENES ===")
    print(
        df[
            [
                "feature_type",
                "gene",
                "locus_tag",
                "product",
                "old_locus_tag"
            ]
        ].to_string(index=False)
    )

    print("\n=== ALL FEATURES CONTAINING IOL / INOSITOL ===")
    mask = (
        df["gene"].str.contains("iol", case=False, na=False)
        | df["product"].str.contains(
            "inositol|iol", case=False, na=False
        )
    )

    print(
        df.loc[
            mask,
            ["gene", "locus_tag", "product"]
        ].to_string(index=False)
    )
