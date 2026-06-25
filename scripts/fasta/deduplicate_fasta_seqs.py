from pathlib import Path
from Bio import SeqIO
import hashlib
import pandas as pd

base_dir = Path("data")
clean_fasta_dir = base_dir / "fasta/clean"
dedup_fasta_dir = base_dir / "fasta/dedup"
dedup_fasta_dir.mkdir(parents=True, exist_ok=True)

hosts = ["avian", "human", "swine"]

def seq_key(seq: str) -> str:
    s = str(seq).upper()    # only upper case letters in sequences
    s = "".join(s.split())  # remove whitespaces and linebreaks
    return hashlib.sha1(s.encode("utf-8")).hexdigest()

summary_rows = []
mapping_rows = []

for host in hosts:
    for segment in range(1, 9):
        clean_fasta = clean_fasta_dir / f"{host}_segment{segment}_clean.fasta"
        dedup_fasta = dedup_fasta_dir / f"{host}_segment{segment}_dedup.fasta"
        map_path = dedup_fasta_dir / f"{host}_segment{segment}_dedup_map.csv"

        if not clean_fasta.exists():
            print(f"skip (missing): {clean_fasta}")
            continue

        seen_hashes = {}
        total = 0
        kept = 0
        duplicates_removed = 0

        with dedup_fasta.open("w") as out_handle:
            for rec in SeqIO.parse(str(clean_fasta), "fasta"):
                total += 1
                h = seq_key(rec.seq)

                if h not in seen_hashes:
                    seen_hashes[h] = rec.id
                    kept += 1
                    SeqIO.write(rec, out_handle, "fasta")

                    mapping_rows.append({
                        "host": host,
                        "segment": segment,
                        "accession": rec.id,
                        "kept_id": rec.id,
                        "sequence_hash": h,
                        "is_duplicate": False
                    })
                else:
                    duplicates_removed += 1
                    mapping_rows.append({
                        "host": host,
                        "segment": segment,
                        "accession": rec.id,
                        "kept_id": seen_hashes[h],
                        "sequence_hash": h,
                        "is_duplicate": True
                    })

        summary_rows.append({
            "host": host,
            "segment": segment,
            "total": total,
            "kept": kept,
            "duplicates_removed": duplicates_removed,
            "duplicate_fraction": duplicates_removed / total if total > 0 else 0
        })

        print(
            f"{host} seg{segment}: total={total} kept={kept} "
            f"duplicates_removed={duplicates_removed} -> {dedup_fasta}"
        )

        # segment-spezifisches Mapping separat speichern
        df_map_segment = pd.DataFrame(
            [row for row in mapping_rows if row["host"] == host and row["segment"] == segment]
        )
        df_map_segment.to_csv(map_path, index=False)

# Gesamttabellen speichern
df_summary = pd.DataFrame(summary_rows)
df_summary["duplicate_percent"] = (df_summary["duplicate_fraction"] * 100).round(1)
df_summary = df_summary.sort_values(["host", "segment"]).reset_index(drop=True)

df_mapping = pd.DataFrame(mapping_rows)
df_mapping = df_mapping.sort_values(["host", "segment", "accession"]).reset_index(drop=True)

df_summary.to_csv(dedup_fasta_dir / "dedup_summary.csv", index=False)
df_mapping.to_csv(dedup_fasta_dir / "dedup_mapping_all.csv", index=False)

print("\nDedup summary:")
print(df_summary)

print("\nMapping preview:")
print(df_mapping.head())