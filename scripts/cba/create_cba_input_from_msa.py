from pathlib import Path
import pandas as pd
from Bio import SeqIO


base_dir = Path("/home/mi/ponzej97/master_thesis_pandemic_influenza")

multihost_dir = base_dir / "results/multihost"
msa_dir = multihost_dir / "multihost_msa"
label_dir = multihost_dir / "multihost_labels"
cba_dir = base_dir / "results/cba/cba_input"

cba_dir.mkdir(parents=True, exist_ok=True)

hosts = ["avian", "human", "swine"]


for segment in range(1, 9):
    for host in hosts:
        print(f"Creating CBA input for host={host}, segment={segment}")

        msa_file = msa_dir / f"msa_multihost_class_{host}_segment{segment}.aln"
        label_file = label_dir / f"labels_multihost_class_{host}_segment{segment}.csv"

        if not msa_file.exists():
            raise FileNotFoundError(f"MSA file not found: {msa_file}")

        if not label_file.exists():
            raise FileNotFoundError(f"Label file not found: {label_file}")

        records = list(SeqIO.parse(msa_file, "fasta"))
        if not records:
            raise ValueError(f"No records found in MSA file: {msa_file}")

        df_labels = pd.read_csv(label_file)

        required_cols = ["sequence_id", "class_label"]
        missing_cols = [c for c in required_cols if c not in df_labels.columns]
        if missing_cols:
            raise ValueError(f"Missing required columns in {label_file}: {missing_cols}")

        label_map = dict(zip(df_labels["sequence_id"], df_labels["class_label"]))

        print("Number of records in MSA:", len(records))
        print("First record id:", records[0].id)
        print("Alignment length:", len(records[0].seq))

        rows = []
        missing_labels = []

        for record in records:
            seq_id = record.id
            seq = str(record.seq).upper()

            if seq_id not in label_map:
                missing_labels.append(seq_id)
                continue

            row = {f"seg{segment}_{pos + 1}": base for pos, base in enumerate(seq)}
            row[host] = label_map[seq_id]
            row["sequence_id"] = seq_id

            rows.append(row)

        if missing_labels:
            print(f"Warning: {len(missing_labels)} MSA IDs had no matching label")
            print("First missing IDs:", missing_labels[:10])

        df_cba = pd.DataFrame(rows)

        print(df_cba.head())
        print(df_cba.shape)

        if host in df_cba.columns:
            print(df_cba[host].value_counts(dropna=False))

        cba_path = cba_dir / f"cba_input_class_{host}_segment{segment}.csv"
        df_cba.to_csv(cba_path, index=False)

        print(f"Saved: {cba_path}")

print("\nDone. All CBA input files created.")