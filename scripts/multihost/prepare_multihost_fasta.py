from pathlib import Path
import pandas as pd
from Bio import SeqIO


base_dir = Path("/home/mi/ponzej97/master_thesis_pandemic_influenza")

matrix_dir = base_dir / "results/multihost"
nsa_path = matrix_dir / "multi_host_matrix_fasttree.csv"
sim_path = matrix_dir / "multi_host_matrix_similarity_min0.9_cov0.9.csv"

label_dir = base_dir / "results/fasttree/sequence_labels"
fasta_dir = base_dir / "data/fasta/clean"

output_fasta_dir = matrix_dir / "multihost_fasta"
output_label_dir = matrix_dir / "multihost_labels"

output_fasta_dir.mkdir(parents=True, exist_ok=True)
output_label_dir.mkdir(parents=True, exist_ok=True)

segments = [f"segment{i}" for i in range(1, 9)]
hosts = ["avian", "human", "swine"]

dtype_dict = {"strain": "string", **{seg: "bool" for seg in segments}}

df_nsa = pd.read_csv(nsa_path, dtype=dtype_dict)
df_sim = pd.read_csv(sim_path, dtype=dtype_dict)

print("How many multi-host strains do we find through NSA in comparison to the MMSeqs2 similarity search?")

nsa_strains = set(df_nsa["strain"])
sim_strains = set(df_sim["strain"])

overlap = nsa_strains & sim_strains
only_nsa = nsa_strains - sim_strains
only_sim = sim_strains - nsa_strains

print("NSA strains:", len(nsa_strains))
print("Similarity strains:", len(sim_strains))
print("Overlap:", len(overlap))
print("NSA not in Similarity:", len(only_nsa))
print("Similarity not in NSA:", len(only_sim))

# combine segment-wise booleans for strains present in both
nsa_idx = df_nsa.set_index("strain")[segments]
sim_idx = df_sim.set_index("strain")[segments]

common = nsa_idx.index.intersection(sim_idx.index)
df_result = (nsa_idx.loc[common] & sim_idx.loc[common]).reset_index()

# check: how many strains with x multi-host segments after applying both methods?
counts_nsa = df_nsa[segments].sum(axis=1).value_counts().sort_index()
counts_sim = df_sim[segments].sum(axis=1).value_counts().sort_index()
counts_result = df_result[segments].sum(axis=1).value_counts().sort_index()

df_compare = pd.DataFrame(
    {"NSA": counts_nsa, "Similarity": counts_sim, "Both": counts_result}
).fillna(0).astype(int)

df_compare = df_compare.reindex(range(1, 9), fill_value=0)
df_compare.index.name = "segment_count"

print("\nStrains with x multi-host segments:")
print(df_compare)

multi_host_segment_count = df_result[segments].sum(axis=1)

# choose final strain-level rule here
multi_host_condition = (multi_host_segment_count == 8)
# multi_host_condition = ((multi_host_segment_count >= 4) | (df_result["segment4"]) | (df_result["segment6"]))

df_multi_host_strains = df_result.loc[multi_host_condition, ["strain"]].copy()

print("\nFinal multi-host strains:")
print(df_multi_host_strains.head())
print("Number of multi-host strains:", len(df_multi_host_strains))


def load_fasta_to_dict(fasta_path: Path) -> dict:
    seq_dict = {}
    for record in SeqIO.parse(fasta_path, "fasta"):
        seq_dict[record.id] = record
    return seq_dict


for segment in range(1, 9):
    print(f"Preparing files for segment {segment} ...")

    label_path = label_dir / f"segment{segment}_sequence_labels_thresh0.9_maj0.7.csv"
    df_sequence_labels = pd.read_csv(label_path)

    df_multi_host_labels = df_sequence_labels[
        (df_sequence_labels["strain"].isin(df_multi_host_strains["strain"]))
        & (df_sequence_labels["is_multi_host"])
    ].copy()

    print(f"Rows in full label table: {len(df_sequence_labels)}")
    print(f"Rows after filtering to selected multi-host strains: {len(df_multi_host_labels)}")

    # keep only the columns we need downstream
    required_cols = ["sequence_id", "original_host", "strain", "avian", "human", "swine"]
    missing_cols = [c for c in required_cols if c not in df_multi_host_labels.columns]
    if missing_cols:
        raise ValueError(f"Missing required columns in {label_path}: {missing_cols}")

    df_multi_host_labels = df_multi_host_labels[required_cols].copy()

    # load source fasta files once per original host for this segment
    fasta_lookup = {}
    for file_host in ["avian", "human", "swine"]:
        fasta_path = fasta_dir / f"{file_host}_segment{segment}_clean.fasta"
        if not fasta_path.exists():
            raise FileNotFoundError(f"Missing fasta file: {fasta_path}")
        fasta_lookup[file_host] = load_fasta_to_dict(fasta_path)

    for host in hosts:
        print(f"\nPreparing class '{host}' for segment {segment}")

        df_host_labels = df_multi_host_labels[["sequence_id", "original_host", "strain", host]].copy()
        df_host_labels = df_host_labels.rename(columns={host: "class_label"})

        print("Class distribution:")
        print(df_host_labels["class_label"].value_counts(dropna=False))

        multihost_fasta = output_fasta_dir / f"fasta_multihost_class_{host}_segment{segment}.fasta"
        label_out = output_label_dir / f"labels_multihost_class_{host}_segment{segment}.csv"

        fasta_records = []
        missing_ids = []

        for _, row in df_host_labels.iterrows():
            seq_id = row["sequence_id"]
            file_host = row["original_host"]

            if file_host not in fasta_lookup:
                missing_ids.append(seq_id)
                continue

            record = fasta_lookup[file_host].get(seq_id)
            if record is None:
                missing_ids.append(seq_id)
                continue

            fasta_records.append(record)

        SeqIO.write(fasta_records, multihost_fasta, "fasta")
        df_host_labels.to_csv(label_out, index=False)

        print(f"Saved fasta:  {multihost_fasta}")
        print(f"Saved labels: {label_out}")
        print(f"Sequences written: {len(fasta_records)}")

        if missing_ids:
            print(f"Warning: {len(missing_ids)} sequence IDs not found in source fastas")
            print("First missing IDs:", missing_ids[:10])

print("\nDone. FASTA files and label tables are ready.")
print("Next step: run create_multi_host_msa.sh")