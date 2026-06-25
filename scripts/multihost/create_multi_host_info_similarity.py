from pathlib import Path
import pandas as pd
import re

# to-do: overview: how many sequences multi host true / false per segment/host

base_dir = Path("/home/mi/ponzej97/master_thesis_pandemic_influenza")

min_id = 0.9
cov = 0.9

similarity_dir = base_dir / f"results/similarity/similarity_min{min_id}_cov{cov}"
meta_dir = base_dir / "data/metadata"
result_dir = base_dir / "results/multihost"

# load meta file
meta_df = pd.read_csv(meta_dir / "ainfluenza_metadata_clean.csv")
accession_to_strain = dict(zip(meta_df["accession"], meta_df["strain"]))

# accession -> strain mapping
accession_to_strain = dict(zip(meta_df["accession"], meta_df["strain"]))

all_results = []

for file in similarity_dir.glob(f"*_seg*_min{min_id}_cov{cov}.tsv"):

    name = file.name
    m = re.match(r"(avian|human|swine)_vs_(avian|human|swine)_seg(\d+)", name)
    if m is None:
        print(f"skipped unexpected filename: {name}")
        continue

    host1, host2, segment = m.groups()
    segment = int(segment)

    df = pd.read_csv(file, sep="\t")
    print(f"{name}: shape {df.shape}")

    query_col = df.columns[0]
    target_col = df.columns[1]

    # query side: host1 sequences matched against host2
    counts_query = df.groupby(query_col).size().reset_index(name="matches")
    counts_query["segment"] = segment
    counts_query["original_host"] = host1
    counts_query["matched_host"] = host2
    counts_query = counts_query.rename(columns={query_col: "sequence_id"})
    all_results.append(counts_query)

    # target side: host2 sequences matched against host1
    counts_target = df.groupby(target_col).size().reset_index(name="matches")
    counts_target["segment"] = segment
    counts_target["original_host"] = host2
    counts_target["matched_host"] = host1
    counts_target = counts_target.rename(columns={target_col: "sequence_id"})
    all_results.append(counts_target)

print("Concatenating ...")
df_matches = pd.concat(all_results, ignore_index=True)
print("df_matches shape:", df_matches.shape)

# accession aus sequence_id extrahieren
df_matches["accession"] = df_matches["sequence_id"].str.split(r"\|").str[0]
# strain mappen
df_matches["strain"] = df_matches["accession"].map(accession_to_strain)

# pro Sequenz + Segment + original_host zusammenfassen
df_summary = (
    df_matches
    .pivot_table(
        index=["sequence_id", "accession", "original_host", "segment", "strain"],
        columns="matched_host",
        values="matches",
        aggfunc="sum",
        fill_value=0
    )
    .reset_index()
)

# sicherstellen, dass alle drei Hostspalten existieren
for host in ["avian", "human", "swine"]:
    if host not in df_summary.columns:
        df_summary[host] = 0

# counts -> bool
df_summary["avian"] = df_summary["avian"] > 0
df_summary["human"] = df_summary["human"] > 0
df_summary["swine"] = df_summary["swine"] > 0

# is_multi_host: mindestens ein anderer Host hat Match
df_summary["is_multi_host"] = df_summary[["avian", "human", "swine"]].any(axis=1)

# Spaltenreihenfolge wie bei NSA-Dateien
df_summary = df_summary[
    ["sequence_id", "accession", "original_host", "segment",
     "is_multi_host", "avian", "human", "swine", "strain"]
]


def remove_version(accession):
    return str(accession).split(".")[0]

# make sure accessions in similarity results are version-free
df_summary["accession"] = df_summary["accession"].apply(remove_version)
df_summary["sequence_id"] = (
    df_summary["accession"]
    + "|"
    + df_summary["original_host"]
    + "|segment"
    + df_summary["segment"].astype(str)
)

# # add back duplicate sequences that were removed before similarity search
# dup_mapping = []

# for segment in range(1, 9):
#     for host in ["avian", "human", "swine"]:
#         mapping_path = base_dir / f"data/fasta/dedup/{host}_segment{segment}_dedup_map.csv"
#         mapping_df = pd.read_csv(mapping_path)

#         mapping_df = mapping_df[mapping_df["is_duplicate"] == True].copy()
#         mapping_df["segment"] = segment
#         dup_mapping.append(mapping_df)

# dup_mapping_df = pd.concat(dup_mapping, ignore_index=True)

# # normalize accessions for matching and output
# dup_mapping_df["accession"] = dup_mapping_df["accession"].apply(remove_version)
# dup_mapping_df["kept_id"] = dup_mapping_df["kept_id"].apply(remove_version)

# # lookup table from existing similarity labels
# label_lookup = df_summary.rename(columns={"accession": "kept_id"}).copy()

# # important: match by kept_id AND segment, so segment 1 duplicates only get segment 1 labels
# dup_labeled = dup_mapping_df.merge(
#     label_lookup[
#         ["kept_id", "segment", "is_multi_host", "avian", "human", "swine", "strain"]
#     ],
#     on=["kept_id", "segment"],
#     how="left"
# )

# dup_labeled = dup_labeled.rename(columns={"host": "original_host"})

# dup_labeled["sequence_id"] = (
#     dup_labeled["accession"]
#     + "|"
#     + dup_labeled["original_host"]
#     + "|segment"
#     + dup_labeled["segment"].astype(str)
# )

# dup_labeled = dup_labeled[
#     [
#         "sequence_id",
#         "accession",
#         "original_host",
#         "segment",
#         "is_multi_host",
#         "avian",
#         "human",
#         "swine",
#         "strain",
#     ]
# ].copy()

# print("Duplicate rows without matched label:", dup_labeled["is_multi_host"].isna().sum())

# # append duplicates to similarity results
# df_summary = pd.concat([df_summary, dup_labeled], ignore_index=True)

# print("Rows after adding duplicates:", len(df_summary))
# print(df_summary["is_multi_host"].value_counts(dropna=False))

# missing = dup_labeled[dup_labeled["is_multi_host"].isna()].copy()
# print(missing[["accession", "original_host", "segment"]].head(20).to_string(index=False))

print(df_summary.head())

# pro Segment abspeichern
for segment in range(1, 9):
    df_seg = df_summary[df_summary["segment"] == segment].copy()

    out_dir = similarity_dir / "sequence_labels"
    out_dir.mkdir(parents=True, exist_ok=True)
    output_path = out_dir / f"segment{segment}_sequence_labels_similarity_min0.9_cov0.9.csv"
    df_seg.to_csv(output_path, index=False)

    print(f"Saved segment {segment}: {output_path} ({df_seg.shape[0]} rows)")
    

# --------------------------------------------------
# create strain-level wide table like NSA output
# --------------------------------------------------

df_summary["is_multi_host"] = df_summary["is_multi_host"].astype(bool)

# pro strain und segment aggregieren
df_strain_seg = (
    df_summary
    .groupby(["strain", "segment"], as_index=False)["is_multi_host"]
    .max()
)

# wide format
df_wide = df_strain_seg.pivot(
    index="strain",
    columns="segment",
    values="is_multi_host"
)

df_wide.columns = [f"segment{int(col)}" for col in df_wide.columns]
df_wide = df_wide.reset_index()

# fehlende Segmente = kein Similarity-Hit → False
df_wide = df_wide.fillna(False)

print("\nStrain-level wide table:")
print(df_wide.head())
print(df_wide.shape)

# speichern
output_path_wide = result_dir / "multi_host_matrix_similarity_min0.9_cov0.9.csv"
df_wide.to_csv(output_path_wide, index=False)

print("Saved strain matrix to:", output_path_wide)
