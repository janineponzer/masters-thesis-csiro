from pathlib import Path
import pandas as pd

base_dir = Path("/home/mi/ponzej97/master_thesis_pandemic_influenza")

label_dir = base_dir / "results/fasttree/sequence_labels"
result_dir = base_dir / "results/multihost"


all_dfs = []

for segment in range(1, 9):
    file_path = label_dir / f"segment{segment}_sequence_labels_thresh0.9_maj0.7.csv"
    df = pd.read_csv(file_path)
    
    df = df[["accession", "original_host", "strain", "segment", "is_multi_host"]]
    
    all_dfs.append(df)


df_all = pd.concat(all_dfs, ignore_index=True)
print("Shape long format:", df_all.shape)

df_all["is_multi_host"] = df_all["is_multi_host"].astype(bool)

df_all_unique = (
    df_all.groupby(["strain", "segment"], as_index=False)["is_multi_host"]
         .max()
)

df_wide = df_all_unique.pivot(index="strain", columns="segment", values="is_multi_host")
df_wide = df_wide.reindex(columns=range(1, 9), fill_value=False)

# replace missing strain-segment combinations with False
df_wide = df_wide.fillna(False) 

df_wide.columns = [f"segment{int(c)}" for c in df_wide.columns]
df_wide = df_wide.reset_index()

print(df_wide.head())

# only keep entries with min. 1 segment True
segment_cols = [c for c in df_wide.columns if c.startswith("segment")]

before = len(df_wide)
df_wide = df_wide[df_wide[segment_cols].any(axis=1)]
after = len(df_wide)

print("Removed rows with all False:", before - after)
print("Remaining rows:", after)

df_wide.to_csv(result_dir / "multi_host_matrix_fasttree.csv", index=False)


rows_with_nan = df_wide.isna().any(axis=1).sum()
print("Rows with at least one NaN:", rows_with_nan)

rows_without_nan = df_wide.notna().all(axis=1).sum()
print("Rows without NaN:", rows_without_nan)

total_rows = len(df_wide)
print("Total rows:", total_rows)

print("Check:", rows_with_nan + rows_without_nan == total_rows)

print("Percent complete:", rows_without_nan / total_rows * 100)
print("Percent incomplete:", rows_with_nan / total_rows * 100)

df_wide["n_missing"] = df_wide.isna().sum(axis=1)
df_wide["n_present"] = df_wide.notna().sum(axis=1)

print(df_wide["n_missing"].value_counts().sort_index())


# ANALYSIS: STRAINS WITH >= THRESHOLD MULTI-HOST = TRUE

df_wide["n_true_segments"] = df_wide[segment_cols].sum(axis=1)

for i in range(1, 9):
    count = (df_wide["n_true_segments"] == i).sum()
    print(f"Strains with {i} segments where multi_host == True: {count}")


# we want to do the same for similarity search results, so I want to know how many sequences per segment are found as multi host to decide,
# which parameter setting is the right to choose for the similarity matrix

print("\nSequences per segment (True/False):")
print(df_all.groupby(["segment", "is_multi_host"]).size().unstack(fill_value=0))

print("\nSequences per segment and host (True/False):")

counts = (
    df_all.groupby(["segment", "original_host", "is_multi_host"])
          .size()
          .unstack(fill_value=0)
          .rename(columns={False: "False", True: "True"})
)

print(counts)
