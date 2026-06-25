from pathlib import Path
import re
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib import colormaps


result_dir = Path("results/similarity")
out_dir = result_dir / "heatmaps_unique"
out_dir.mkdir(parents=True, exist_ok=True)

pattern = re.compile(
    r"(avian_vs_human|avian_vs_swine|human_vs_swine)_"
    r"seg(\d+)_"
    r"min([0-9]+(?:\.[0-9]+)?)_"
    r"cov([0-9]+(?:\.[0-9]+)?)"
    r"\.tsv$"
)

hosts = ["avian", "human", "swine"]

columns = ["query", "target", "alnlen", "fident", "qcov", "tcov", "qlen", "qstart", "qend", "tlen", "tstart", "tend", "evalue"]

records = []

for file in result_dir.glob("*.tsv"):

    match = pattern.match(file.name)

    if not match:
        continue

    # print(match.groups() if match else "no match found")

    comparison, segment, min_id, cov = match.groups()
    query_host, target_host = comparison.split("_vs_")

    similarity_tsv = pd.read_csv(file, sep="\t", header=None, names=columns)

    record = {
        "comparison": comparison,
        "segment": int(segment),
        "min_identity": float(min_id),
        "coverage": float(cov),
        "n_hits": len(similarity_tsv),
        **{f"n_unique_{h}_seqs": pd.NA for h in hosts}
    }

    record[f"n_unique_{query_host}_seqs"] = similarity_tsv["query"].nunique()
    record[f"n_unique_{target_host}_seqs"] = similarity_tsv["target"].nunique()

    records.append(record)

summary_df = pd.DataFrame(records)
summary_df = summary_df.sort_values(["comparison", "segment", "min_identity", "coverage"])

print(summary_df)

output_file = result_dir / "similarity_unique_seqs_per_host.csv"
write_header = not output_file.exists()

summary_df.to_csv(output_file, mode="a", header=write_header, index=False)

# summary_df = pd.read_csv(result_dir / "similarity_unique_seqs_per_host.csv")
# summary_df = summary_df.drop_duplicates(
#     subset=["comparison", "segment", "min_identity", "coverage"],
#     keep="last"
# )

comparisons = sorted(summary_df["comparison"].unique())
segments = sorted(summary_df["segment"].unique())

cmap = colormaps["magma"]  # einmal setzen (vor den loops)

# heatmaps (2 panels pro segment): query host vs target host
for comparison in comparisons:
    query_host, target_host = comparison.split("_vs_")
    query_col = f"n_unique_{query_host}_seqs"
    target_col = f"n_unique_{target_host}_seqs"

    for segment in segments:
        subset = summary_df[
            (summary_df["comparison"] == comparison) & (summary_df["segment"] == segment)
        ]
        if subset.empty:
            continue

        # robust gegen Duplikate (z.B. durch append)
        query_mat = subset.pivot_table(
            index="min_identity", columns="coverage", values=query_col, aggfunc="max"
        ).fillna(0).astype(int).sort_index().sort_index(axis=1)

        target_mat = subset.pivot_table(
            index="min_identity", columns="coverage", values=target_col, aggfunc="max"
        ).reindex(index=query_mat.index, columns=query_mat.columns).fillna(0).astype(int)

        # gemeinsame Farbskala (damit links/rechts vergleichbar)
        vmin = int(min(query_mat.min().min(), target_mat.min().min()))
        vmax = int(max(query_mat.max().max(), target_mat.max().max()))

        fig, axes = plt.subplots(1, 2, figsize=(14, 6), sharey=True)

        sns.heatmap(
            query_mat, annot=True, fmt="d", cmap=cmap, vmin=vmin, vmax=vmax,
            ax=axes[0], cbar=True
        )
        axes[0].set_title(f"unique {query_host} seqs")
        axes[0].set_ylabel("min identity")
        axes[0].set_xlabel("coverage")

        sns.heatmap(
            target_mat, annot=True, fmt="d", cmap=cmap, vmin=vmin, vmax=vmax,
            ax=axes[1], cbar=True
        )
        axes[1].set_title(f"unique {target_host} seqs")
        axes[1].set_ylabel("")  # shared
        axes[1].set_xlabel("coverage")

        fig.suptitle(f"{comparison}, segment {segment}", y=1.02)
        fig.tight_layout()

        out_path = out_dir / f"heatmap_unique_{comparison}_seg{segment}.png"
        plt.savefig(out_path, bbox_inches="tight", dpi=300)
        plt.close()