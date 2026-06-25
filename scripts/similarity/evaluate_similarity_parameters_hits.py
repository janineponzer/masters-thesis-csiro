from pathlib import Path
import re
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# result_dir = Path("results/similarity/samples")
result_dir = Path("results/similarity")

out_dir = result_dir / "heatmaps_hits"
out_dir.mkdir(parents=True, exist_ok=True)

records = []

pattern = re.compile(
    r"(avian_vs_human|avian_vs_swine|human_vs_swine)_"
    r"seg(\d+)_"
    r"min([0-9]+(?:\.[0-9]+)?)_"
    r"cov([0-9]+(?:\.[0-9]+)?)"
    r"\.tsv$"
)

for file in result_dir.glob("*.tsv"):
    match = pattern.match(file.name)
    if not match:
        continue

    comparison, segment, min_id, cov = match.groups()

    with file.open("r") as f:
        n_hits = sum(1 for _ in f)

    records.append({
        "comparison": comparison,
        "segment": int(segment),
        "min_identity": float(min_id),
        "coverage": float(cov),
        "n_hits": n_hits
    })

summary_df = pd.DataFrame(records)

if summary_df.empty:
    raise RuntimeError(f"No matching TSV files found in {result_dir}. Check filenames / regex.")

summary_df = summary_df.sort_values(["comparison", "segment", "min_identity", "coverage"])

output_file = result_dir / "similarity_hits_summary.csv"
write_header = not output_file.exists()

summary_df.to_csv(output_file, mode="a", header=write_header, index=False)
print(summary_df)

comparisons = sorted(summary_df["comparison"].unique())
segments = sorted(summary_df["segment"].unique())

for comparison in comparisons:
    for segment in segments:
        subset = summary_df[
            (summary_df["comparison"] == comparison) & (summary_df["segment"] == segment)
        ]
        if subset.empty:
            continue

        heatmap_data = subset.pivot(index="min_identity", columns="coverage", values="n_hits")
        heatmap_data = heatmap_data.fillna(0).astype(int)
        heatmap_data = heatmap_data.sort_index().sort_index(axis=1)

        plt.figure(figsize=(8, 6))
        sns.heatmap(heatmap_data, annot=True, fmt="d", cmap="magma")
        plt.title(f"Hit counts: {comparison}, segment {segment}")
        plt.ylabel("min identity")
        plt.xlabel("coverage")

        out_path = out_dir / f"heatmap_{comparison}_seg{segment}.png"
        plt.savefig(out_path, bbox_inches="tight", dpi=300)
        plt.close()
