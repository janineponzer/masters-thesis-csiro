from pathlib import Path
import pandas as pd


base_dir = Path("/home/mi/ponzej97/master_thesis_pandemic_influenza")

# host = "avian"
# host = "human"
host = "swine"
segment = 8
protein_name = "NS"
top_n = 40

mapping_file = base_dir / f"results/cba/annotated_rules/annotated_rules_summary/host_{host}_seg{segment}_maxlen3_supp0.3_conf0.8_annotated_rules_summary.csv"
metrics_file = base_dir / f"results/cba/cba_rules/host_{host}_seg{segment}_maxlen3_supp0.3_conf0.8_cba_rules.csv"

output_dir = base_dir / "results/cba/cba_rules_latex_tables"
output_dir.mkdir(parents=True, exist_ok=True)

output_csv = output_dir / f"host_{host}_seg{segment}_top{top_n}_latex_table.csv"


def make_nt_rule(all_items, all_ref_nt_positions):
    items = [x.strip() for x in str(all_items).split(",")]
    nt_positions = [x.strip() for x in str(all_ref_nt_positions).split(",")]

    nt_rule_items = []

    for item, nt_pos in zip(items, nt_positions):
        parts = item.split("_")
        seg = parts[0]
        nt = parts[2]
        nt_rule_items.append(f"{seg}-{nt_pos}={nt}")

    return " and ".join(nt_rule_items)


def make_aa_rule(all_aa_positions, all_aa_changes, protein_name):
    aa_positions = [x.strip() for x in str(all_aa_positions).split(",")]
    aa_changes = [x.strip() for x in str(all_aa_changes).split(",")]

    aa_rule_items = []

    for aa_pos, aa_change in zip(aa_positions, aa_changes):
        rule_aa = aa_change[-1]
        aa_rule_items.append(f"{protein_name}-{aa_pos}={rule_aa}")

    return " and ".join(aa_rule_items)


def escape_latex(text):
    return (
        str(text)
        .replace("\\", "\\textbackslash{}")
        .replace("_", "\\_")
        .replace("%", "\\%")
        .replace("&", "\\&")
        .replace("#", "\\#")
    )


mapping_df = pd.read_csv(mapping_file)
metrics_df = pd.read_csv(metrics_file)

merged = mapping_df.merge(
    metrics_df[["antecedents", "support", "confidence", "lift"]],
    left_on="all_items",
    right_on="antecedents",
    how="left",
)

merged = merged.sort_values("rule_rank").head(top_n).copy()

table_df = pd.DataFrame()
table_df["Rank"] = merged["rule_rank"]
table_df["Host"] = host
table_df["CBA rule-items"] = merged["all_items"]
table_df["Nucleotide rule"] = merged.apply(
    lambda row: make_nt_rule(row["all_items"], row["all_ref_nt_positions"]),
    axis=1,
)
table_df["Amino acid rule"] = merged.apply(
    lambda row: make_aa_rule(row["all_aa_positions"], row["all_aa_changes"], protein_name),
    axis=1,
)
table_df["Support"] = merged["support"].round(3)
table_df["Confidence"] = merged["confidence"].round(3)
table_df["Lift"] = merged["lift"].round(3)

table_df.to_csv(output_csv, index=False)



latex_df = table_df.copy()

for col in ["Host", "CBA rule-items", "Nucleotide rule", "Amino acid rule"]:
    latex_df[col] = latex_df[col].apply(escape_latex)

lines = []

lines.append(r"\begin{table}[H]")
lines.append(r"\centering")
lines.append(r"\resizebox{\textwidth}{!}{%")
lines.append(r"\begin{tabular}{rllllccc}")
lines.append(r"\toprule")
lines.append(
    r"Rank & Host & CBA rule-items & Nucleotide rule & Amino acid rule & Support & Confidence & Lift \\"
)
lines.append(r"\midrule")

for _, row in latex_df.iterrows():
    line = (
        f"{row['Rank']} & "
        f"{row['Host']} & "
        f"{row['CBA rule-items']} & "
        f"{row['Nucleotide rule']} & "
        f"{row['Amino acid rule']} & "
        f"{row['Support']:.3f} & "
        f"{row['Confidence']:.3f} & "
        f"{row['Lift']:.3f} \\\\"
    )
    lines.append(line)

lines.append(r"\bottomrule")
lines.append(r"\end{tabular}%")
lines.append(r"}")
lines.append(
    rf"\caption{{Top {top_n} {host} CBA rules for segment {segment} mapped to nucleotide and amino acid positions.}}"
)
lines.append(
    rf"\label{{tab:cba_rules_{host}_segment{segment}_top{top_n}}}"
)
lines.append(r"\end{table}")

latex_table = "\n".join(lines)

print("Saved CSV:")
print(output_csv)

print("\nLaTeX table:\n")
print(latex_table)