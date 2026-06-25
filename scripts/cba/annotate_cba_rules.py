from pathlib import Path
import pandas as pd

from Bio import SeqIO
from Bio.Seq import Seq


# ==================================================
# CONFIG
# ==================================================

base_dir = Path("/home/mi/ponzej97/master_thesis_pandemic_influenza")

cba_dir = base_dir / "results/cba"
rules_dir = cba_dir / "association_rules"
cba_input_dir = cba_dir / "cba_input"

msa_dir = base_dir / "results/multihost/multihost_msa"

output_dir = cba_dir / "annotated_rules"
output_item_dir = output_dir / "annotated_rule_items"
output_rule_dir = output_dir / "annotated_rules_summary"

output_item_dir.mkdir(parents=True, exist_ok=True)
output_rule_dir.mkdir(parents=True, exist_ok=True)

hosts = ["avian", "human", "swine"]
segments = range(1, 9)

# Must match generate_cba_rules.py / evaluate_cba_classifier.py
default_max_length = 3
default_min_support = 0.30
default_min_confidence = 0.80

# Annotate only the first N ranked rules.
# Set to None if you want to annotate all rules.
max_rules_to_annotate = 200

valid_nts = set("ACGT")


# ==================================================
# PARAMETER / FILE NAME HELPERS
# ==================================================

def get_rule_mining_params(host, segment):
    max_length = default_max_length
    min_support = default_min_support
    min_confidence = default_min_confidence

    if segment in [4, 6]:
        max_length = 2
        min_support = 0.20
        min_confidence = 0.80

    return max_length, min_support, min_confidence


def make_name_info(host, segment, max_length, min_support, min_confidence):
    return (
        f"host_{host}_seg{segment}"
        f"_maxlen{max_length}"
        f"_supp{min_support}"
        f"_conf{min_confidence}"
    )


def string_to_items(value):
    if pd.isna(value) or value == "":
        return []

    return str(value).split(",")


def parse_rule_item(item):
    """
    Example:
        seg1_2077_G

    Returns:
        position_col = seg1_2077
        msa_pos = 2077
        rule_nt = G
    """
    parts = item.split("_")

    if len(parts) < 3:
        raise ValueError(f"Unexpected item format: {item}")

    seg_label = parts[0]
    msa_pos = int(parts[1])
    rule_nt = parts[2]

    position_col = f"{seg_label}_{msa_pos}"

    return position_col, msa_pos, rule_nt


# ==================================================
# LOAD INPUTS
# ==================================================

def load_rules(host, segment):
    max_length, min_support, min_confidence = get_rule_mining_params(host, segment)

    name_info = make_name_info(
        host=host,
        segment=segment,
        max_length=max_length,
        min_support=min_support,
        min_confidence=min_confidence,
    )

    rules_path = rules_dir / f"{name_info}_association_rules.csv"

    if not rules_path.exists():
        raise FileNotFoundError(f"Missing rules file: {rules_path}")

    rules = pd.read_csv(rules_path)

    if max_rules_to_annotate is not None:
        rules = rules.head(max_rules_to_annotate).copy()

    rules = rules.reset_index(drop=True)
    rules["rule_rank"] = rules.index + 1
    rules["antecedent_items"] = rules["antecedents"].apply(string_to_items)

    return rules, name_info


def load_cba_input(host, segment):
    cba_input_path = cba_input_dir / f"cba_input_class_{host}_segment{segment}.csv"

    if not cba_input_path.exists():
        raise FileNotFoundError(f"Missing CBA input file: {cba_input_path}")

    return pd.read_csv(cba_input_path)


def load_reference_sequence(host, segment):
    """
    Load one reference sequence from the MSA used for the CBA input.

    Important:
    The first sequence is used as the coordinate reference.
    This is enough for internal consistency, but for comparison with literature
    you should later use a defined subtype/protein reference.
    """
    msa_path = msa_dir / f"msa_multihost_class_{host}_segment{segment}.aln"

    if not msa_path.exists():
        raise FileNotFoundError(f"Missing MSA file: {msa_path}")

    records = list(SeqIO.parse(msa_path, "fasta"))

    if len(records) == 0:
        raise ValueError(f"No records found in MSA: {msa_path}")

    ref_record = records[0]
    ref_id = ref_record.id
    ref_seq = str(ref_record.seq).upper()

    return ref_id, ref_seq, msa_path


# ==================================================
# MSA -> REFERENCE NT -> AA MAPPING
# ==================================================

def build_reference_mapping(ref_seq):
    """
    Build mappings between MSA coordinates and ungapped reference coordinates.

    Coordinates are 1-based.

    Rule item:
        seg1_2077_G

    means:
        MSA column 2077 contains G

    This function maps:
        MSA position -> ungapped reference nucleotide position -> AA position
    """
    msa_to_nt = {}
    nt_to_msa = {}

    nt_pos = 0

    for msa_pos, nt in enumerate(ref_seq, start=1):
        if nt != "-":
            nt_pos += 1
            msa_to_nt[msa_pos] = nt_pos
            nt_to_msa[nt_pos] = msa_pos
        else:
            msa_to_nt[msa_pos] = None

    ungapped_ref = ref_seq.replace("-", "")

    trimmed_len = len(ungapped_ref) - (len(ungapped_ref) % 3)
    trimmed_ref = ungapped_ref[:trimmed_len]

    protein_seq = str(Seq(trimmed_ref).translate(to_stop=False))

    return msa_to_nt, nt_to_msa, ungapped_ref, trimmed_ref, protein_seq


def nt_to_codon_info(nt_pos):
    """
    Convert 1-based nucleotide position to:
        aa_pos = 1-based codon / amino acid position
        codon_offset = 0, 1, or 2
    """
    if nt_pos is None:
        return None, None

    aa_pos = (nt_pos - 1) // 3 + 1
    codon_offset = (nt_pos - 1) % 3

    return aa_pos, codon_offset


def get_codon_msa_positions(aa_pos, nt_to_msa):
    """
    For a 1-based amino acid position, return the three corresponding MSA positions.
    """
    codon_start_nt = (aa_pos - 1) * 3 + 1

    nt_positions = [
        codon_start_nt,
        codon_start_nt + 1,
        codon_start_nt + 2,
    ]

    msa_positions = [
        nt_to_msa.get(nt_pos)
        for nt_pos in nt_positions
    ]

    if any(pos is None for pos in msa_positions):
        return None

    return msa_positions


# ==================================================
# NT / CODON / AA HELPERS
# ==================================================

def get_nt_distribution(df_input, host, position_col, rule_nt):
    """
    Calculate class-specific nucleotide distributions at one MSA position.
    """
    if position_col not in df_input.columns:
        return {
            "freq_true_rule_nt": None,
            "freq_false_rule_nt": None,
            "major_nt_true": None,
            "major_nt_false": None,
        }

    freqs = pd.crosstab(
        df_input[host],
        df_input[position_col],
        normalize="index"
    )

    true_freqs = freqs.loc[True] if True in freqs.index else pd.Series(dtype=float)
    false_freqs = freqs.loc[False] if False in freqs.index else pd.Series(dtype=float)

    freq_true_rule_nt = true_freqs.get(rule_nt, 0.0)
    freq_false_rule_nt = false_freqs.get(rule_nt, 0.0)

    major_nt_true = true_freqs.idxmax() if len(true_freqs) > 0 else None
    major_nt_false = false_freqs.idxmax() if len(false_freqs) > 0 else None

    return {
        "freq_true_rule_nt": freq_true_rule_nt,
        "freq_false_rule_nt": freq_false_rule_nt,
        "major_nt_true": major_nt_true,
        "major_nt_false": major_nt_false,
    }


def is_valid_codon(codon):
    if codon is None:
        return False

    if len(codon) != 3:
        return False

    return set(codon).issubset(valid_nts)


def translate_codon(codon):
    if not is_valid_codon(codon):
        return None

    return str(Seq(codon).translate())


def get_row_codon(row, codon_cols):
    codon = "".join(str(row[col]).upper() for col in codon_cols)

    if "-" in codon:
        return None

    if not set(codon).issubset(valid_nts):
        return None

    return codon


def get_major_codon_by_class(df_input, host, codon_cols):
    """
    Get most frequent complete A/C/G/T codon for host=True and host=False.
    """
    missing_cols = [col for col in codon_cols if col not in df_input.columns]

    if len(missing_cols) > 0:
        return {
            "major_codon_true": None,
            "major_codon_false": None,
            "major_aa_true": None,
            "major_aa_false": None,
            "is_aa_substitution": None,
        }

    df_tmp = df_input[[host] + codon_cols].copy()
    df_tmp["codon"] = df_tmp.apply(lambda row: get_row_codon(row, codon_cols), axis=1)
    df_tmp = df_tmp.dropna(subset=["codon"])

    result = {
        "major_codon_true": None,
        "major_codon_false": None,
        "major_aa_true": None,
        "major_aa_false": None,
        "is_aa_substitution": None,
    }

    for class_value, prefix in [(True, "true"), (False, "false")]:
        codons = df_tmp.loc[df_tmp[host] == class_value, "codon"]

        if len(codons) == 0:
            continue

        codon_counts = codons.value_counts()
        major_codon = codon_counts.index[0]
        major_aa = translate_codon(major_codon)

        result[f"major_codon_{prefix}"] = major_codon
        result[f"major_aa_{prefix}"] = major_aa

    if result["major_aa_true"] is not None and result["major_aa_false"] is not None:
        result["is_aa_substitution"] = result["major_aa_true"] != result["major_aa_false"]

    return result


def make_aa_change(aa_false, aa_true, aa_pos):
    """
    Direction:
        host=False major AA -> host=True major AA

    Examples:
        S, A, 684 -> S684A
        A, A, 95  -> A95A
    """
    if aa_false is None or aa_true is None or aa_pos is None:
        return ""

    if pd.isna(aa_false) or pd.isna(aa_true) or pd.isna(aa_pos):
        return ""

    return f"{aa_false}{int(aa_pos)}{aa_true}"


# ==================================================
# RULE ITEM ANNOTATION
# ==================================================

def annotate_rule_item(
    item,
    df_input,
    host,
    segment,
    msa_to_nt,
    nt_to_msa,
):
    """
    Annotate one rule item, e.g. seg1_2077_G.

    Output focuses on:
        - MSA position
        - reference nucleotide position
        - amino acid position
        - nucleotide frequency difference between classes
        - amino acid change, including synonymous cases such as A95A
    """
    position_col, msa_pos, rule_nt = parse_rule_item(item)

    nt_dist = get_nt_distribution(
        df_input=df_input,
        host=host,
        position_col=position_col,
        rule_nt=rule_nt,
    )

    freq_true_rule_nt = nt_dist["freq_true_rule_nt"]
    freq_false_rule_nt = nt_dist["freq_false_rule_nt"]

    if freq_true_rule_nt is not None and freq_false_rule_nt is not None:
        freq_difference_rule_nt = freq_true_rule_nt - freq_false_rule_nt
    else:
        freq_difference_rule_nt = None

    ref_nt_pos = msa_to_nt.get(msa_pos)
    aa_pos, codon_offset = nt_to_codon_info(ref_nt_pos)

    codon_annotation = {
        "major_codon_true": None,
        "major_codon_false": None,
        "major_aa_true": None,
        "major_aa_false": None,
        "is_aa_substitution": None,
    }

    if aa_pos is not None:
        codon_msa_positions = get_codon_msa_positions(aa_pos, nt_to_msa)

        if codon_msa_positions is not None:
            codon_cols = [
                f"seg{segment}_{pos}"
                for pos in codon_msa_positions
            ]

            codon_annotation = get_major_codon_by_class(
                df_input=df_input,
                host=host,
                codon_cols=codon_cols,
            )

    aa_change = make_aa_change(
        aa_false=codon_annotation["major_aa_false"],
        aa_true=codon_annotation["major_aa_true"],
        aa_pos=aa_pos,
    )

    return {
        "item": item,
        "msa_pos": msa_pos,
        "rule_nt": rule_nt,

        # Why this nucleotide was relevant for the positive class
        "freq_true_rule_nt": freq_true_rule_nt,
        "freq_false_rule_nt": freq_false_rule_nt,
        "freq_difference_rule_nt": freq_difference_rule_nt,
        "major_nt_true": nt_dist["major_nt_true"],
        "major_nt_false": nt_dist["major_nt_false"],

        # Mapped positions
        "ref_nt_pos": ref_nt_pos,
        "aa_pos": aa_pos,
        "codon_offset": codon_offset,

        # Codon / AA comparison between host=True and host=False
        "major_codon_true": codon_annotation["major_codon_true"],
        "major_codon_false": codon_annotation["major_codon_false"],
        "major_aa_true": codon_annotation["major_aa_true"],
        "major_aa_false": codon_annotation["major_aa_false"],
        "aa_change": aa_change,
        "is_aa_substitution": codon_annotation["is_aa_substitution"],
    }


def annotate_rules(rules, df_input, host, segment, msa_to_nt, nt_to_msa):
    """
    Output: one row per rule item.
    """
    rows = []

    for _, rule in rules.iterrows():
        rule_rank = rule["rule_rank"]
        items = rule["antecedent_items"]

        for item in items:
            annotation = annotate_rule_item(
                item=item,
                df_input=df_input,
                host=host,
                segment=segment,
                msa_to_nt=msa_to_nt,
                nt_to_msa=nt_to_msa,
            )

            annotation["rule_rank"] = rule_rank
            rows.append(annotation)

    return pd.DataFrame(rows)


# ==================================================
# RULE-LEVEL SUMMARY
# ==================================================

def summarize_annotated_rules(annotated_items):
    """
    One row per rule.

    This file answers:
        - Does this rule contain at least one non-synonymous AA substitution?
        - Which rule items are involved?
        - Which AA changes are involved?
    """
    if len(annotated_items) == 0:
        return pd.DataFrame()

    rows = []

    for rule_rank, group in annotated_items.groupby("rule_rank"):

        # just in comparison to reference protein
        test_aa_changes = [
            change for change in group["aa_change"].tolist()
            if isinstance(change, str) and change != ""
        ]

        rows.append({
            "rule_rank": rule_rank,
            "n_items": len(group),
            "items": ",".join(group["item"].tolist()),
            "ref_nt_positions": ",".join(
                str(int(x)) for x in group["ref_nt_pos"].dropna().tolist()
            ),
            "aa_positions": ",".join(
                str(int(x)) for x in group["aa_pos"].dropna().tolist()
            ),
            "test_aa_changes": ",".join(test_aa_changes),
        })

    return pd.DataFrame(rows)


# ==================================================
# MAIN
# ==================================================

for segment in segments:
    print("\n======================================================")
    print(f"SEGMENT {segment}")
    print("======================================================")

    for host in hosts:
        print("\n------------------------------------------------------")
        print(f"Annotating rules for host={host}, segment={segment}")
        print("------------------------------------------------------")

        try:
            rules, name_info = load_rules(host, segment)
            df_input = load_cba_input(host, segment)
            ref_id, ref_seq, msa_path = load_reference_sequence(host, segment)
        except FileNotFoundError as e:
            print(f"WARNING: {e}")
            continue

        print("Loaded rules:", len(rules))
        print("Loaded CBA input:", df_input.shape)
        print("Reference ID:", ref_id)
        print("MSA path:", msa_path)

        msa_to_nt, nt_to_msa, ungapped_ref, trimmed_ref, protein_seq = build_reference_mapping(ref_seq)

        print("MSA length:", len(ref_seq))
        print("Ungapped reference length:", len(ungapped_ref))
        print("Trimmed coding length:", len(trimmed_ref))
        print("Primary ORF protein length:", len(protein_seq))

        annotated_items = annotate_rules(
            rules=rules,
            df_input=df_input,
            host=host,
            segment=segment,
            msa_to_nt=msa_to_nt,
            nt_to_msa=nt_to_msa,
        )

        annotated_rules_summary = summarize_annotated_rules(annotated_items)

        item_out_path = output_item_dir / f"{name_info}_annotated_rule_items.csv"
        rule_out_path = output_rule_dir / f"{name_info}_annotated_rules_summary.csv"

        annotated_items.to_csv(item_out_path, index=False)
        annotated_rules_summary.to_csv(rule_out_path, index=False)

        print("Saved annotated rule items:", item_out_path)
        print("Saved annotated rule summary:", rule_out_path)

print("\nAll rule annotations finished.")