from pathlib import Path
import time
import pandas as pd
from mlxtend.frequent_patterns import hmine, association_rules
from sklearn.model_selection import train_test_split


base_dir = Path("/home/mi/ponzej97/master_thesis_pandemic_influenza")
cba_dir = base_dir / "results/cba"

input_matrix_dir = cba_dir / "mining_matrices"

output_rules_dir = cba_dir / "cba_rules"
output_split_dir = cba_dir / "train_test_splits"
output_summary_dir = cba_dir / "rule_generation_summary"

output_rules_dir.mkdir(parents=True, exist_ok=True)
output_split_dir.mkdir(parents=True, exist_ok=True)
output_summary_dir.mkdir(parents=True, exist_ok=True)

hosts = ["avian", "human", "swine"]
segments = range(1, 9)

# split parameters
test_size = 0.25
random_state = 42

# default rule mining parameters
default_max_length = 3
default_min_support = 0.30
default_min_confidence = 0.80


### PARAMETER SELECTION ###

def get_rule_mining_params(host, segment):
    """
    Return rule mining parameters for a given host/segment.

    Default:
        max_len = 3
        min_support = 0.30
        min_confidence = 0.80

    For long/difficult segments such as 4 and 6, max_len=2 can avoid
    excessive itemset/rule explosion.
    """
    max_length = default_max_length
    min_support = default_min_support
    min_confidence = default_min_confidence

    # Based on previous runtime issues for longer segments.
    if segment in [4, 6]:
        max_length = 2
        min_support = 0.20
        min_confidence = 0.80

    return max_length, min_support, min_confidence


### LOAD / SAVE HELPERS ###

def load_mining_matrix(host, segment):
    """
    Load mining matrix created by create_cba_mining_matrices.py.
    Prefer pickle because it preserves pandas dtypes better than CSV.
    """
    matrix_path = input_matrix_dir / f"mining_matrix_host_{host}_segment{segment}.pkl"

    if not matrix_path.exists():
        raise FileNotFoundError(f"Missing mining matrix: {matrix_path}")

    df = pd.read_pickle(matrix_path)

    return df


def make_name_info(host, segment, max_length, min_support, min_confidence):
    """
    Build a filename-safe identifier for the current run.
    """
    return (
        f"host_{host}_seg{segment}"
        f"_maxlen{max_length}"
        f"_supp{min_support}"
        f"_conf{min_confidence}"
    )


def save_rules(rules, rules_path):
    """
    Save rules as CSV.
    Converts frozensets to comma-separated strings.
    """
    rules_save = rules.copy()

    rules_save["antecedents"] = rules_save["antecedents"].apply(
        lambda x: ",".join(sorted(x))
    )
    rules_save["consequents"] = rules_save["consequents"].apply(
        lambda x: ",".join(sorted(x))
    )

    rules_save.to_csv(rules_path, index=False)


def save_rule_generation_summary(summary_dict):
    """
    Save one-row summary for each host/segment run.
    """
    summary_path = output_summary_dir / (
        f"summary_host_{summary_dict['host']}_segment{summary_dict['segment']}.csv"
    )

    pd.DataFrame([summary_dict]).to_csv(summary_path, index=False)


### TRAIN / TEST SPLIT IDS ###

def get_or_create_segment_split_ids(segment):
    """
    Create or load one shared train/test split per segment.

    The same train/test IDs are used for avian, human and swine classifiers
    within the same segment. This makes host-specific binary classifiers
    comparable.
    """
    train_ids_path = output_split_dir / f"segment{segment}_train_ids.csv"
    test_ids_path = output_split_dir / f"segment{segment}_test_ids.csv"

    if train_ids_path.exists() and test_ids_path.exists():
        print(f"Loading existing split IDs for segment {segment}")

        train_ids = set(pd.read_csv(train_ids_path)["sequence_id"])
        test_ids = set(pd.read_csv(test_ids_path)["sequence_id"])

        return train_ids, test_ids

    print(f"Creating new split IDs for segment {segment}")

    # Use the avian mining matrix as source for sequence IDs.
    # The sequence_id set should be identical across host-specific matrices
    # for the same segment.
    df_split_source = load_mining_matrix(host="avian", segment=segment)

    train_ids, test_ids = train_test_split(
        df_split_source["sequence_id"],
        test_size=test_size,
        random_state=random_state
    )

    pd.DataFrame({"sequence_id": train_ids}).to_csv(train_ids_path, index=False)
    pd.DataFrame({"sequence_id": test_ids}).to_csv(test_ids_path, index=False)

    return set(train_ids), set(test_ids)


### RULE GENERATION HELPERS ###

def prepare_train_dataframe(df_mining, train_ids):
    """
    Select training rows by sequence_id and remove sequence_id before mining.
    """
    train_df = df_mining[df_mining["sequence_id"].isin(train_ids)].copy()

    if "sequence_id" not in train_df.columns:
        raise ValueError("sequence_id column is missing from mining matrix.")

    train_df = train_df.drop(columns=["sequence_id"])

    return train_df


def filter_class_association_rules(rules, class_col):
    """
    Keep only class association rules of the form:

        antecedent items -> host=True

    The consequent must be exactly {class_col}.
    """
    rules = rules[
        rules["consequents"].apply(lambda x: x == frozenset({class_col}))
    ]

    rules = rules[
        ~rules["antecedents"].apply(lambda x: class_col in x)
    ]

    rules = rules.drop_duplicates(subset=["antecedents", "consequents"])

    rules = rules.sort_values(
        by=["confidence", "lift", "support"],
        ascending=[False, False, False]
    ).reset_index(drop=True)

    return rules


def generate_rules_for_train_data(
    train_df,
    class_col,
    max_length,
    min_support,
    min_confidence
):
    """
    Run HMINE on training data and generate filtered class association rules.
    """
    print(f"find frequent itemsets for MAX_LEN={max_length}, MIN_SUPP={min_support}")

    start = time.time()

    frequent_itemsets = hmine(
        train_df,
        min_support=min_support,
        use_colnames=True,
        max_len=max_length
    )

    end = time.time()

    hmine_seconds = end - start

    print(f"hmine took {hmine_seconds:.2f} seconds")
    print("Number of itemsets for train data:", len(frequent_itemsets))

    n_class_itemsets = frequent_itemsets["itemsets"].apply(
        lambda x: class_col in x
    ).sum()

    print("Number of itemsets containing class item:", n_class_itemsets)

    print(f"find rules for MIN_CONF={min_confidence}")

    start = time.time()

    rules_all = association_rules(
        frequent_itemsets,
        metric="confidence",
        min_threshold=min_confidence
    )

    end = time.time()

    rule_seconds = end - start

    print(f"finding association rules took {rule_seconds:.2f} seconds")
    print("Number of all association rules for train data:", len(rules_all))

    rules_filtered = filter_class_association_rules(
        rules=rules_all,
        class_col=class_col
    )

    print("Number of filtered class rules:", len(rules_filtered))

    return frequent_itemsets, rules_filtered, hmine_seconds, rule_seconds, n_class_itemsets, len(rules_all)


### MAIN RUN ###

for segment in segments:
    print("\n======================================================")
    print(f"SEGMENT {segment}")
    print("======================================================")

    train_ids, test_ids = get_or_create_segment_split_ids(segment)

    for host in hosts:
        print("\n------------------------------------------------------")
        print(f"Generating rules for host={host}, segment={segment}")
        print("------------------------------------------------------")

        class_col = f"{host}=True"

        max_length, min_support, min_confidence = get_rule_mining_params(
            host=host,
            segment=segment
        )

        name_info = make_name_info(
            host=host,
            segment=segment,
            max_length=max_length,
            min_support=min_support,
            min_confidence=min_confidence
        )

        rules_path = output_rules_dir / f"{name_info}_cba_rules.csv"

        if rules_path.exists():
            print(f"Rules already exist, skipping: {rules_path}")
            continue

        try:
            df_mining = load_mining_matrix(host=host, segment=segment)
        except FileNotFoundError as e:
            print(f"WARNING: {e}")
            continue

        print("Loaded mining matrix:", df_mining.shape)

        if class_col not in df_mining.columns:
            print(f"WARNING: class column missing ({class_col}), skipping.")
            continue

        train_df = prepare_train_dataframe(
            df_mining=df_mining,
            train_ids=train_ids
        )

        print("Train shape:", train_df.shape)
        print("Train class distribution:")
        print(train_df[class_col].value_counts())

        # Safety check: skip if one class is missing in train data.
        if train_df[class_col].nunique() < 2:
            print(f"WARNING: only one class present in training data for {host}, segment {segment}. Skipping.")
            continue

        frequent_itemsets_train, rules_train, hmine_seconds, rule_seconds, n_class_itemsets, n_rules_all = (
            generate_rules_for_train_data(
                train_df=train_df,
                class_col=class_col,
                max_length=max_length,
                min_support=min_support,
                min_confidence=min_confidence
            )
        )

        print("Top filtered rules:")
        if len(rules_train) > 0:
            print(rules_train[["antecedents", "support", "confidence", "lift"]].head(10))
        else:
            print("No rules found.")

        # Save rules
        print("Saving rules ...")
        save_rules(rules_train, rules_path)
        print(f"Saved rules: {rules_path}")

        # Save summary
        summary = {
            "host": host,
            "segment": segment,
            "class_col": class_col,
            "max_length": max_length,
            "min_support": min_support,
            "min_confidence": min_confidence,
            "n_train_sequences": len(train_df),
            "n_train_positive": int(train_df[class_col].sum()),
            "n_train_negative": int((~train_df[class_col]).sum()),
            "n_train_columns": train_df.shape[1],
            "n_frequent_itemsets": len(frequent_itemsets_train),
            "n_class_itemsets": int(n_class_itemsets),
            "n_all_rules": int(n_rules_all),
            "n_filtered_class_rules": len(rules_train),
            "hmine_seconds": hmine_seconds,
            "rule_generation_seconds": rule_seconds,
            "rules_path": str(rules_path),
        }

        save_rule_generation_summary(summary)

        print(f"Finished rule generation for host={host}, segment={segment}")

print("\nAll rule generation runs finished.")