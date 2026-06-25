from pathlib import Path
import pandas as pd

base_dir = Path("/home/mi/ponzej97/master_thesis_pandemic_influenza")
cba_dir = base_dir / "results/cba"

input_dir = cba_dir / "cba_input"

output_matrix_dir = cba_dir / "mining_matrices"
output_summary_dir = cba_dir / "preprocessing_summary"

output_matrix_dir.mkdir(parents=True, exist_ok=True)
output_summary_dir.mkdir(parents=True, exist_ok=True)

hosts = ["avian", "human", "swine"]
segments = range(1, 9)

# filtering parameters
frequency_threshold = 0.99
distinction_threshold = 0.15
min_positive_fraction = 0.30


### FILTERING FUNCTIONS ###

def filter_constant_positions(df_input, feature_cols, host):
    """
    Remove positions without variability.
    These columns contain only one nucleotide/gap value and cannot contribute
    to class-discriminating rules.
    """
    nunique_per_col = df_input[feature_cols].nunique()

    print(nunique_per_col.describe())
    print("Constant columns:", (nunique_per_col == 1).sum())
    print("Variable columns:", (nunique_per_col > 1).sum())

    variable_cols = nunique_per_col[nunique_per_col > 1].index.tolist()
    df_var = df_input[variable_cols + [host]].copy()

    print("Shape after removing constant columns:", df_var.shape)

    return df_var, variable_cols, nunique_per_col


def filter_near_constant_positions(df_var, variable_cols, host, frequency_threshold):
    """
    Remove positions where one value dominates almost all sequences.
    Example: A in 140 sequences and G in 1 sequence.
    """
    def check_frequency_threshold(col):
        frequency = col.value_counts(normalize=True, dropna=False)
        return frequency.iloc[0] < frequency_threshold

    filtered_cols = [
        col for col in variable_cols
        if check_frequency_threshold(df_var[col])
    ]

    df_filtered = df_var[filtered_cols + [host]].copy()

    print("Shape after frequency filtering:", df_filtered.shape)

    return df_filtered, filtered_cols


def filter_distinctive_positions(df_filtered, filtered_cols, host, distinction_threshold):
    """
    Keep positions where the nucleotide distribution differs between
    host=True and host=False.

    Score:
        max absolute difference between class-specific nucleotide frequencies.
    """
    def get_distinction_score(col):
        ct = pd.crosstab(df_filtered[host], df_filtered[col], normalize="index")

        # robust handling in case one class is unexpectedly missing
        if True not in ct.index or False not in ct.index:
            return 0.0

        diff = (ct.loc[True] - ct.loc[False]).abs().max()
        return diff

    distinction_scores = {
        col: get_distinction_score(col)
        for col in filtered_cols
    }

    distinction_score_series = pd.Series(distinction_scores).sort_values(ascending=False)

    distinctive_cols = distinction_score_series[
        distinction_score_series > distinction_threshold
    ].index.tolist()

    df_distinctive = df_filtered[distinctive_cols + [host]].copy()

    print("Shape after distinction filtering:", df_distinctive.shape)
    print("Top distinction scores:")
    print(distinction_score_series.head(10))

    # for debug: show class-specific distributions for top positions
    top_cols = distinction_score_series.head(10).index.tolist()
    for col in top_cols[:5]:
        print("\n", col)
        print(pd.crosstab(df_filtered[host], df_filtered[col], normalize="index"))

    return df_distinctive, distinctive_cols, distinction_score_series


### ONE-HOT + MINING MATRIX FUNCTIONS ###

def create_onehot_matrix(df_filtered, host):
    """
    Convert nucleotide-position columns into one-hot encoded items.

    Example:
        seg8_297 = C  ->  seg8_297_C = True
    """
    feature_cols = [col for col in df_filtered.columns if col != host]

    df_onehot = pd.get_dummies(
        df_filtered,
        columns=feature_cols,
        sparse=True
    )

    print("Shape after one-hot encoding:", df_onehot.shape)

    return df_onehot


def remove_gap_items(df_onehot):
    """
    Remove gap items such as seg8_297_- because they tend to dominate
    and often produce trivial rules.
    """
    gap_cols = [col for col in df_onehot.columns if col.endswith("_-")]

    print("Number of gap columns:", len(gap_cols))

    df_onehot = df_onehot.drop(columns=gap_cols)

    print("Shape after removing gaps:", df_onehot.shape)

    return df_onehot, gap_cols


def create_mining_matrix(df_onehot, df_input, host, min_positive_fraction):
    """
    Create final binary mining matrix:
        - one-hot feature items
        - positive class item, e.g. avian=True
        - sequence_id
        - item-level filter based on positive class frequency
    """
    class_col = f"{host}=True"

    df_mining = df_onehot.copy()

    # add class item
    df_mining[class_col] = df_mining[host] == True
    df_mining = df_mining.drop(columns=[host])

    print("Shape after transforming one-hot df for mining:", df_mining.shape)
    print(df_mining[class_col].value_counts())

    # item-level filter based on occurrence in positive class
    n_positive = df_mining[class_col].sum()

    item_cols = [col for col in df_mining.columns if col != class_col]

    kept_item_cols = [
        col for col in item_cols
        if df_mining.loc[df_mining[class_col], col].sum()
        >= min_positive_fraction * n_positive
    ]

    df_mining_filtered = df_mining[kept_item_cols + [class_col]].copy()

    # keep sequence_id for later train/test split and prediction output
    df_mining_filtered["sequence_id"] = df_input["sequence_id"].values

    print("Number of positive samples:", n_positive)
    print("Number of kept item columns:", len(kept_item_cols))
    print("Shape after item-level filtering:", df_mining_filtered.shape)

    return df_mining_filtered, class_col, kept_item_cols


### SAVE FUNCTIONS ###

def save_mining_matrix(df_mining_filtered, host, segment):
    """
    Save mining matrix.

    Pickle is the main format because it preserves sparse/bool dtypes better.
    CSV is also saved for inspection.
    """
    pkl_path = output_matrix_dir / f"mining_matrix_host_{host}_segment{segment}.pkl"
    csv_path = output_matrix_dir / f"mining_matrix_host_{host}_segment{segment}.csv"

    df_mining_filtered.to_pickle(pkl_path)
    df_mining_filtered.to_csv(csv_path, index=False)

    print(f"Saved mining matrix pickle: {pkl_path}")
    print(f"Saved mining matrix csv:    {csv_path}")


def save_preprocessing_summary(
    host,
    segment,
    df_input,
    feature_cols,
    variable_cols,
    filtered_cols,
    distinctive_cols,
    kept_item_cols,
    gap_cols,
    class_col,
    df_mining_filtered,
    distinction_score_series,
):
    """
    Save summary information and distinction scores for reproducibility.
    """
    summary = {
        "host": host,
        "segment": segment,
        "n_sequences": len(df_input),
        "n_original_feature_cols": len(feature_cols),
        "n_variable_position_cols": len(variable_cols),
        "n_frequency_filtered_cols": len(filtered_cols),
        "n_distinctive_position_cols": len(distinctive_cols),
        "n_gap_items_removed": len(gap_cols),
        "n_kept_item_cols": len(kept_item_cols),
        "n_final_columns_including_class_and_id": df_mining_filtered.shape[1],
        "class_col": class_col,
        "frequency_threshold": frequency_threshold,
        "distinction_threshold": distinction_threshold,
        "min_positive_fraction": min_positive_fraction,
    }

    summary_path = output_summary_dir / f"summary_host_{host}_segment{segment}.csv"
    pd.DataFrame([summary]).to_csv(summary_path, index=False)

    scores_path = output_summary_dir / f"distinction_scores_host_{host}_segment{segment}.csv"
    distinction_score_series.rename("distinction_score").to_csv(scores_path, header=True)

    kept_items_path = output_summary_dir / f"kept_items_host_{host}_segment{segment}.csv"
    pd.DataFrame({"item": kept_item_cols}).to_csv(kept_items_path, index=False)

    print(f"Saved preprocessing summary: {summary_path}")


### MAIN RUN ###

for segment in segments:
    print("\n======================================================")
    print(f"SEGMENT {segment}")
    print("======================================================")

    for host in hosts:
        print("\n------------------------------------------------------")
        print(f"Running host={host}, segment={segment}")
        print("------------------------------------------------------")

        cba_path = input_dir / f"cba_input_class_{host}_segment{segment}.csv"

        if not cba_path.exists():
            print(f"WARNING: file does not exist, skipping: {cba_path}")
            continue

        df_input = pd.read_csv(cba_path)

        print("Original shape:", df_input.shape)
        print(df_input[host].value_counts())

        # class label should only be True/False
        print("Class values:", df_input[host].unique())

        # feature columns exclude host label and sequence_id
        non_feature_cols = [host, "sequence_id"]
        feature_cols = [col for col in df_input.columns if col not in non_feature_cols]

        all_values = pd.unique(df_input[feature_cols].values.ravel())
        print("All possible values:", sorted(all_values))

        # FILTER POSITION COLUMNS #

        df_var, variable_cols, nunique_per_col = filter_constant_positions(
            df_input=df_input,
            feature_cols=feature_cols,
            host=host
        )

        df_filtered, filtered_cols = filter_near_constant_positions(
            df_var=df_var,
            variable_cols=variable_cols,
            host=host,
            frequency_threshold=frequency_threshold
        )

        df_filtered, distinctive_cols, distinction_score_series = filter_distinctive_positions(
            df_filtered=df_filtered,
            filtered_cols=filtered_cols,
            host=host,
            distinction_threshold=distinction_threshold
        )

        if len(distinctive_cols) == 0:
            print(
                f"WARNING: no distinctive columns retained for "
                f"host={host}, segment={segment}. Skipping."
            )
            continue

        # ONE-HOT + MINING MATRIX #

        df_onehot = create_onehot_matrix(
            df_filtered=df_filtered,
            host=host
        )

        df_onehot, gap_cols = remove_gap_items(df_onehot)

        df_mining_filtered, class_col, kept_item_cols = create_mining_matrix(
            df_onehot=df_onehot,
            df_input=df_input,
            host=host,
            min_positive_fraction=min_positive_fraction
        )

        if len(kept_item_cols) == 0:
            print(
                f"WARNING: no items retained after item-level filter for "
                f"host={host}, segment={segment}. Skipping."
            )
            continue

        # SAVE OUTPUTS #

        save_mining_matrix(
            df_mining_filtered=df_mining_filtered,
            host=host,
            segment=segment
        )

        save_preprocessing_summary(
            host=host,
            segment=segment,
            df_input=df_input,
            feature_cols=feature_cols,
            variable_cols=variable_cols,
            filtered_cols=filtered_cols,
            distinctive_cols=distinctive_cols,
            kept_item_cols=kept_item_cols,
            gap_cols=gap_cols,
            class_col=class_col,
            df_mining_filtered=df_mining_filtered,
            distinction_score_series=distinction_score_series
        )

        print(f"Finished host={host}, segment={segment}")

print("\nAll mining matrices created.")