from pathlib import Path
from collections import Counter
import pandas as pd
from sklearn.metrics import accuracy_score, balanced_accuracy_score, classification_report, confusion_matrix


base_dir = Path("/home/mi/ponzej97/master_thesis_pandemic_influenza")
cba_dir = base_dir / "results/cba"

input_matrix_dir = cba_dir / "mining_matrices"
input_rules_dir = cba_dir / "cba_rules"
input_split_dir = cba_dir / "train_test_splits"

output_pred_dir = cba_dir / "predictions"
output_eval_dir = cba_dir / "evaluation"
output_hits_dir = cba_dir / "rule_hits"
output_core_dir = cba_dir / "core_items"

output_pred_dir.mkdir(parents=True, exist_ok=True)
output_eval_dir.mkdir(parents=True, exist_ok=True)
output_hits_dir.mkdir(parents=True, exist_ok=True)
output_core_dir.mkdir(parents=True, exist_ok=True)

hosts = ["avian", "human", "swine"]
segments = range(1, 9)

# must match generate_cba_rules.py
default_max_length = 3
default_min_support = 0.30
default_min_confidence = 0.80


top_n_values = [1, 2, 3, 5, 10, 15, 20, 30, 40, 50, 60, 80, 100, 150, 200]


### PARAMETER SELECTION ###

def get_rule_mining_params(host, segment):
    """
    Must match the parameter logic used in generate_cba_rules.py.
    """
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


### LOAD HELPERS ###

def load_mining_matrix(host, segment):
    matrix_path = input_matrix_dir / f"mining_matrix_host_{host}_segment{segment}.pkl"

    if not matrix_path.exists():
        raise FileNotFoundError(f"Missing mining matrix: {matrix_path}")

    return pd.read_pickle(matrix_path)


def load_split_ids(segment):
    train_ids_path = input_split_dir / f"segment{segment}_train_ids.csv"
    test_ids_path = input_split_dir / f"segment{segment}_test_ids.csv"

    if not train_ids_path.exists():
        raise FileNotFoundError(f"Missing train IDs: {train_ids_path}")

    if not test_ids_path.exists():
        raise FileNotFoundError(f"Missing test IDs: {test_ids_path}")

    train_ids = set(pd.read_csv(train_ids_path)["sequence_id"])
    test_ids = set(pd.read_csv(test_ids_path)["sequence_id"])

    return train_ids, test_ids


def load_rules(rules_path):
    if not rules_path.exists():
        raise FileNotFoundError(f"Missing rules file: {rules_path}")

    rules = pd.read_csv(rules_path)

    rules["antecedents"] = rules["antecedents"].apply(string_to_frozenset)
    rules["consequents"] = rules["consequents"].apply(string_to_frozenset)

    return rules


def string_to_frozenset(value):
    """
    Convert saved comma-separated item strings back to frozensets.
    """
    if pd.isna(value) or value == "":
        return frozenset()

    return frozenset(str(value).split(","))


### CLASSIFIER HELPERS ###

def prepare_test_dataframe(df_mining, test_ids):
    """
    Select test rows by sequence_id.
    Keep sequence_id separately for prediction output.
    """
    test_df = df_mining[df_mining["sequence_id"].isin(test_ids)].copy()

    if "sequence_id" not in test_df.columns:
        raise ValueError("sequence_id column is missing from mining matrix.")

    sequence_ids = test_df["sequence_id"].copy()
    test_features = test_df.drop(columns=["sequence_id"])

    return test_features, sequence_ids


def prepare_train_dataframe_for_default(df_mining, train_ids):
    """
    Only needed to determine the default class from the training set.
    """
    train_df = df_mining[df_mining["sequence_id"].isin(train_ids)].copy()
    train_df = train_df.drop(columns=["sequence_id"])

    return train_df


def rule_matches(row, antecedent):
    """
    Return True if all antecedent items are present and True in the row.

    The 'item in row.index' check makes prediction robust if a rule contains
    an item column that is absent from the current matrix.
    """
    return all(item in row.index and row[item] == True for item in antecedent)


def predict_with_rules(df, rules, default_class=False):
    """
    Ordered rule classifier.

    For each row:
        - scan rules from top to bottom
        - first matching rule predicts True
        - if no rule matches, use default_class
    """
    predictions = []

    for _, row in df.iterrows():
        pred = default_class

        for _, rule in rules.iterrows():
            if rule_matches(row, rule["antecedents"]):
                pred = True
                break

        predictions.append(pred)

    return predictions


def evaluate_rule_set(test_features, rules, class_col, default_class=False):
    y_true = test_features[class_col]
    y_pred = predict_with_rules(test_features, rules, default_class=default_class)

    accuracy = accuracy_score(y_true, y_pred)
    balanced_accuracy = balanced_accuracy_score(y_true, y_pred)
    conf_mat = confusion_matrix(y_true, y_pred)

    report_dict = classification_report(
        y_true,
        y_pred,
        output_dict=True,
        zero_division=0
    )

    report_text = classification_report(
        y_true,
        y_pred,
        zero_division=0
    )

    return {
        "y_true": y_true,
        "y_pred": y_pred,
        "accuracy": accuracy,
        "balanced_accuracy": balanced_accuracy,
        "confusion_matrix": conf_mat,
        "classification_report_dict": report_dict,
        "classification_report_text": report_text,
    }


### ANALYSIS HELPERS ###

def count_rule_hits(df, rules_df):
    hits = []

    for i, (_, rule) in enumerate(rules_df.iterrows(), start=1):
        n_hits = df.apply(
            lambda row: rule_matches(row, rule["antecedents"]),
            axis=1
        ).sum()

        hits.append({
            "rank": i,
            "antecedents": ",".join(sorted(rule["antecedents"])),
            "support": rule["support"],
            "confidence": rule["confidence"],
            "lift": rule["lift"],
            "test_hits": int(n_hits),
        })

    return pd.DataFrame(hits)


def extract_core_items(rules_df):
    counter = Counter()

    for ants in rules_df["antecedents"]:
        for item in ants:
            counter[item] += 1

    return pd.DataFrame(
        counter.most_common(),
        columns=["item", "count"]
    )


def save_predictions(sequence_ids, y_true, y_pred, host, out_path):
    pred_df = pd.DataFrame({
        "sequence_id": sequence_ids.values,
        f"{host}_true": y_true.values,
        f"{host}_pred": y_pred,
    })

    pred_df["correct"] = pred_df[f"{host}_true"] == pred_df[f"{host}_pred"]

    pred_df.to_csv(out_path, index=False)


def save_confusion_matrix(conf_mat, out_path):
    conf_df = pd.DataFrame(
        conf_mat,
        index=["true_False", "true_True"],
        columns=["pred_False", "pred_True"]
    )

    conf_df.to_csv(out_path)


def save_classification_report(report_dict, out_path):
    report_df = pd.DataFrame(report_dict).transpose()
    report_df.to_csv(out_path)


### MAIN RUN ###

all_metrics = []

for segment in segments:
    print("\n======================================================")
    print(f"SEGMENT {segment}")
    print("======================================================")

    try:
        train_ids, test_ids = load_split_ids(segment)
    except FileNotFoundError as e:
        print(f"WARNING: {e}")
        print("Run generate_cba_rules.py first to create split IDs.")
        continue

    for host in hosts:
        print("\n------------------------------------------------------")
        print(f"Evaluating classifier for host={host}, segment={segment}")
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

        rules_path = input_rules_dir / f"{name_info}_cba_rules.csv"

        try:
            df_mining = load_mining_matrix(host, segment)
            rules_train = load_rules(rules_path)
        except FileNotFoundError as e:
            print(f"WARNING: {e}")
            continue

        if class_col not in df_mining.columns:
            print(f"WARNING: class column missing ({class_col}), skipping.")
            continue

        if len(rules_train) == 0:
            print(f"WARNING: no rules available for {host}, segment {segment}. Skipping.")
            continue

        train_df = prepare_train_dataframe_for_default(
            df_mining=df_mining,
            train_ids=train_ids
        )

        test_features, test_sequence_ids = prepare_test_dataframe(
            df_mining=df_mining,
            test_ids=test_ids
        )

        print("Test shape:", test_features.shape)
        print("Test class distribution:")
        print(test_features[class_col].value_counts())

        # default class should be learned from train set
        # default_class = bool(train_df[class_col].mode()[0])
        # print("Default class:", default_class)

        default_class = False
        print("Default class:", default_class)

        # EVALUATE FULL RULE SET

        full_result = evaluate_rule_set(
            test_features=test_features,
            rules=rules_train,
            class_col=class_col,
            default_class=default_class
        )

        print("Accuracy:", full_result["accuracy"])
        print("Balanced accuracy:", full_result["balanced_accuracy"])
        print("Confusion matrix:")
        print(full_result["confusion_matrix"])
        print("Classification report:")
        print(full_result["classification_report_text"])
        print("Number of rules used:", len(rules_train))

        # save full predictions
        pred_path = output_pred_dir / f"{name_info}_test_predictions.csv"

        save_predictions(
            sequence_ids=test_sequence_ids,
            y_true=full_result["y_true"],
            y_pred=full_result["y_pred"],
            host=host,
            out_path=pred_path
        )

        # save full confusion matrix
        conf_path = output_eval_dir / f"{name_info}_confusion_matrix.csv"
        save_confusion_matrix(full_result["confusion_matrix"], conf_path)

        # save full classification report
        report_path = output_eval_dir / f"{name_info}_classification_report.csv"
        save_classification_report(full_result["classification_report_dict"], report_path)

        # RULE SUBSET EVALUATION

        subset_metrics = []

        # full rule set
        subset_metrics.append({
            "host": host,
            "segment": segment,
            "rule_subset": "all",
            "n_rules": len(rules_train),
            "max_length": max_length,
            "min_support": min_support,
            "min_confidence": min_confidence,
            "default_class": default_class,
            "accuracy": full_result["accuracy"],
            "balanced_accuracy": full_result["balanced_accuracy"],
        })

        # top-N subsets
        for n in top_n_values:
            if n > len(rules_train):
                continue

            subset = rules_train.head(n).copy()

            result_n = evaluate_rule_set(
                test_features=test_features,
                rules=subset,
                class_col=class_col,
                default_class=default_class
            )

            subset_metrics.append({
                "host": host,
                "segment": segment,
                "rule_subset": f"top{n}",
                "n_rules": n,
                "max_length": max_length,
                "min_support": min_support,
                "min_confidence": min_confidence,
                "default_class": default_class,
                "accuracy": result_n["accuracy"],
                "balanced_accuracy": result_n["balanced_accuracy"],
            })

        # length-based subsets
        rules_with_len = rules_train.copy()
        rules_with_len["antecedent_len"] = rules_with_len["antecedents"].apply(len)

        len_subsets = {
            "len1": rules_with_len[rules_with_len["antecedent_len"] == 1].copy(),
            "len2": rules_with_len[rules_with_len["antecedent_len"] == 2].copy(),
            "len<=2": rules_with_len[rules_with_len["antecedent_len"] <= 2].copy(),
        }

        for subset_name, subset in len_subsets.items():
            if len(subset) == 0:
                continue

            result_len = evaluate_rule_set(
                test_features=test_features,
                rules=subset,
                class_col=class_col,
                default_class=default_class
            )

            subset_metrics.append({
                "host": host,
                "segment": segment,
                "rule_subset": subset_name,
                "n_rules": len(subset),
                "max_length": max_length,
                "min_support": min_support,
                "min_confidence": min_confidence,
                "default_class": default_class,
                "accuracy": result_len["accuracy"],
                "balanced_accuracy": result_len["balanced_accuracy"],
            })

        metrics_df = pd.DataFrame(subset_metrics)

        all_metrics.extend(subset_metrics)

        # RULE HITS

        top_for_hits = min(40, len(rules_train))
        rule_hits = count_rule_hits(test_features, rules_train.head(top_for_hits))

        hits_path = output_hits_dir / f"{name_info}_rule_hits_top{top_for_hits}.csv"
        rule_hits.to_csv(hits_path, index=False)

        print("Saved rule hits:", hits_path)

        # CORE ITEMS

        core_items_all = extract_core_items(rules_train)
        core_items_all_path = output_core_dir / f"{name_info}_core_items_all_rules.csv"
        core_items_all.to_csv(core_items_all_path, index=False)

        print("Saved core items:", core_items_all_path)

        for n in [40]:
            if n > len(rules_train):
                continue

            core_items_top = extract_core_items(rules_train.head(n))
            core_items_top_path = output_core_dir / f"{name_info}_core_items_top{n}.csv"
            core_items_top.to_csv(core_items_top_path, index=False)

        print(f"Finished evaluation for host={host}, segment={segment}")

# SAVE GLOBAL METRICS SUMMARY

if len(all_metrics) > 0:
    all_metrics_df = pd.DataFrame(all_metrics)

    all_metrics_path = output_eval_dir / "all_cba_classifier_metrics.csv"
    all_metrics_df.to_csv(all_metrics_path, index=False)

    print("\nSaved global metrics summary:")
    print(all_metrics_path)

print("\nAll classifier evaluations finished.")