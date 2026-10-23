"""Compare real and shuffled annotation transfers on known test proteins."""

from pathlib import Path
import pandas as pd

TRUTH = "resources/queries/truth_labels.tsv"
QUERIES = "resources/queries/queries.tsv"
REAL = "results/predictions.parquet"
SHUFFLED = "results/shuffled_control/predictions.parquet"
OUTPUT = "reports/metrics/shuffled_control.csv"


def parse_labels(value):
    if pd.isna(value):
        return set()
    return {
        x.strip()
        for x in str(value).split(";")
        if x.strip()
    }


def evaluate(path, truth, test_ids):
    predictions = pd.read_parquet(path)
    predictions = predictions[
        predictions["query"].isin(test_ids)
    ]

    rows = []

    for method in ["diamond", "phmmer", "foldseek"]:
        for label_type in ["ec", "pfam", "go_terms"]:
            tp = fp = fn = 0

            for accession in sorted(test_ids):
                actual = parse_labels(
                    truth.loc[accession, label_type]
                )

                if not actual:
                    continue

                predicted = set(predictions.loc[
                    (predictions["query"] == accession)
                    & (predictions["method"] == method)
                    & (predictions["type"] == label_type),
                    "prediction"
                ])

                tp += len(actual & predicted)
                fp += len(predicted - actual)
                fn += len(actual - predicted)

            precision = tp / (tp + fp) if tp + fp else 0
            recall = tp / (tp + fn) if tp + fn else 0
            f1 = (
                2 * precision * recall / (precision + recall)
                if precision + recall else 0
            )

            rows.append({
                "method": method,
                "type": label_type,
                "precision": round(precision, 4),
                "recall": round(recall, 4),
                "f1": round(f1, 4)
            })

    return pd.DataFrame(rows)


def main():
    truth = pd.read_csv(TRUTH, sep="\t").set_index("accession")
    queries = pd.read_csv(QUERIES, sep="\t")

    test_ids = set(queries.loc[
        (queries["set"] == "known")
        & (queries["split"] == "test")
        & (queries["scoreable"] == "yes"),
        "accession"
    ])

    real = evaluate(REAL, truth, test_ids)
    shuffled = evaluate(SHUFFLED, truth, test_ids)

    comparison = real.merge(
        shuffled,
        on=["method", "type"],
        suffixes=("_real", "_shuffled"),
        validate="one_to_one"
    )

    output = Path(OUTPUT)
    output.parent.mkdir(parents=True, exist_ok=True)
    comparison.to_csv(output, index=False)

    print("=== REAL VS SHUFFLED CONTROL ===")
    print(comparison.to_string(index=False))
    print(f"\nSaved: {output}")


if __name__ == "__main__":
    main()
