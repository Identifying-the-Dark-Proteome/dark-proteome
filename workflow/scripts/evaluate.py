"""Step 7: Evaluate annotation predictions against known proteins."""

from pathlib import Path
"""Step 7: Evaluate annotation predictions against known proteins."""

from pathlib import Path
import pandas as pd

PREDICTIONS = Path("results/predictions.parquet")
QUERIES = Path("resources/queries/queries.tsv")
TRUTH = Path("resources/queries/truth_labels.tsv")
OUTPUT = Path("reports/metrics/metrics.csv")

TYPES = ["ec", "pfam", "go_terms"]
METHODS = ["diamond", "phmmer", "foldseek"]


def parse_labels(value):
    """Convert semicolon-separated annotations into a set."""
    if pd.isna(value):
        return set()
    return {
        item.strip()
        for item in str(value).split(";")
        if item.strip()
    }


def evaluate():
    predictions = pd.read_parquet(PREDICTIONS)
    queries = pd.read_csv(QUERIES, sep="\t")
    truth = pd.read_csv(TRUTH, sep="\t")

    # Only evaluate known proteins with ground-truth annotations.
    known = queries[
        (queries["scoreable"] == "yes")
        & (queries["set"] == "known")
    ].copy()

    known = known.merge(
        truth,
        on="accession",
        how="left",
        validate="one_to_one"
    )

    results = []

    for split in ["dev", "test"]:
        subset = known[known["split"] == split]

        for method in METHODS:
            for label_type in TYPES:
                tp = fp = fn = 0
                evaluated = 0
                predicted_queries = 0

                for _, protein in subset.iterrows():
                    accession = protein["accession"]
                    actual = parse_labels(protein[label_type])

                    # No known annotation for this type:
                    # do not treat missing truth as a negative.
                    if not actual:
                        continue

                    evaluated += 1

                    matches = predictions[
                        (predictions["query"] == accession)
                        & (predictions["method"] == method)
                        & (predictions["type"] == label_type)
                    ]

                    predicted = set(matches["prediction"])

                    if predicted:
                        predicted_queries += 1

                    tp += len(predicted & actual)
                    fp += len(predicted - actual)
                    fn += len(actual - predicted)

                precision = tp / (tp + fp) if tp + fp else 0
                recall = tp / (tp + fn) if tp + fn else 0

                f1 = (
                    2 * precision * recall / (precision + recall)
                    if precision + recall else 0
                )

                coverage = (
                    predicted_queries / evaluated
                    if evaluated else 0
                )

                results.append({
                    "split": split,
                    "method": method,
                    "type": label_type,
                    "n_evaluable": evaluated,
                    "tp": tp,
                    "fp": fp,
                    "fn": fn,
                    "precision": precision,
                    "recall": recall,
                    "f1": f1,
                    "coverage": coverage,
                })

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(results).to_csv(OUTPUT, index=False)

    print(f"Evaluation saved to {OUTPUT}")
    print(pd.DataFrame(results).to_string(index=False))


if __name__ == "__main__":
    evaluate()
import pandas as pd

PREDICTIONS = Path("results/predictions.parquet")
QUERIES = Path("resources/queries/queries.tsv")
TRUTH = Path("resources/queries/truth_labels.tsv")
OUTPUT = Path("reports/metrics/metrics.csv")

TYPES = ["ec", "pfam", "go_terms"]
METHODS = ["diamond", "phmmer", "foldseek"]


def parse_labels(value):
    """Convert semicolon-separated annotations into a set."""
    if pd.isna(value):
        return set()
    return {
        item.strip()
        for item in str(value).split(";")
        if item.strip()
    }


def evaluate():
    predictions = pd.read_parquet(PREDICTIONS)
    queries = pd.read_csv(QUERIES, sep="\t")
    truth = pd.read_csv(TRUTH, sep="\t")

    # Only evaluate known proteins with ground-truth annotations.
    known = queries[
        (queries["scoreable"] == "yes")
        & (queries["set"] == "known")
    ].copy()

    known = known.merge(
        truth,
        on="accession",
        how="left",
        validate="one_to_one"
    )

    results = []

    for split in ["dev", "test"]:
        subset = known[known["split"] == split]

        for method in METHODS:
            for label_type in TYPES:
                tp = fp = fn = 0
                evaluated = 0
                predicted_queries = 0

                for _, protein in subset.iterrows():
                    accession = protein["accession"]
                    actual = parse_labels(protein[label_type])

                    # No known annotation for this type:
                    # do not treat missing truth as a negative.
                    if not actual:
                        continue

                    evaluated += 1

                    matches = predictions[
                        (predictions["query"] == accession)
                        & (predictions["method"] == method)
                        & (predictions["type"] == label_type)
                    ]

                    predicted = set(matches["prediction"])

                    if predicted:
                        predicted_queries += 1

                    tp += len(predicted & actual)
                    fp += len(predicted - actual)
                    fn += len(actual - predicted)

                precision = tp / (tp + fp) if tp + fp else 0
                recall = tp / (tp + fn) if tp + fn else 0

                f1 = (
                    2 * precision * recall / (precision + recall)
                    if precision + recall else 0
                )

                coverage = (
                    predicted_queries / evaluated
                    if evaluated else 0
                )

                results.append({
                    "split": split,
                    "method": method,
                    "type": label_type,
                    "n_evaluable": evaluated,
                    "tp": tp,
                    "fp": fp,
                    "fn": fn,
                    "precision": precision,
                    "recall": recall,
                    "f1": f1,
                    "coverage": coverage,
                })

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(results).to_csv(OUTPUT, index=False)

    print(f"Evaluation saved to {OUTPUT}")
    print(pd.DataFrame(results).to_string(index=False))


if __name__ == "__main__":
    evaluate()
