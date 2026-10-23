"""Generate reproducibly shuffled reference annotations for Step 7."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        default="resources/reference/labels.tsv"
    )
    parser.add_argument(
        "--output",
        default="results/shuffled_control/labels_shuffled.tsv"
    )
    parser.add_argument("--seed", type=int, default=670)
    args = parser.parse_args()

    labels = pd.read_csv(
        args.input,
        sep="\t",
        usecols=["accession", "ec", "pfam", "go_terms"],
        dtype="string"
    )

    rng = np.random.default_rng(args.seed)
    permutation = rng.permutation(len(labels))

    shuffled = labels.copy()
    columns = ["ec", "pfam", "go_terms"]

    shuffled[columns] = (
        labels.iloc[permutation][columns]
        .reset_index(drop=True)
    )

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    shuffled.to_csv(output, sep="\t", index=False)

    print(f"Shuffled {len(labels):,} reference proteins")
    print(f"Seed: {args.seed}")
    print(f"Saved: {output}")


if __name__ == "__main__":
    main()
