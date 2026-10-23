from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

OUT = Path("reports/figures")
OUT.mkdir(parents=True, exist_ok=True)

queries = pd.read_csv(
    "resources/queries/queries.tsv", sep="\t"
)
predictions = pd.read_parquet(
    "results/predictions.parquet"
)
truth = pd.read_csv(
    "resources/queries/truth_labels.tsv", sep="\t"
)

# Figure 1: Sequence-dark annotation coverage

dark = queries[
    (queries["set"] == "dark") &
    (queries["sequence_dark"] == "yes")
]

ids = set(dark["accession"])
n = len(ids)

sequence_ids = set(predictions.loc[
    (predictions["query"].isin(ids)) &
    (predictions["method"].isin(["diamond", "phmmer"])),
    "query"
])

foldseek_ids = set(predictions.loc[
    (predictions["query"].isin(ids)) &
    (predictions["method"] == "foldseek"),
    "query"
])

values = [len(sequence_ids), len(foldseek_ids)]

fig, ax = plt.subplots(figsize=(9, 5))

bars = ax.bar(
    ["Sequence baseline\n(DIAMOND + phmmer)", "Foldseek"],
    values
)

ax.set_ylim(0, max(n, 1))
ax.set_ylabel("Sequence-dark proteins with annotations")
ax.set_title(
    "Functional annotation coverage of sequence-dark proteins"
)

for bar, count in zip(bars, values):
    ax.text(
        bar.get_x() + bar.get_width() / 2,
        count + 0.1,
        f"{count}/{n} ({100 * count / n:.1f}%)" if n else "N/A",
        ha="center"
    )

fig.text(
    0.5, 0.01,
    "Candidate annotation coverage; not validated accuracy.",
    ha="center", fontsize=9
)

fig.tight_layout(rect=[0, 0.05, 1, 1])
fig.savefig(OUT / "uplift.png", dpi=200)
plt.close(fig)

# Figure 2: Confidence calibration on known test proteins

test_ids = set(queries.loc[
    (queries["set"] == "known") &
    (queries["split"] == "test"),
    "accession"
])

truth = truth.set_index("accession")

def parse_labels(value):
    if pd.isna(value):
        return set()
    return {
        x.strip()
        for x in str(value).split(";")
        if x.strip()
    }

records = []

for row in predictions.itertuples(index=False):
    if row.query not in test_ids:
        continue

    if row.query not in truth.index:
        continue

    actual = parse_labels(
        truth.loc[row.query, row.type]
    )

    if not actual:
        continue

    records.append({
        "method": row.method,
        "score": row.score,
        "correct": int(row.prediction in actual)
    })

cal = pd.DataFrame(records)

fig, ax = plt.subplots(figsize=(8, 6))

bins = [0, 0.2, 0.4, 0.6, 0.8, 1.000001]

for method, group in cal.groupby("method"):
    group = group.copy()
    group["bin"] = pd.cut(
        group["score"], bins=bins,
        include_lowest=True
    )

    summary = group.groupby(
        "bin", observed=True
    ).agg(
        mean_score=("score", "mean"),
        fraction_correct=("correct", "mean")
    )

    ax.plot(
        summary["mean_score"],
        summary["fraction_correct"],
        marker="o",
        label=method
    )

ax.plot(
    [0, 1], [0, 1],
    "r--", label="Perfect calibration"
)

ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.set_xlabel("Mean prediction confidence")
ax.set_ylabel("Fraction of correct predictions")
ax.set_title(
    "Confidence Score Calibration (Known Test Proteins)"
)
ax.legend()
ax.grid(alpha=0.25)

fig.tight_layout()
fig.savefig(OUT / "calibration.png", dpi=200)
plt.close(fig)

print("Saved:", OUT / "uplift.png")
print("Saved:", OUT / "calibration.png")
