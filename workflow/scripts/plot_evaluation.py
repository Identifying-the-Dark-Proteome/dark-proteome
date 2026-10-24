##### Step 7 - Figures #####

### What this does ###

# uplift.png         the headline. F1 of foldseek and the best sequence method on
#                    bench test proteins, sequence dark next to sequence found,
#                    95% bootstrap intervals from uplift.csv and metrics.csv
# calibration.png    does a score of 0.7 mean the label is right 70% of the time,
#                    bench and known test proteins, same truth as evaluate.py
#                    the scores are calibrated by calibrate.py, fitted on dev
# dark_coverage.png  how many of the uncharacterised dark proteins get any label,
#                    candidate coverage only, they have no truth to score

### Usage ###

# python workflow/scripts/plot_evaluation.py --config config/config.yaml

### Notes ###

# run evaluate.py first, uplift.png reads its csv files


import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).parent))
from evaluate import (METRICS, PREDICTIONS, QUERIES, SEQUENCE, TRUTH, TYPES,
                      load_truth)

OUT = Path("reports/figures")
TYPE_NAMES = {"ec": "EC", "pfam": "Pfam", "go_terms": "GO (experimental)"}
COLORS = {"foldseek": "#1B3A5C", "sequence": "#9DB4CC"}


### Uplift ###

def plot_uplift(metrics, split="test"):
    m = metrics[(metrics["set"] == "bench") & (metrics["split"] == split)]
    if m.empty:
        # still write the file, snakemake expects it
        print("no bench rows in metrics.csv, uplift.png is a placeholder")
        fig, ax = plt.subplots(figsize=(8, 3))
        ax.axis("off")
        ax.text(0.5, 0.5, "Benchmark off, no bench proteins scored.\nThe benchmark results "
                "are in reports/benchmark_2026-10-24.", ha="center", va="center")
        fig.savefig(OUT / "uplift.png", dpi=200)
        plt.close(fig)
        return
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), sharey=True)
    for ax, sub, title in zip(axes, ["sequence_dark", "sequence_found"],
                              ["Sequence dark", "Sequence found"]):
        rows = m[m["subset"] == sub]
        x = range(len(TYPES))
        for k, (label, pick) in enumerate([("Foldseek", "foldseek"),
                                           ("Best sequence method", "sequence")]):
            vals, lo, hi, ns = [], [], [], []
            for t in TYPES:
                rt = rows[rows["type"] == t]
                if pick == "sequence":
                    rt = rt[rt["method"].isin(SEQUENCE)].sort_values("f1").tail(1)
                else:
                    rt = rt[rt["method"] == "foldseek"]
                if rt.empty:
                    vals.append(0); lo.append(0); hi.append(0); ns.append(0)
                    continue
                r = rt.iloc[0]
                vals.append(r["f1"]); lo.append(r["f1"] - r["f1_lo"])
                hi.append(r["f1_hi"] - r["f1"]); ns.append(int(r["n_evaluable"]))
            pos = [i + (k - 0.5) * 0.38 for i in x]
            ax.bar(pos, vals, 0.38, yerr=[lo, hi], capsize=3, label=label,
                   color=COLORS[pick])
        ax.set_xticks(list(x))
        ax.set_xticklabels([f"{TYPE_NAMES[t]}\nn={n}" for t, n in zip(TYPES, ns)])
        ax.set_title(title)
        ax.set_ylim(0, 1)
        ax.grid(axis="y", alpha=0.25)
    axes[0].set_ylabel("F1")
    axes[0].legend(loc="upper right")
    fig.suptitle(f"Bench {split} proteins, F1 with 95% bootstrap intervals")
    fig.tight_layout()
    fig.savefig(OUT / "uplift.png", dpi=200)
    plt.close(fig)


### Calibration ###

def plot_calibration(queries, predictions, truth, split="test"):
    ids = set(queries.loc[queries["set"].isin(["known", "bench"])
                          & (queries["split"] == split), "accession"])
    rec = []
    for r in predictions.itertuples(index=False):
        actual = truth.get(r.query, {}).get(r.type, set())
        if r.query in ids and actual:
            rec.append({"method": r.method, "score": r.score,
                        "correct": int(r.prediction in actual)})
    cal = pd.DataFrame(rec)
    if cal.empty:
        print("nothing to calibrate, skipping calibration.png")
        return
    bins = [0, 0.2, 0.4, 0.6, 0.8, 1.000001]
    fig, ax = plt.subplots(figsize=(7.5, 6))
    for method, g in cal.groupby("method"):
        g = g.assign(bin=pd.cut(g["score"], bins=bins, include_lowest=True))
        s = g.groupby("bin", observed=True).agg(mean_score=("score", "mean"),
                                                frac=("correct", "mean"),
                                                n=("correct", "size"))
        ax.plot(s["mean_score"], s["frac"], marker="o", label=f"{method} (n={len(g)})")
    ax.plot([0, 1], [0, 1], "k--", lw=1, label="Perfect calibration")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.set_xlabel("Calibrated score")
    ax.set_ylabel("Fraction of predicted labels that are correct")
    ax.set_title(f"Calibration on {split}, known and bench proteins, fitted on dev")
    ax.legend(); ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUT / "calibration.png", dpi=200)
    plt.close(fig)


### Dark set coverage ###

def plot_dark_coverage(queries, predictions):
    ids = set(queries.loc[(queries["set"] == "dark")
                          & (queries["sequence_dark"] == "yes"), "accession"])
    n = len(ids)
    seq = set(predictions.loc[predictions["query"].isin(ids)
                              & predictions["method"].isin(SEQUENCE), "query"])
    fs = set(predictions.loc[predictions["query"].isin(ids)
                             & (predictions["method"] == "foldseek"), "query"])
    fig, ax = plt.subplots(figsize=(8, 5))
    vals = [len(seq), len(fs)]
    bars = ax.bar(["Sequence baseline\n(DIAMOND + phmmer)", "Foldseek"], vals,
                  color=[COLORS["sequence"], COLORS["foldseek"]])
    ax.set_ylim(0, max(n, 1))
    ax.set_ylabel("Proteins with any transferred label")
    ax.set_title("Uncharacterised sequence dark proteins, label coverage")
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.1,
                f"{v}/{n}" if n else "N/A", ha="center")
    fig.text(0.5, 0.01, "Candidate coverage, these proteins have no truth to score",
             ha="center", fontsize=9)
    fig.tight_layout(rect=[0, 0.05, 1, 1])
    fig.savefig(OUT / "dark_coverage.png", dpi=200)
    plt.close(fig)


### Main ###

def main():
    ap = argparse.ArgumentParser(description="step 7 figures")
    ap.add_argument("--config", default="config/config.yaml")
    args = ap.parse_args()
    with open(args.config) as fh:
        ecfg = yaml.safe_load(fh).get("evaluate", {})

    OUT.mkdir(parents=True, exist_ok=True)
    queries = pd.read_csv(QUERIES, sep="\t", dtype=str).fillna("")
    predictions = pd.read_parquet(PREDICTIONS)
    truth = load_truth(TRUTH, ecfg.get("go_truth", "experimental"))

    plot_uplift(pd.read_csv(METRICS))
    plot_calibration(queries, predictions, truth)
    plot_dark_coverage(queries, predictions)
    for f in ["uplift.png", "calibration.png", "dark_coverage.png"]:
        print("saved", OUT / f)


if __name__ == "__main__":
    main()
