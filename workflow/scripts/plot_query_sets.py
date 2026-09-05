##### Query set figures #####

### What this does ###

# describes the benchmark before any searching happens
# three figures, all from files step 1 already wrote
#   query_set_plddt.png       structure confidence, known vs dark
#   query_set_annotation.png  experimental GO terms, known vs dark
#   dark_pool_plddt.png       how much of the human dark proteome is disordered

### Usage ###

# python workflow/scripts/plot_query_sets.py

### Notes ###

# these characterise the query set, they are not results
# results figures belong to role 4 in step 7
# the third figure is a survey of human uncharacterised proteins, it is NOT
# a description of our dark set, our set is all folded by construction
# it is kept because the folded to disordered ratio is worth reporting
# dark_pool.tsv is optional, that figure is skipped if it is missing


import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


### Settings ###

KNOWN_C = "#2c6fb5"
DARK_C = "#c0522a"
CUTOFF = 70


### Load ###

def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def jitter(n, spread=0.09):
    # seeded, so the figure is identical every rerun
    # without this, points at the same value stack and you cannot count them
    return np.random.default_rng(670).uniform(-spread, spread, n)


### Figures ###

def strip_plot(ax, groups, value, ylabel, logish=False):
    for x, (label, rows, colour) in enumerate(groups):
        vals = [float(r[value]) for r in rows if r[value] != ""]
        xs = [x + j for j in jitter(len(vals))]
        ax.scatter(xs, vals, s=70, c=colour, alpha=0.8,
                   edgecolors="white", linewidths=1.2, zorder=3, label=label)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g[0] for g in groups])
    ax.set_xlim(-0.55, len(groups) - 0.45)
    ax.set_ylabel(ylabel)
    ax.grid(axis="y", alpha=0.25, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if logish:
        # symlog keeps zero visible where a log axis would drop it
        # the bottom clamp kills the negative half, there is no -1 GO term
        ax.set_yscale("symlog", linthresh=1)
        top = max(float(r[value]) for _, rows, _ in groups
                  for r in rows if r[value] != "")
        ax.set_ylim(-0.25, top * 1.6)


def split_sets(queries):
    return ([r for r in queries if r["set"] == "known"],
            [r for r in queries if r["set"] == "dark"])


def fig_plddt(queries, out):
    known, dark = split_sets(queries)
    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    strip_plot(ax, [("Known", known, KNOWN_C), ("Dark", dark, DARK_C)],
               "mean_plddt", "Mean pLDDT")
    ax.axhline(CUTOFF, ls="--", lw=1, c="#888", zorder=1)
    ax.text(-0.5, CUTOFF + 2, f"pLDDT {CUTOFF}", fontsize=8, c="#666")
    ax.set_ylim(0, 105)
    ax.set_title("Structure confidence by query set", fontsize=11)
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)


def fig_annotation(queries, out):
    known, dark = split_sets(queries)
    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    strip_plot(ax, [("Known", known, KNOWN_C), ("Dark", dark, DARK_C)],
               "n_go_experimental", "GO terms with experimental evidence",
               logish=True)
    ax.set_title("Experimental annotation by query set", fontsize=11)
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)


def fig_pool(pool, out):
    # a survey, not our query set, see the note at the top of this file
    vals = [float(r["mean_plddt"]) for r in pool]
    folded = sum(1 for v in vals if v >= CUTOFF)

    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    ax.hist([v for v in vals if v < CUTOFF], bins=range(0, 105, 5),
            color=DARK_C, alpha=0.85, label=f"disordered ({len(vals) - folded})")
    ax.hist([v for v in vals if v >= CUTOFF], bins=range(0, 105, 5),
            color=KNOWN_C, alpha=0.85, label=f"folded ({folded})")
    ax.axvline(CUTOFF, ls="--", lw=1, c="#444")
    ax.set_xlabel("Mean pLDDT")
    ax.set_ylabel("Uncharacterized proteins")
    pct = 100 * (len(vals) - folded) / len(vals)
    ax.set_title(f"Human uncharacterized proteins: {pct:.0f}% disordered "
                 f"at pLDDT {CUTOFF}", fontsize=10)

    # the distribution is a continuum, not two groups, so say what the
    # cutoff costs us rather than quoting one percentage as if it were fixed
    alt = "  ".join(f"{c}: {100 * sum(1 for v in vals if v < c) / len(vals):.0f}%"
                    for c in (60, 70, 80))
    ax.annotate(f"survey of {len(vals)} candidates   disordered at cutoff   {alt}",
                xy=(0.5, -0.22), xycoords="axes fraction", ha="center",
                fontsize=8, color="#666")
    ax.legend(frameon=False, fontsize=9)
    ax.grid(axis="y", alpha=0.25)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(out, dpi=200)
    plt.close(fig)


### Main ###

def main():
    ap = argparse.ArgumentParser(description="figures describing the query sets")
    ap.add_argument("--queries", default="resources/queries/queries.tsv")
    ap.add_argument("--pool", default="resources/queries/dark_pool.tsv")
    ap.add_argument("--outdir", default="reports/figures")
    args = ap.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    queries = read_tsv(args.queries)
    fig_plddt(queries, out / "query_set_plddt.png")
    fig_annotation(queries, out / "query_set_annotation.png")
    print(f"wrote query_set_plddt.png and query_set_annotation.png to {out}")

    if Path(args.pool).exists():
        fig_pool(read_tsv(args.pool), out / "dark_pool_plddt.png")
        print(f"wrote dark_pool_plddt.png to {out}")
        print("that one is a survey of human uncharacterised proteins,")
        print("not a description of our dark set, label it that way in the report")
    else:
        print(f"{args.pool} not found, pool figure skipped")


if __name__ == "__main__":
    main()
