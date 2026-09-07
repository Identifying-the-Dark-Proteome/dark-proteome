##### Project banner and status #####

### What this does ###

# prints the banner and a status readout for the whole pipeline
# checks the tools, the data files, and which steps have run
# no network calls, safe to run whenever

### Usage ###

# python workflow/scripts/status.py
# add an alias so it runs on launch:
#   echo "alias dark='cd /path/to/dark-proteome && python workflow/scripts/status.py'" >> ~/.bashrc

### Notes ###

# colour is dropped when the output is not a terminal, so piping stays clean
# every check is a file test or a which, nothing here is slow


import csv
import math
import os
import shutil
import sys
from pathlib import Path


### Colour ###

TTY = sys.stdout.isatty() and os.environ.get("TERM") not in (None, "dumb")


def c(code, s):
    return f"\033[{code}m{s}\033[0m" if TTY else s


def dim(s):    return c("2", s)
def bold(s):   return c("1", s)
def cyan(s):   return c("38;5;44", s)
def blue(s):   return c("38;5;39", s)
def green(s):  return c("38;5;78", s)
def amber(s):  return c("38;5;215", s)
def grey(s):   return c("38;5;245", s)
def white(s):  return c("38;5;255", s)
def violet(s): return c("38;5;99", s)


### Banner ###

# solid block font, 6 rows, only the glyphs DARK PROTEOME needs
# widths vary, spacing is built into the glyphs so there is no gap to add
GLYPHS = {
    "D": ["\u2588\u2588\u2588\u2588\u2588\u2588\u2557 ", "\u2588\u2588\u2554\u2550\u2550\u2588\u2588\u2557", "\u2588\u2588\u2551  \u2588\u2588\u2551", "\u2588\u2588\u2551  \u2588\u2588\u2551", "\u2588\u2588\u2588\u2588\u2588\u2588\u2554\u255d", "\u255a\u2550\u2550\u2550\u2550\u2550\u255d "],
    "A": [" \u2588\u2588\u2588\u2588\u2588\u2557 ", "\u2588\u2588\u2554\u2550\u2550\u2588\u2588\u2557", "\u2588\u2588\u2588\u2588\u2588\u2588\u2588\u2551", "\u2588\u2588\u2554\u2550\u2550\u2588\u2588\u2551", "\u2588\u2588\u2551  \u2588\u2588\u2551", "\u255a\u2550\u255d  \u255a\u2550\u255d"],
    "R": ["\u2588\u2588\u2588\u2588\u2588\u2588\u2557 ", "\u2588\u2588\u2554\u2550\u2550\u2588\u2588\u2557", "\u2588\u2588\u2588\u2588\u2588\u2588\u2554\u255d", "\u2588\u2588\u2554\u2550\u2550\u2588\u2588\u2557", "\u2588\u2588\u2551  \u2588\u2588\u2551", "\u255a\u2550\u255d  \u255a\u2550\u255d"],
    "K": ["\u2588\u2588\u2557  \u2588\u2588\u2557", "\u2588\u2588\u2551 \u2588\u2588\u2554\u255d", "\u2588\u2588\u2588\u2588\u2588\u2554\u255d ", "\u2588\u2588\u2554\u2550\u2588\u2588\u2557 ", "\u2588\u2588\u2551  \u2588\u2588\u2557", "\u255a\u2550\u255d  \u255a\u2550\u255d"],
    "P": ["\u2588\u2588\u2588\u2588\u2588\u2588\u2557 ", "\u2588\u2588\u2554\u2550\u2550\u2588\u2588\u2557", "\u2588\u2588\u2588\u2588\u2588\u2588\u2554\u255d", "\u2588\u2588\u2554\u2550\u2550\u2550\u255d ", "\u2588\u2588\u2551     ", "\u255a\u2550\u255d     "],
    "O": [" \u2588\u2588\u2588\u2588\u2588\u2588\u2557 ", "\u2588\u2588\u2554\u2550\u2550\u2550\u2588\u2588\u2557", "\u2588\u2588\u2551   \u2588\u2588\u2551", "\u2588\u2588\u2551   \u2588\u2588\u2551", "\u255a\u2588\u2588\u2588\u2588\u2588\u2588\u2554\u255d", " \u255a\u2550\u2550\u2550\u2550\u2550\u255d "],
    "T": ["\u2588\u2588\u2588\u2588\u2588\u2588\u2588\u2588\u2557", "\u255a\u2550\u2550\u2588\u2588\u2554\u2550\u2550\u255d", "   \u2588\u2588\u2551   ", "   \u2588\u2588\u2551   ", "   \u2588\u2588\u2551   ", "   \u255a\u2550\u255d   "],
    "E": ["\u2588\u2588\u2588\u2588\u2588\u2588\u2588\u2557", "\u2588\u2588\u2554\u2550\u2550\u2550\u2550\u255d", "\u2588\u2588\u2588\u2588\u2588\u2557  ", "\u2588\u2588\u2554\u2550\u2550\u255d  ", "\u2588\u2588\u2588\u2588\u2588\u2588\u2588\u2557", "\u255a\u2550\u2550\u2550\u2550\u2550\u2550\u255d"],
    "M": ["\u2588\u2588\u2588\u2557   \u2588\u2588\u2588\u2557", "\u2588\u2588\u2588\u2588\u2557 \u2588\u2588\u2588\u2588\u2551", "\u2588\u2588\u2554\u2588\u2588\u2588\u2588\u2554\u2588\u2588\u2551", "\u2588\u2588\u2551\u255a\u2588\u2588\u2554\u255d\u2588\u2588\u2551", "\u2588\u2588\u2551 \u255a\u2550\u255d \u2588\u2588\u2551", "\u255a\u2550\u255d     \u255a\u2550\u255d"],
}

TOP = "DARK"
BOTTOM = "PROTEOME"
TAGLINE = "Uncovering the hidden world of proteins"

SUBTITLE = [
    "BIOT 670i Capstone in Bioinformatics, Fall 2026",
    "Dr. Wolfgang Rumpf",
    "Tyler Maire, Matt Kubit, Crystal Canales, Roxana Mobini",
]



def word(s):
    rows = [""] * 6
    for ch in s:
        for i in range(6):
            rows[i] += GLYPHS[ch][i]
    return rows


def banner():
    top, bottom = word(TOP), word(BOTTOM)
    width = max(max(len(l) for l in bottom),
                max(len(s) for s in SUBTITLE + [TAGLINE]))

    # narrow terminals get plain text instead of a mangled wrap
    if shutil.get_terminal_size((80, 20)).columns < width + 4:
        print(f"\n  {bold(white(TOP))} {bold(violet(BOTTOM))}")
        print(f"  {grey(TAGLINE)}\n")
        for s in SUBTITLE:
            print(f"  {dim(s)}")
        print()
        return

    # centre the top word over the bottom one as a block, not line by line
    lead = " " * ((width - max(len(l) for l in top)) // 2)

    print()
    for l in top:
        print("  " + white(lead + l))
    for l in bottom:
        print("  " + violet(l))
    print()
    print("  " + grey(TAGLINE.center(width)))
    print()
    for s in SUBTITLE:
        print("  " + dim(s.center(width)))
    print()


### Checks ###

TOOLS = ["mmseqs", "foldseek", "diamond", "hmmscan", "python"]

STEPS = [
    ("1", "Get the data", "resources/reference/labels.tsv"),
    ("2", "Cluster the reference", "results/clusters.tsv"),
    ("3", "Build the query set", "reports/metrics/manifest.tsv"),
    ("4", "Structures and search", "results/foldseek_hits.m8"),
    ("5", "Mask", "results/hits_masked.parquet"),
    ("6", "Transfer labels", "results/predictions.parquet"),
    ("7", "Evaluate", "reports/metrics/metrics.csv"),
]

OWNER = {"1": "role 1", "2": "role 1", "3": "role 1", "4": "role 2",
         "5": "role 3", "6": "role 3", "7": "role 4"}


def rule(label=""):
    width = min(shutil.get_terminal_size((78, 20)).columns, 78)
    if label:
        print(grey("─" * 2 + " ") + bold(label) + " "
              + grey("─" * max(width - len(label) - 5, 0)))
    else:
        print(grey("─" * width))


def human(n):
    for unit in ("B", "K", "M", "G"):
        if n < 1024:
            return f"{n:.0f}{unit}"
        n /= 1024
    return f"{n:.0f}T"


def size_of(p):
    p = Path(p)
    if p.is_file():
        return human(p.stat().st_size)
    if p.is_dir():
        return human(sum(f.stat().st_size for f in p.rglob("*") if f.is_file()))
    return ""


def count_lines(p):
    try:
        with open(p, encoding="utf-8", errors="ignore") as fh:
            return sum(1 for _ in fh) - 1
    except OSError:
        return 0


### Sections ###

def show_env():
    rule("environment")
    env = os.environ.get("CONDA_DEFAULT_ENV", "")
    if env == "dark-proteome":
        print(f"  {green('ok')}    conda env {bold(env)}")
    else:
        print(f"  {amber('!!')}    conda env is {bold(env or 'none')}, "
              f"run {bold('conda activate dark-proteome')}")

    missing = []
    for t in TOOLS:
        where = shutil.which(t)
        if where:
            print(f"  {green('ok')}    {t:10} {dim(where)}")
        else:
            missing.append(t)
            print(f"  {amber('--')}    {t:10} {amber('not on PATH')}")
    if missing:
        print(f"\n  {amber('these have no windows build, use WSL2')}")
    print()


def show_steps():
    rule("pipeline")
    for num, name, marker in STEPS:
        done = Path(marker).exists()
        mark = green("[x]") if done else grey("[ ]")
        note = dim(size_of(marker)) if done else grey(f"waiting on {OWNER[num]}")
        print(f"  {mark} {grey(num)}  {name:26} {note}")
    print()


def show_data():
    rule("data")
    items = [
        ("reference proteins", "resources/reference/labels.tsv", True),
        ("clusters", "results/clusters.tsv", True),
        ("query models", "resources/queries/models", False),
        ("diamond db", "results/reference.dmnd", False),
        ("foldseek db", "resources/foldseek_db", False),
    ]
    for label, path, counted in items:
        p = Path(path)
        if not p.exists():
            print(f"  {grey('-')}  {label:20} {grey('not built')}")
            continue
        if counted:
            print(f"  {green('*')}  {label:20} {bold(f'{count_lines(p):,}'):>12} "
                  f"{dim(size_of(p))}")
        elif p.is_dir():
            n = len(list(p.iterdir()))
            print(f"  {green('*')}  {label:20} {bold(f'{n:,} files'):>12} "
                  f"{dim(size_of(p))}")
        else:
            print(f"  {green('*')}  {label:20} {dim(size_of(p)):>12}")
    print()


def show_queries():
    q = Path("resources/queries/queries.tsv")
    if not q.exists():
        return
    with open(q, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        return

    rule("query set")
    for which in ("known", "dark"):
        sub = [r for r in rows if r.get("set") == which]
        if not sub:
            continue
        folded = sum(1 for r in sub if r.get("structure_class") == "folded")
        bits = [f"{len(sub)} proteins", f"{folded} folded"]
        if any("sequence_dark" in r for r in sub):
            d = sum(1 for r in sub if r.get("sequence_dark") == "yes")
            bits.append(f"{d} sequence dark")
        orgs = len({r.get("cluster_id") for r in sub if r.get("cluster_id")})
        if orgs:
            bits.append(f"{orgs} clusters")
        colour = blue if which == "known" else amber
        print(f"  {colour(which):22} {dim('  '.join(bits))}")
    print()


def show_next():
    for num, name, marker in STEPS:
        if not Path(marker).exists():
            rule()
            print(f"  next  {bold(f'step {num}, {name}')} {grey(f'({OWNER[num]})')}")
            return
    rule()
    print(f"  {green('all seven steps have output')}")


### Main ###

def main():
    banner()
    show_env()
    show_steps()
    show_data()
    show_queries()
    show_next()
    print()


if __name__ == "__main__":
    main()
