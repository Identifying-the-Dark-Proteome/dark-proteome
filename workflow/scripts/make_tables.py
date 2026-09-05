##### Query set tables #####

### What this does ###

# two tables describing the benchmark, written as tsv and markdown
#   table1_summary       one row per set, goes in the methods section
#   table2_query_set     one row per protein, goes in the appendix
# markdown so it can be pasted straight into the report or the readme

### Usage ###

# python workflow/scripts/make_tables.py

### Why the pfam column matters ###

# uncharacterised means nobody assigned a function
# it does not mean sequence search finds nothing
# a dark protein carrying a pfam domain is not sequence dark, hmmer will hit it
# the script warns if any turn up, check before trusting the dark set


import argparse
import csv
from pathlib import Path
from statistics import median


### Helpers ###

def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def short_organism(name):
    # Homo sapiens -> H. sapiens
    parts = name.split()
    return f"{parts[0][0]}. {parts[1]}" if len(parts) > 1 else name


def truncate(s, n=34):
    return s if len(s) <= n else s[:n - 1] + "\u2026"


def dash(s):
    return s if s else "\u2013"


def count(items):
    return sum(1 for x in items if x)


def write_both(rows, columns, stem, outdir, aligns=None):
    # tsv for machines, markdown for the report
    tsv = outdir / f"{stem}.tsv"
    with open(tsv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, delimiter="\t",
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    aligns = aligns or ["---"] * len(columns)
    md = outdir / f"{stem}.md"
    with open(md, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("| " + " | ".join(columns) + " |\n")
        fh.write("|" + "|".join(aligns) + "|\n")
        for r in rows:
            fh.write("| " + " | ".join(str(r.get(c, "")) for c in columns) + " |\n")
    return tsv, md


### Table 1 - summary ###

def summary_table(queries, labels):
    by_acc = {r["accession"]: r for r in labels}
    rows = []
    for which in ("known", "dark"):
        q = [r for r in queries if r["set"] == which]
        lab = [by_acc[r["accession"]] for r in q if r["accession"] in by_acc]
        plddt = [float(r["mean_plddt"]) for r in q if r["mean_plddt"] != ""]
        exp = [int(r["n_go_experimental"]) for r in q]
        rows.append({
            "Set": which,
            "n": len(q),
            "Median length": int(median(int(r["length"]) for r in lab)) if lab else "",
            "Median pLDDT": round(median(plddt), 1) if plddt else "",
            "Folded": sum(1 for r in q if r["structure_class"] == "folded"),
            "Disordered": sum(1 for r in q if r["structure_class"] == "disordered"),
            "With EC": count(r["ec"] for r in lab),
            "With Pfam": count(r["pfam"] for r in lab),
            "Median exp. GO": int(median(exp)) if exp else "",
            "Scoreable": "yes" if which == "known" else "no",
        })
    return rows


### Table 2 - per protein ###

def query_table(queries, labels):
    by_acc = {r["accession"]: r for r in labels}
    rows = []
    for q in queries:
        lab = by_acc.get(q["accession"], {})
        rows.append({
            "Accession": q["accession"],
            "Set": q["set"],
            "Protein": truncate(lab.get("name", "")),
            "Organism": short_organism(lab.get("organism", "")),
            "Length": lab.get("length", ""),
            "EC": dash(lab.get("ec", "")),
            "Pfam": dash(lab.get("pfam", "")),
            "Exp. GO": q["n_go_experimental"],
            "pLDDT": q["mean_plddt"],
            "Structure": q["structure_class"],
        })
    return rows


### Main ###

def main():
    ap = argparse.ArgumentParser(description="tables describing the query sets")
    ap.add_argument("--queries", default="resources/queries/queries.tsv")
    ap.add_argument("--labels", default="resources/queries/labels.tsv")
    ap.add_argument("--outdir", default="reports/metrics")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    queries = read_tsv(args.queries)
    labels = read_tsv(args.labels)

    s = summary_table(queries, labels)
    write_both(s, list(s[0]), "table1_summary", outdir)

    q = query_table(queries, labels)
    write_both(q, list(q[0]), "table2_query_set", outdir)
    print(f"wrote table1_summary and table2_query_set to {outdir}")

    ### Validity check ###

    by_acc = {r["accession"]: r for r in labels}
    flagged = [r["accession"] for r in queries
               if r["set"] == "dark" and by_acc.get(r["accession"], {}).get("pfam")]
    print()
    if flagged:
        print(f"WARNING {len(flagged)} dark proteins carry a pfam domain:")
        for acc in flagged:
            print(f"  {acc}  {by_acc[acc]['pfam']}")
        print("these are not sequence dark, hmmer will hit the domain")
        print("either drop them or report them separately, they are a different case")
    else:
        print("no dark protein carries a pfam domain, the set is sequence dark")


if __name__ == "__main__":
    main()
