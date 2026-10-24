##### Step 1c - Select the benchmark set #####

### What this does ###

# picks the bench set, well studied swiss-prot proteins step 7 scores at scale
# the 12 known controls are too few to say anything, the brief wants a benchmark
# where known annotations are hidden and a sequence dark subset with truth labels
# the dark set cannot be that subset, it has no truth labels
# so bench is sampled from the reference, run through the same mask as everything
# else, and step 7 calls a bench protein sequence dark when masked diamond and
# phmmer find nothing for it. those are the proteins the headline is measured on

### Usage ###

# python workflow/scripts/select_benchmark.py --config config/config.yaml
# python workflow/scripts/select_benchmark.py --config config/config.yaml --preview
# python workflow/scripts/select_benchmark.py --config config/config.yaml --enrich

### Selection rule ###

# reference proteins with GO terms and a length inside benchmark.length
# at most one protein per frozen cluster, so the set is not one big family
# split into strata by cluster size, singleton, small and large
# singletons are over sampled. after the cluster mask a big family still leaves
# remote homologs for diamond to find, a singleton is far more likely to come out
# sequence dark, and the sequence dark subset is where the headline lives
# clusters and members are drawn in a seeded order, benchmark.seed
# each candidate is then checked against uniprot and alphafold, in that order,
# and kept only with benchmark.min_go_experimental experimental GO terms and an
# alphafold model at benchmark.min_plddt or above
# the 24 query_sets proteins are excluded

### Dark enrichment, --enrich ###

# the first 200 gave only 28 sequence dark proteins, too few for tight intervals
# and too few in dev to tune anything on
# --enrich adds proteins pre screened to be sequence dark, source dark_enriched
#   draws benchmark.enrich.pool candidates from clusters the bench does not use,
#   clusters of at most benchmark.enrich.max_cluster members, seeded
#   runs masked diamond on them, the same screen step 3 runs, and keeps the ones
#   with no hit outside their own cluster
#   checks those against uniprot and alphafold like the main selection
# -k is max_cluster + 1, so a query with no hit outside its cluster returned all
# its hits, and the screen is exact without a huge output
# step 7 scores the sequence dark subset on every bench protein, and the all and
# sequence found subsets on the random 200 only, so enrichment cannot skew those
# in the first 200, 28 of 34 diamond dark proteins were still dark after phmmer

### Notes ###

# writes config/benchmark.tsv, commit it, fetch_queries reads it as the bench set
# run once, the list is then fixed like the other query sets
# needs network, uniprot and alphafold apis, a few minutes for 200
# reading labels.tsv needs step 1b, reading the clusters needs the frozen file


import argparse
import csv
import gzip
import random
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).parent))
import schema
from fetch_queries import ALPHAFOLD, PAUSE, UNIPROT, get_json


### Settings ###

COLUMNS = ["accession", "source", "stratum", "cluster_id", "cluster_size", "length",
           "mean_plddt", "n_go_experimental"]


### Helpers ###

def stratum_of(size, small_max):
    if size == 1:
        return "singleton"
    return "small" if size <= small_max else "large"


def read_clusters(path):
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        next(fh)
        return dict(line.rstrip("\n").split("\t") for line in fh if line.strip())


### Candidates ###

def candidates(labels_path, cluster_of, bcfg, exclude, rng):
    # one shuffled queue per stratum, one protein per cluster
    sizes = Counter(cluster_of.values())
    lo, hi = bcfg["length"]
    eligible = defaultdict(list)
    with open(labels_path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            acc = r["accession"]
            if acc in exclude or acc not in cluster_of or not r["go_terms"]:
                continue
            if not lo <= int(r["length"] or 0) <= hi:
                continue
            eligible[cluster_of[acc]].append((acc, int(r["length"])))

    queues = defaultdict(list)
    for cid in sorted(eligible):
        members = sorted(eligible[cid])
        s = stratum_of(sizes[cid], bcfg["small_max"])
        queues[s].append((cid, sizes[cid], members))
    for s in queues:
        rng.shuffle(queues[s])
        queues[s] = [(cid, n, rng.choice(m)) for cid, n, m in queues[s]]
    return queues


### Checks ###

def check(acc, bcfg):
    # experimental GO first, it rejects more and the call is cheaper
    entry = get_json(UNIPROT.format(acc=acc))
    if entry is None:
        return None, "not in uniprot"
    n_exp = schema.count_experimental(schema.from_json_entry(entry)["go_evidence"])
    if n_exp < bcfg["min_go_experimental"]:
        return None, "no experimental GO"
    meta = get_json(ALPHAFOLD.format(acc=acc))
    if not meta:
        return None, "no alphafold model"
    plddt = meta[0].get("globalMetricValue")
    if plddt is None or float(plddt) < bcfg["min_plddt"]:
        return None, "low pLDDT"
    return {"mean_plddt": round(float(plddt), 2), "n_go_experimental": n_exp}, "kept"


### Enrich ###

def read_bench(path):
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for r in rows:
        r.setdefault("source", "random")
        r["source"] = r["source"] or "random"
    return rows


def write_bench(rows, path):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: r["accession"]))


def write_candidates(reference, accs, path):
    # pull the candidate sequences out of the reference fasta
    keep, n = set(accs), 0
    with open(reference, encoding="utf-8") as src, open(path, "w", newline="\n") as dst:
        on = False
        for line in src:
            if line.startswith(">"):
                on = line[1:].split()[0] in keep
                n += on
            if on:
                dst.write(line)
    return n


def screen(fasta, dmnd, out, evalue, k, threads):
    if shutil.which("diamond") is None:
        print("diamond not on PATH, activate the conda env")
        sys.exit(1)
    subprocess.run(["diamond", "blastp", "-q", str(fasta), "-d", str(dmnd), "-o", str(out),
                    "--very-sensitive", "-e", str(evalue), "-k", str(k),
                    "--outfmt", "6", "qseqid", "sseqid",
                    "--threads", str(threads), "--quiet"], check=True)
    hits = defaultdict(set)
    with open(out, encoding="utf-8") as fh:
        for line in fh:
            q, t = line.rstrip("\n").split("\t")[:2]
            hits[q].add(t)
    return hits


def enrich(cfg, args):
    bcfg = cfg["benchmark"]
    ecfg = bcfg["enrich"]
    out = Path(bcfg["accessions"])
    if not out.exists():
        print(f"{out} not found, run the main selection first")
        sys.exit(1)
    bench = read_bench(out)
    if any(r["source"] == "dark_enriched" for r in bench):
        print(f"{out} already has dark_enriched rows, enrichment runs once")
        sys.exit(1)

    cluster_of = read_clusters(cfg["cluster"]["frozen"])
    sizes = Counter(cluster_of.values())
    qs = cfg["query_sets"]
    exclude = set(qs["known"]) | set(qs["dark"]["accessions"]) | {r["accession"] for r in bench}
    used = {cluster_of[a] for a in exclude if a in cluster_of}
    max_cluster = ecfg["max_cluster"]

    ### Candidate pool ###

    lo, hi = bcfg["length"]
    eligible = defaultdict(list)
    with open(args.labels, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            acc = r["accession"]
            cid = cluster_of.get(acc)
            if cid is None or cid in used or sizes[cid] > max_cluster:
                continue
            if not r["go_terms"] or not lo <= int(r["length"] or 0) <= hi:
                continue
            eligible[cid].append((acc, int(r["length"])))

    rng = random.Random(f"{bcfg['seed']}-enrich")
    clusters = sorted(eligible)
    rng.shuffle(clusters)
    pool = [(cid, rng.choice(sorted(eligible[cid]))) for cid in clusters[:ecfg["pool"]]]
    print(f"eligible clusters {len(clusters)}, screening {len(pool)}")

    ### Masked diamond screen ###

    work = Path("results/enrich")
    work.mkdir(parents=True, exist_ok=True)
    n = write_candidates(args.reference, [a for _, (a, _) in pool], work / "candidates.fasta")
    print(f"wrote {n} candidate sequences, running diamond")
    threads = args.threads or cfg.get("threads", 4)
    hits = screen(work / "candidates.fasta", args.dmnd, work / "screen.m8",
                  cfg["search"]["diamond"]["evalue"], max_cluster + 1, threads)

    dark, rate = [], defaultdict(lambda: [0, 0])
    for cid, (acc, length) in pool:
        s = stratum_of(sizes[cid], bcfg["small_max"])
        outside = [t for t in hits.get(acc, ()) if cluster_of.get(t) != cid]
        rate[s][1] += 1
        if not outside:
            rate[s][0] += 1
            dark.append((cid, acc, length, s))
    print("diamond dark after the cluster mask, by stratum")
    for s in ("singleton", "small", "large"):
        d, t = rate[s]
        if t:
            print(f"  {s:9} {d:>4}/{t:<5} {100 * d / t:.0f}%")

    ### Uniprot and alphafold checks ###

    want = ecfg["n"]
    kept, why = [], Counter()
    for cid, acc, length, s in dark:
        if len(kept) == want:
            break
        info, reason = check(acc, bcfg)
        why[reason] += 1
        if info:
            kept.append({"accession": acc, "source": "dark_enriched", "stratum": s,
                         "cluster_id": cid, "cluster_size": sizes[cid],
                         "length": length, **info})
            print(f"  {len(kept):>3}/{want}  {acc}  {s}")
        time.sleep(PAUSE)
    if len(kept) < want:
        print(f"only {len(kept)} of {want}, raise benchmark.enrich.pool and rerun")

    write_bench(bench + kept, out)
    print(f"\nadded {len(kept)} dark_enriched proteins, {out} now has {len(bench) + len(kept)}")
    print("  " + ", ".join(f"{r} {v}" for r, v in sorted(why.items())))


### Main ###

def main():
    ap = argparse.ArgumentParser(description="select the bench set")
    ap.add_argument("--config", required=True)
    ap.add_argument("--labels", default="resources/reference/labels.tsv")
    ap.add_argument("--preview", action="store_true",
                    help="count eligible clusters per stratum and stop")
    ap.add_argument("--enrich", action="store_true",
                    help="add pre screened sequence dark proteins to the bench set")
    ap.add_argument("--reference", default="resources/reference/proteome.fasta")
    ap.add_argument("--dmnd", default="results/reference.dmnd")
    ap.add_argument("--threads", type=int, help="overrides threads in config")
    args = ap.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    bcfg = cfg["benchmark"]
    out = Path(bcfg["accessions"])
    if args.enrich:
        enrich(cfg, args)
        return
    if out.exists() and not args.preview:
        print(f"{out} exists, the bench set is fixed. delete it on purpose to reselect")
        sys.exit(1)

    qs = cfg["query_sets"]
    exclude = set(qs["known"]) | set(qs["dark"]["accessions"])
    cluster_of = read_clusters(cfg["cluster"]["frozen"])
    rng = random.Random(bcfg["seed"])
    queues = candidates(args.labels, cluster_of, bcfg, exclude, rng)

    quota = {s: round(bcfg["n"] * f) for s, f in bcfg["strata"].items()}
    print("eligible clusters " + "  ".join(f"{s} {len(queues[s])}" for s in quota))
    print("quota             " + "  ".join(f"{s} {quota[s]}" for s in quota))
    if args.preview:
        return

    ### Walk the queues ###

    kept, why = [], Counter()
    for s, want in quota.items():
        got = 0
        for cid, size, (acc, length) in queues[s]:
            if got == want:
                break
            info, reason = check(acc, bcfg)
            why[(s, reason)] += 1
            if info:
                kept.append({"accession": acc, "source": "random", "stratum": s,
                             "cluster_id": cid,
                             "cluster_size": size, "length": length, **info})
                got += 1
                print(f"  {s:9} {got:>3}/{want}  {acc}")
            time.sleep(PAUSE)
        if got < want:
            print(f"  {s}: only {got} of {want}, ran out of candidates")

    ### Write ###

    out.parent.mkdir(parents=True, exist_ok=True)
    write_bench(kept, out)

    ### Summary ###

    print(f"\n{len(kept)} proteins written to {out}, commit it")
    for s in quota:
        tried = sum(v for (st, _), v in why.items() if st == s)
        reasons = ", ".join(f"{r} {v}" for (st, r), v in sorted(why.items()) if st == s)
        print(f"  {s:9} tried {tried:>4}  {reasons}")


if __name__ == "__main__":
    main()
