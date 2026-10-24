##### Step 3 - Build the query set #####

### What this does ###

# joins the queries to their clusters
# screens each one with diamond to find out whether it is really sequence dark
# assigns the dev and test split
# freezes the whole thing with md5 hashes

### Usage ###

# python workflow/scripts/build_queries.py --config config/config.yaml
# python workflow/scripts/build_queries.py --config config/config.yaml --screen-only

### Why diamond runs here ###

# sequence dark means sequence search fails after the query's homologs are removed
# that needs a search, and step 4 has not run yet
# so we search the full reference once and then throw away every hit that shares
# the query's cluster, which gives the same answer as masking
# the diamond database is left in results/ for role 2 to reuse in step 4

### Notes ###

# needs diamond on PATH, linux or WSL2
# -k has to exceed the largest cluster or a big family masks out every hit
# and the query looks dark when it is not
# the split is seeded, rerunning gives the same answer
# once this has run the query set is frozen, rebuilding it changes every result


import argparse
import csv
import hashlib
import random
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

import yaml


### Settings ###

FIELDS = "qseqid sseqid pident length evalue bitscore"


### Helpers ###

def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(rows, path, columns):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, delimiter="\t",
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


### Diamond ###

def need(tool):
    if shutil.which(tool) is None:
        print(f"{tool} not found on PATH")
        print("no native windows build, run this under WSL2")
        sys.exit(1)


def diamond_screen(reference, queries, outdir, evalue, max_targets, threads):
    need("diamond")
    db = outdir / "reference.dmnd"
    hits = outdir / "dark_screen.m8"

    if not db.exists():
        print("building the diamond database, a few minutes")
        subprocess.run(["diamond", "makedb", "--in", str(reference),
                        "-d", str(db.with_suffix("")), "--threads", str(threads),
                        "--quiet"], check=True)
    else:
        print(f"reusing {db}")

    print(f"searching {queries.name} against the reference")
    subprocess.run(["diamond", "blastp", "-q", str(queries), "-d", str(db),
                    "-o", str(hits), "--very-sensitive", "-e", str(evalue),
                    "-k", str(max_targets), "--outfmt", "6", *FIELDS.split(),
                    "--threads", str(threads), "--quiet"], check=True)
    return hits


def load_hits(path):
    by_query = defaultdict(list)
    with open(path, newline="", encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            by_query[f[0]].append({"target": f[1], "pident": float(f[2]),
                                   "evalue": float(f[4]), "bits": float(f[5])})
    return by_query


### Bench ###

def bench_sources(path):
    # accession -> random or dark_enriched, files from before enrichment are all random
    if not path.exists():
        return {}
    return {r["accession"]: r.get("source") or "random" for r in read_tsv(path)}


### Freeze ###

def check_freeze(rows, freeze, refreeze):
    # manifest.tsv is this run, freeze.tsv is the committed answer
    # they are separate files because snakemake deletes a rule's outputs before it runs
    if refreeze or not freeze.exists():
        write_tsv(rows, freeze, ["file", "md5"])
        why = "--refreeze" if refreeze else "no freeze yet"
        print(f"\n{why}, wrote {freeze}, commit it and tell the group")
        return True
    want = {r["file"]: r["md5"] for r in read_tsv(freeze)}
    got = {r["file"]: r["md5"] for r in rows}
    bad = sorted(f for f in set(want) | set(got) if want.get(f) != got.get(f))
    if not bad:
        print(f"\nmatches the freeze in {freeze}")
        return True
    print(f"\nFREEZE BROKEN, these differ from {freeze}:")
    for f in bad:
        print(f"  {f}  frozen {want.get(f, '-')}  this run {got.get(f, '-')}")
    print("if the change is on purpose, rerun build_queries.py with --refreeze")
    return False


### Main ###

def main():
    ap = argparse.ArgumentParser(description="build and freeze the query set")
    ap.add_argument("--config", required=True)
    ap.add_argument("--queries", default="resources/queries/queries.tsv")
    ap.add_argument("--fasta", default="resources/queries/queries.fasta")
    ap.add_argument("--reference", default="resources/reference/proteome.fasta")
    ap.add_argument("--clusters", default="results/clusters.tsv")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--metrics", default="reports/metrics")
    ap.add_argument("--screen-only", action="store_true",
                    help="rerun the analysis on an existing dark_screen.m8")
    ap.add_argument("--refreeze", action="store_true",
                    help="accept this run's md5s as the new freeze")
    args = ap.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    evalue = cfg["search"]["diamond"]["evalue"]
    threads = cfg.get("threads", 4)

    queries = read_tsv(args.queries)

    ### Cluster membership ###

    cluster_of, sizes = {}, Counter()
    for r in read_tsv(args.clusters):
        cluster_of[r["accession"]] = r["cluster_id"]
        sizes[r["cluster_id"]] += 1

    missing = [q["accession"] for q in queries if q["accession"] not in cluster_of]
    if missing:
        print(f"not in the reference, cannot be masked: {' '.join(missing)}")
        print("every query should be in reviewed swiss-prot, check the fasta headers")

    # -k must clear the biggest cluster or masking eats every hit
    # config sets the cap, the same one step 4 uses, the cluster floor only raises it
    floor = max(sizes.values(), default=0) + 500
    max_targets = max(int(cfg["search"]["diamond"]["max_target_seqs"]), floor)

    ### Screen ###

    hits_path = outdir / "dark_screen.m8"
    if not args.screen_only:
        hits_path = diamond_screen(Path(args.reference), Path(args.fasta),
                                   outdir, evalue, max_targets, threads)
    if not hits_path.exists():
        print(f"{hits_path} not found, run without --screen-only first")
        sys.exit(1)
    by_query = load_hits(hits_path)

    ### Split ###

    # seeded and sorted first, so the split is identical on every machine
    rng = random.Random(cfg["queries"]["seed"])
    known = sorted(q["accession"] for q in queries if q["set"] == "known")
    rng.shuffle(known)
    n_dev = round(len(known) * cfg["queries"]["dev_fraction"])
    dev = set(known[:n_dev])

    # bench gets its own rng so adding it leaves the known split untouched
    # split inside each cluster size stratum so dev and test both get singletons
    # dark_enriched proteins get a second rng, so adding them leaves the random
    # 200's split exactly as it was
    source = bench_sources(Path(cfg["benchmark"]["accessions"]))
    small_max = cfg["benchmark"]["small_max"]
    for src, seed in (("random", cfg["benchmark"]["seed"]),
                      ("dark_enriched", f"{cfg['benchmark']['seed']}-enrich")):
        rng_bench = random.Random(seed)
        strata = defaultdict(list)
        for q in sorted(queries, key=lambda q: q["accession"]):
            if q["set"] == "bench" and source.get(q["accession"], "random") == src:
                n = sizes.get(cluster_of.get(q["accession"], ""), 0)
                strata["singleton" if n == 1 else "small" if n <= small_max
                       else "large"].append(q["accession"])
        for s in sorted(strata):
            accs = strata[s]
            rng_bench.shuffle(accs)
            dev |= set(accs[:round(len(accs) * cfg["queries"]["dev_fraction"])])

    ### Per query ###

    for q in queries:
        acc = q["accession"]
        cid = cluster_of.get(acc, "")
        raw = by_query.get(acc, [])

        # drop the query itself and anything sharing its cluster
        # this is the same removal step 5 applies, done early
        kept = [h for h in raw
                if h["target"] != acc and cluster_of.get(h["target"]) != cid]
        best = min(kept, key=lambda h: h["evalue"]) if kept else None

        q["cluster_id"] = cid
        q["cluster_size"] = sizes.get(cid, 0)
        q["n_hits_raw"] = len(raw)
        q["n_hits_masked"] = len(kept)
        q["best_evalue_masked"] = f"{best['evalue']:.2e}" if best else ""
        q["best_hit_masked"] = best["target"] if best else ""
        q["best_pident_masked"] = f"{best['pident']:.1f}" if best else ""
        # nothing survives the mask above threshold, so sequence search has failed
        q["sequence_dark"] = "yes" if best is None else "no"
        q["split"] = ("dev" if acc in dev else "test") if q["set"] != "dark" else ""

    columns = ["accession", "set", "split", "has_model", "mean_plddt",
               "n_go_experimental", "structure_class", "scoreable",
               "cluster_id", "cluster_size", "n_hits_raw", "n_hits_masked",
               "best_evalue_masked", "best_pident_masked", "best_hit_masked",
               "sequence_dark"]
    write_tsv(queries, Path(args.queries), columns)

    ### Freeze ###

    metrics = Path(args.metrics)
    metrics.mkdir(parents=True, exist_ok=True)
    frozen = [Path(args.queries), Path("resources/queries/truth_labels.tsv"),
              Path(args.clusters)]
    rows = [{"file": str(p), "md5": md5(p)} for p in frozen if p.exists()]
    write_tsv(rows, metrics / "manifest.tsv", ["file", "md5"])
    freeze_ok = check_freeze(rows, Path(cfg["queries"]["freeze"]), args.refreeze)

    ### Report ###

    print(f"\n{'accession':12} {'set':6} {'split':5} {'clust':>6} "
          f"{'hits':>6} {'masked':>7} {'best E':>10}  dark")
    for q in queries:
        print(f"{q['accession']:12} {q['set']:6} {q['split'] or '-':5} "
              f"{q['cluster_size']:>6} {q['n_hits_raw']:>6} "
              f"{q['n_hits_masked']:>7} {q['best_evalue_masked'] or '-':>10}  "
              f"{q['sequence_dark']}")

    dark = [q for q in queries if q["sequence_dark"] == "yes"]
    claimed = [q for q in queries if q["set"] == "dark"]
    surprises = [q["accession"] for q in claimed if q["sequence_dark"] == "no"]
    still_found = [q["accession"] for q in queries
                   if q["set"] == "known" and q["sequence_dark"] == "no"]

    print(f"\n{len(dark)}/{len(queries)} are sequence dark after masking")
    n_known = sum(1 for q in queries if q["set"] == "known")
    print(f"known set: {len(still_found)}/{n_known} still findable after masking")
    if len(still_found) == 0 and n_known:
        print("  none survive, so the known set is fully dark once masked")
        print("  that is the artificial darkness the brief asks for")
    bench = [q for q in queries if q["set"] == "bench"]
    if bench:
        n_dark = sum(1 for q in bench if q["sequence_dark"] == "yes")
        print(f"bench set: {n_dark}/{len(bench)} sequence dark after masking, "
              f"the subset the headline is measured on")
        if n_dark < 20:
            print("  under 20, the headline uplift will have wide intervals")
    if surprises:
        print(f"\ncalled dark but diamond finds a homolog: {' '.join(surprises)}")
        print("these are not sequence dark, report them separately or drop them")
    print(f"\nmd5s in {metrics / 'manifest.tsv'}, freeze in {cfg['queries']['freeze']}")
    if not freeze_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
