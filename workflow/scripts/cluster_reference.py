##### Step 2 - Cluster the reference #####

### What this does ###

# groups the reference by sequence similarity with mmseqs2
# step 5 uses these clusters to decide what counts as a close homolog
# converts the mmseqs output into our schema, accession + cluster_id
# reports where the query proteins landed, that is the number that matters

### Usage ###

# python workflow/scripts/cluster_reference.py --config config/config.yaml
# python workflow/scripts/cluster_reference.py --config config/config.yaml --recluster
# python workflow/scripts/cluster_reference.py --config config/config.yaml --recluster --freeze
# python workflow/scripts/cluster_reference.py --config config/config.yaml --convert-only

### Requires ###

# mmseqs2 on PATH for --recluster, which means linux or macos
# on windows use WSL2, the tools have no native windows build

### Why the clusters are frozen ###

# mmseqs easy-cluster does not give the same clusters twice on this reference
# two runs on the same fasta and settings differed in about 4,700 of 77,600 clusters
# trypsin went from 322 members to 202, so its mask and every downstream number moved
# so the clusters are made once and committed, cluster.frozen in config
# by default this script copies the frozen file, mmseqs only runs with --recluster
# --recluster compares the new clusters to the frozen ones and reports the drift
# --freeze replaces the frozen file, only do that on purpose and tell the group

### Notes ###

# thresholds come from config, cluster.min_seq_id and cluster.coverage
# cluster_id is the alphabetically first accession in the cluster, not the mmseqs
# representative, so the same clusters always give the same file and the same md5
# rows are sorted by accession for the same reason
# --convert-only reruns just the tsv conversion of an existing mmseqs output
# a query in a cluster of one has no homologs to mask, masking removes only itself


import argparse
import csv
import gzip
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import yaml


### Helpers ###

def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def accession_of(name):
    # mmseqs carries through whatever the fasta header said
    # our reference is normalised to bare accessions, but be tolerant
    parts = name.split("|")
    return parts[1] if len(parts) >= 3 else parts[0]


def opener(path):
    return gzip.open if str(path).endswith(".gz") else open


def read_clusters(path):
    # accession -> cluster_id, plain or gzipped
    with opener(path)(path, "rt", encoding="utf-8") as fh:
        next(fh)
        return dict(line.rstrip("\n").split("\t") for line in fh if line.strip())


def write_clusters(member_of, path):
    # sorted by accession, plain or gzipped, mtime 0 so the gz md5 is stable too
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["accession\tcluster_id\n"]
    lines += [f"{a}\t{member_of[a]}\n" for a in sorted(member_of)]
    data = "".join(lines).encode("utf-8")
    if path.suffix == ".gz":
        with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as fh:
            fh.write(data)
    else:
        path.write_bytes(data)


def canonical(member_of):
    # relabel every cluster by its alphabetically first member
    groups = defaultdict(list)
    for acc, cid in member_of.items():
        groups[cid].append(acc)
    out = {}
    for members in groups.values():
        cid = min(members)
        for acc in members:
            out[acc] = cid
    return out


def partition(member_of):
    groups = defaultdict(set)
    for acc, cid in member_of.items():
        groups[cid].add(acc)
    return {frozenset(g) for g in groups.values()}


### MMseqs ###

def run_mmseqs(fasta, prefix, tmp, min_seq_id, coverage, threads):
    if shutil.which("mmseqs") is None:
        print("mmseqs not found on PATH")
        print("it has no native windows build, run this under WSL2 or docker")
        print("  conda install -c conda-forge -c bioconda mmseqs2")
        sys.exit(1)

    cmd = ["mmseqs", "easy-cluster", str(fasta), str(prefix), str(tmp),
           "--min-seq-id", str(min_seq_id), "-c", str(coverage),
           "--cov-mode", "0", "--threads", str(threads)]
    print(" ".join(cmd) + "\n")
    t0 = time.time()
    subprocess.run(cmd, check=True)
    print(f"\nmmseqs finished in {time.time() - t0:.0f}s")


### Conversion ###

def convert(mmseqs_tsv):
    # mmseqs writes representative <tab> member
    # we want member -> cluster_id, keyed by accession, relabelled canonically
    member_of = {}
    with open(mmseqs_tsv, newline="", encoding="utf-8") as src:
        for line in src:
            if not line.strip():
                continue
            rep, member = line.rstrip("\n").split("\t")[:2]
            member_of[accession_of(member)] = accession_of(rep)
    return canonical(member_of)


### Drift ###

def report_drift(new, old, queries):
    # how far a fresh clustering moved from the frozen one
    if set(new) != set(old):
        print(f"accession sets differ: {len(set(new) - set(old))} new, "
              f"{len(set(old) - set(new))} gone, different reference release?")
    pn, po = partition(new), partition(old)
    same = len(pn & po)
    print(f"\nfrozen {len(po)} clusters, new {len(pn)}, identical {same} "
          f"({100 * same / max(len(po), 1):.1f}% of frozen)")
    if pn == po:
        print("identical to the frozen clusters")
        return
    groups_new, groups_old = defaultdict(set), defaultdict(set)
    for acc, cid in new.items():
        groups_new[cid].add(acc)
    for acc, cid in old.items():
        groups_old[cid].add(acc)
    moved = []
    for q in queries:
        acc = q["accession"]
        if acc not in new or acc not in old:
            continue
        a, b = groups_old[old[acc]], groups_new[new[acc]]
        if a != b:
            moved.append((acc, len(a), len(b)))
    if moved:
        print("queries whose cluster changed, frozen size -> new size")
        for acc, a, b in moved:
            print(f"  {acc:12} {a:>6} -> {b}")


### Main ###

def main():
    ap = argparse.ArgumentParser(description="cluster the reference with mmseqs2")
    ap.add_argument("--config", required=True)
    ap.add_argument("--reference", default="resources/reference/proteome.fasta")
    ap.add_argument("--queries", default="resources/queries/queries.tsv")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--recluster", action="store_true",
                    help="run mmseqs instead of copying the frozen clusters")
    ap.add_argument("--freeze", action="store_true",
                    help="with --recluster or --convert-only, replace the frozen file")
    ap.add_argument("--convert-only", action="store_true",
                    help="skip mmseqs, convert an existing mmseqs output")
    args = ap.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    prefix = outdir / "mmseqs"
    mmseqs_tsv = Path(f"{prefix}_cluster.tsv")
    frozen = Path(cfg["cluster"]["frozen"])
    out = outdir / "clusters.tsv"

    ### Frozen path, the default ###

    if not (args.recluster or args.convert_only):
        if not frozen.exists():
            print(f"{frozen} not found")
            print("run with --recluster --freeze once to make it, then commit it")
            sys.exit(1)
        member_of = read_clusters(frozen)
        accs = set()
        if Path(args.reference).exists():
            with open(args.reference, encoding="utf-8") as fh:
                accs = {l[1:].split()[0] for l in fh if l.startswith(">")}
        if accs and accs != set(member_of):
            print(f"warning: frozen clusters and {args.reference} hold different accessions")
            print(f"  {len(accs - set(member_of))} in the fasta only, "
                  f"{len(set(member_of) - accs)} in the clusters only")
            print("  the reference release no longer matches the freeze")
        write_clusters(member_of, out)
        print(f"copied frozen clusters from {frozen}")

    ### Recluster ###

    else:
        if args.recluster:
            run_mmseqs(Path(args.reference), prefix, outdir / "tmp",
                       cfg["cluster"]["min_seq_id"], cfg["cluster"]["coverage"],
                       cfg.get("threads", 4))
        if not mmseqs_tsv.exists():
            print(f"{mmseqs_tsv} not found, run with --recluster first")
            sys.exit(1)
        member_of = convert(mmseqs_tsv)
        write_clusters(member_of, out)
        queries = read_tsv(args.queries) if Path(args.queries).exists() else []
        if frozen.exists():
            report_drift(member_of, read_clusters(frozen), queries)
        if args.freeze:
            write_clusters(member_of, frozen)
            print(f"\nfroze these clusters to {frozen}, commit it and tell the group")
        elif frozen.exists():
            print("\nfrozen file left alone, results/clusters.tsv now holds the new clusters")
            print("rerun without --recluster to go back to the frozen ones")

    ### Summary ###

    sizes = Counter(member_of.values())
    singles = sum(1 for v in sizes.values() if v == 1)
    print(f"\n{len(member_of)} sequences in {len(sizes)} clusters")
    print(f"  singletons: {singles} ({100 * singles / len(sizes):.0f}% of clusters)")
    print(f"  largest cluster: {max(sizes.values())} members")
    print(f"  median cluster size: {sorted(sizes.values())[len(sizes) // 2]}")

    ### Where the queries landed ###

    # this is the number that decides whether masking bites
    if not Path(args.queries).exists():
        return
    print(f"\n{'accession':12} {'set':6} {'cluster size':>12}  note")
    missing = []
    for q in read_tsv(args.queries):
        acc = q["accession"]
        cid = member_of.get(acc)
        if cid is None:
            missing.append(acc)
            continue
        size = sizes[cid]
        note = ("no homologs, masking removes only itself" if size == 1
                else f"{size - 1} homologs will be masked out")
        print(f"{acc:12} {q['set']:6} {size:>12}  {note}")

    if missing:
        print(f"\nnot in the reference: {' '.join(missing)}")
        print("every query should be in reviewed swiss-prot, check the fasta headers")


if __name__ == "__main__":
    main()
