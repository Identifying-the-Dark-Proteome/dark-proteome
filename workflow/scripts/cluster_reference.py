##### Step 2 - Cluster the reference #####

### What this does ###

# groups the reference by sequence similarity with mmseqs2
# step 5 uses these clusters to decide what counts as a close homolog
# converts the mmseqs output into our schema, accession + cluster_id
# reports where the query proteins landed, that is the number that matters

### Usage ###

# python workflow/scripts/cluster_reference.py --config config/config.yaml
# python workflow/scripts/cluster_reference.py --config config/config.yaml --convert-only

### Requires ###

# mmseqs2 on PATH, which means linux or macos
# on windows use WSL2, the tools have no native windows build

### Notes ###

# thresholds come from config, cluster.min_seq_id and cluster.coverage
# --convert-only reruns just the tsv conversion, mmseqs is the slow part
# a query in a cluster of one has no homologs to mask, masking removes only itself
# a query in a large cluster loses a lot of the reference, which is the point


import argparse
import csv
import shutil
import subprocess
import sys
import time
from collections import Counter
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

def convert(mmseqs_tsv, out):
    # mmseqs writes representative <tab> member
    # we want member <tab> representative, keyed by accession
    n = 0
    sizes = Counter()
    with open(mmseqs_tsv, newline="", encoding="utf-8") as src, \
         open(out, "w", newline="\n", encoding="utf-8") as dst:
        dst.write("accession\tcluster_id\n")
        for line in src:
            if not line.strip():
                continue
            rep, member = line.rstrip("\n").split("\t")[:2]
            rep, member = accession_of(rep), accession_of(member)
            dst.write(f"{member}\t{rep}\n")
            sizes[rep] += 1
            n += 1
    return n, sizes


### Main ###

def main():
    ap = argparse.ArgumentParser(description="cluster the reference with mmseqs2")
    ap.add_argument("--config", required=True)
    ap.add_argument("--reference", default="resources/reference/proteome.fasta")
    ap.add_argument("--queries", default="resources/queries/queries.tsv")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--convert-only", action="store_true",
                    help="skip mmseqs, just redo the tsv conversion")
    args = ap.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    prefix = outdir / "mmseqs"
    mmseqs_tsv = Path(f"{prefix}_cluster.tsv")

    if not args.convert_only:
        run_mmseqs(Path(args.reference), prefix, outdir / "tmp",
                   cfg["cluster"]["min_seq_id"], cfg["cluster"]["coverage"],
                   cfg.get("threads", 4))

    if not mmseqs_tsv.exists():
        print(f"{mmseqs_tsv} not found, run without --convert-only first")
        sys.exit(1)

    n, sizes = convert(mmseqs_tsv, outdir / "clusters.tsv")

    ### Summary ###

    singles = sum(1 for v in sizes.values() if v == 1)
    print(f"\n{n} sequences in {len(sizes)} clusters")
    print(f"  singletons: {singles} ({100 * singles / len(sizes):.0f}% of clusters)")
    print(f"  largest cluster: {max(sizes.values())} members")
    print(f"  median cluster size: {sorted(sizes.values())[len(sizes) // 2]}")

    ### Where the queries landed ###

    # this is the number that decides whether masking bites
    if not Path(args.queries).exists():
        return
    member_of = {}
    with open(outdir / "clusters.tsv", encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            acc, rep = line.rstrip("\n").split("\t")
            member_of[acc] = rep

    print(f"\n{'accession':12} {'set':6} {'cluster size':>12}  note")
    missing = []
    for q in read_tsv(args.queries):
        acc = q["accession"]
        rep = member_of.get(acc)
        if rep is None:
            missing.append(acc)
            continue
        size = sizes[rep]
        note = ("no homologs, masking removes only itself" if size == 1
                else f"{size - 1} homologs will be masked out")
        print(f"{acc:12} {q['set']:6} {size:>12}  {note}")

    if missing:
        print(f"\nnot in the reference: {' '.join(missing)}")
        print("every query should be in reviewed swiss-prot, check the fasta headers")


if __name__ == "__main__":
    main()
