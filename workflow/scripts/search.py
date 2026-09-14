##### Step 4 - Structures and search #####

### What this does ###

# runs three searches for every query and hands the raw hits to step 5
#   foldseek  query structure against the alphafold swiss-prot database
#   diamond   query sequence against the reference, the blast style baseline
#   phmmer    query sequence against the reference, the profile baseline
# comparing the three is the whole point, does structure find what sequence misses
# no masking here, step 5 owns that, so we keep every hit including self hits

### Usage ###

# python workflow/scripts/search.py --config config/config.yaml
# python workflow/scripts/search.py --config config/config.yaml --foldseek-only
# python workflow/scripts/search.py --config config/config.yaml --seq-only
# python workflow/scripts/search.py --config config/config.yaml --reuse

### Outputs ###

# results/foldseek_hits.m8   query  target  evalue  bits  alntmscore
# results/seq_hits.m8        query  target  evalue  bits  method   (diamond or phmmer)

### Notes ###

# needs foldseek, diamond and phmmer on PATH, linux, wsl2 or macos
# the foldseek database is a large download, build it once with
#   foldseek databases Alphafold/Swiss-Prot resources/foldseek_db tmp
# targets are normalised to bare accessions so they join labels.tsv
# max_seqs must clear the largest cluster or step 5 masks out every hit
# alphafold models are the query structures, we never fold anything ourselves
# a query with no model needs foldseek prostt5, not implemented, all 24 have one


import argparse
import csv
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

import yaml


### Settings ###

FOLDSEEK_FORMAT = "query,target,evalue,bits,alntmscore"


### Helpers ###

def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def need(tool):
    if shutil.which(tool) is None:
        print(f"{tool} not found on PATH")
        print("no native windows build, run this under WSL2 or macos")
        sys.exit(1)


def bare_accession(name):
    # foldseek carries the model file name for queries and the database entry
    # name for targets, both reduce to a plain uniprot accession. accessions
    # never contain a dot or an underscore, so splitting on them is safe
    #   AF-P00698-F1-model_v4   -> P00698   alphafold database entry
    #   P00698.cif / P00698.cif_A / P00698_A -> P00698   our query models
    name = name.split("/")[-1]
    if name.startswith("AF-"):
        return name.split("-")[1]
    return name.split(".")[0].split("_")[0]


def cluster_floor(clusters_path):
    # step 5 drops the query's whole cluster, so a cap below the largest cluster
    # can mask out every hit and make a query look dark. clear it, same as step 3
    sizes = Counter()
    for r in read_tsv(clusters_path):
        sizes[r["cluster_id"]] += 1
    return max(max(sizes.values(), default=0) + 500, 1000)


### Foldseek ###

def run_foldseek(models_dir, db_path, out_raw, tmp, fs_cfg, max_seqs, threads):
    need("foldseek")
    if not Path(db_path).exists():
        print(f"foldseek database not found at {db_path}")
        print("build it once, it is a large download:")
        print(f"  foldseek databases {fs_cfg['database']} {db_path} tmp")
        sys.exit(1)

    print(f"foldseek: {models_dir} against {db_path}")
    cmd = ["foldseek", "easy-search", str(models_dir), str(db_path),
           str(out_raw), str(tmp),
           "--alignment-type", str(fs_cfg["alignment_type"]),
           "--format-output", FOLDSEEK_FORMAT,
           "-e", str(fs_cfg["evalue"]), "--max-seqs", str(max_seqs),
           "--threads", str(threads)]
    subprocess.run(cmd, check=True)


def normalize_foldseek(raw, out):
    # foldseek writes the model file name and the AF-* entry name, reduce both
    n = 0
    with open(raw, encoding="utf-8") as src, \
         open(out, "w", newline="\n", encoding="utf-8") as dst:
        for line in src:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                continue
            q, t = bare_accession(f[0]), bare_accession(f[1])
            dst.write(f"{q}\t{t}\t{f[2]}\t{f[3]}\t{f[4]}\n")
            n += 1
    return n


### Sequence baseline ###

def run_diamond(fasta, dmnd, out, dm_cfg, k, threads):
    need("diamond")
    print(f"diamond: {Path(fasta).name} against {Path(dmnd).name}")
    cmd = ["diamond", "blastp", "-q", str(fasta), "-d", str(dmnd), "-o", str(out),
           *dm_cfg["sensitivity"].split(), "-e", str(dm_cfg["evalue"]), "-k", str(k),
           "--outfmt", "6", "qseqid", "sseqid", "evalue", "bitscore",
           "--threads", str(threads), "--quiet"]
    subprocess.run(cmd, check=True)


def run_phmmer(fasta, reference, tbl, hm_cfg, threads):
    need("phmmer")
    print(f"phmmer: {Path(fasta).name} against {Path(reference).name}")
    cmd = ["phmmer", "--tblout", str(tbl), "--noali", "-E", str(hm_cfg["evalue"]),
           "--cpu", str(threads), str(fasta), str(reference)]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)


def parse_phmmer(tbl):
    # per sequence table, whitespace separated, columns fixed by hmmer
    #   0 target_name  2 query_name  4 full_seq_evalue  5 full_seq_score
    rows = []
    with open(tbl, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            if len(f) < 6:
                continue
            rows.append((f[2], bare_accession(f[0]), f[4], f[5]))
    return rows


def write_seq_hits(diamond_out, phmmer_rows, out):
    n = 0
    with open(out, "w", newline="\n", encoding="utf-8") as dst:
        with open(diamond_out, encoding="utf-8") as fh:
            for line in fh:
                if not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 4:
                    continue
                dst.write(f"{f[0]}\t{f[1]}\t{f[2]}\t{f[3]}\tdiamond\n")
                n += 1
        for q, t, e, b in phmmer_rows:
            dst.write(f"{q}\t{t}\t{e}\t{b}\tphmmer\n")
            n += 1
    return n


### Summary ###

def load_foldseek(path):
    n, best = Counter(), defaultdict(float)
    if not Path(path).exists():
        return n, best
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            q, t, e, b, tm = line.rstrip("\n").split("\t")
            if t == q:            # self hit, real but not recovery, step 5 drops it
                continue
            n[q] += 1
            best[q] = max(best[q], float(tm))
    return n, best


def load_seq(path):
    n = defaultdict(Counter)             # query -> method -> count
    best = defaultdict(dict)             # query -> method -> best evalue
    if not Path(path).exists():
        return n, best
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            q, t, e, b, method = line.rstrip("\n").split("\t")
            if t == q:
                continue
            e = float(e)
            n[q][method] += 1
            prev = best[q].get(method)
            best[q][method] = e if prev is None else min(prev, e)
    return n, best


def summarize(queries, foldseek_path, seq_path):
    fs_n, fs_tm = load_foldseek(foldseek_path)
    seq_n, seq_best = load_seq(seq_path)

    def efmt(v):
        return f"{v:.0e}" if v is not None else "-"

    print(f"\n{'accession':10} {'set':6} {'fs':>5} {'best tm':>8} "
          f"{'dmnd':>5} {'best E':>9} {'phmm':>5} {'best E':>9}")
    for q in queries:
        acc = q["accession"]
        print(f"{acc:10} {q['set']:6} "
              f"{fs_n[acc]:>5} {(f'{fs_tm[acc]:.2f}' if fs_n[acc] else '-'):>8} "
              f"{seq_n[acc]['diamond']:>5} {efmt(seq_best[acc].get('diamond')):>9} "
              f"{seq_n[acc]['phmmer']:>5} {efmt(seq_best[acc].get('phmmer')):>9}")

    ### The lines that matter ###

    if Path(foldseek_path).exists():
        known = [q["accession"] for q in queries if q["set"] == "known"]
        known_fs = [a for a in known if fs_n[a]]
        print(f"\nknown controls with a non-self structural hit: {len(known_fs)}/{len(known)}")
        if not known_fs:
            print("  none of the controls got a structural hit, the search may be broken")
        elif len(known_fs) < len(known):
            print(f"  none for {' '.join(a for a in known if not fs_n[a])}")

        # step 3 decided which queries survive sequence masking. the payoff preview
        # is a sequence dark query that now gets a structural hit, step 7 scores it
        seq_dark = [q["accession"] for q in queries if q.get("sequence_dark") == "yes"]
        if seq_dark:
            rescued = [a for a in seq_dark if fs_n[a]]
            print(f"sequence-dark queries with a foldseek hit: {len(rescued)}/{len(seq_dark)}"
                  f"  <- structure reaching past sequence")
            if rescued:
                print(f"  {' '.join(rescued)}")
    else:
        print("\nfoldseek was not run (--seq-only), sequence baseline only")

    print("\nself hits and cluster homologs are still in the files, step 5 masks them")


### Main ###

def main():
    ap = argparse.ArgumentParser(description="run the structural and sequence searches")
    ap.add_argument("--config", required=True)
    ap.add_argument("--models", default="resources/queries/models")
    ap.add_argument("--queries", default="resources/queries/queries.tsv")
    ap.add_argument("--queries-fasta", default="resources/queries/queries.fasta")
    ap.add_argument("--reference", default="resources/reference/proteome.fasta")
    ap.add_argument("--dmnd", default="results/reference.dmnd")
    ap.add_argument("--clusters", default="results/clusters.tsv")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--foldseek-only", action="store_true", help="skip the sequence baseline")
    ap.add_argument("--seq-only", action="store_true", help="skip foldseek")
    ap.add_argument("--reuse", action="store_true",
                    help="reprocess existing raw search output, do not search again")
    args = ap.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    search = cfg["search"]
    threads = cfg.get("threads", 4)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    foldseek_out = outdir / "foldseek_hits.m8"
    foldseek_raw = outdir / "foldseek_hits_raw.m8"
    seq_out = outdir / "seq_hits.m8"
    diamond_out = outdir / "seq_hits_diamond.m8"
    phmmer_tbl = outdir / "seq_hits_phmmer.tbl"

    queries = read_tsv(args.queries)
    no_model = [q["accession"] for q in queries if q.get("has_model") != "yes"]
    if no_model:
        print(f"no alphafold model, needs foldseek prostt5, skipping: {' '.join(no_model)}")

    # a cap below the largest cluster lets step 5 mask out every hit, clear it
    floor = cluster_floor(args.clusters)
    max_seqs = max(int(search["foldseek"]["max_seqs"]), floor)
    if max_seqs > int(search["foldseek"]["max_seqs"]):
        print(f"raising max_seqs to {max_seqs} to clear the largest cluster "
              f"(config says {search['foldseek']['max_seqs']})")

    do_foldseek = not args.seq_only
    do_seq = not args.foldseek_only

    ### Foldseek ###

    if do_foldseek:
        if not args.reuse:
            run_foldseek(args.models, search["foldseek"]["db_path"], foldseek_raw,
                         outdir / "tmp_foldseek", search["foldseek"], max_seqs, threads)
        if not foldseek_raw.exists():
            print(f"{foldseek_raw} not found, run without --reuse first")
            sys.exit(1)
        kept = normalize_foldseek(foldseek_raw, foldseek_out)
        print(f"foldseek: {kept} hits -> {foldseek_out}")

    ### Sequence baseline ###

    if do_seq:
        if not args.reuse:
            run_diamond(args.queries_fasta, args.dmnd, diamond_out,
                        search["diamond"], floor, threads)
            run_phmmer(args.queries_fasta, args.reference, phmmer_tbl,
                       search["hmmer"], threads)
        if not (diamond_out.exists() and phmmer_tbl.exists()):
            print("diamond or phmmer output missing, run without --reuse first")
            sys.exit(1)
        kept = write_seq_hits(diamond_out, parse_phmmer(phmmer_tbl), seq_out)
        print(f"sequence: {kept} hits -> {seq_out}")

    ### Report ###

    summarize(queries, foldseek_out, seq_out)


if __name__ == "__main__":
    main()
