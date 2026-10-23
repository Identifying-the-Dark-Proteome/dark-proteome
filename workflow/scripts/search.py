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
# foldseek runs 3di+aa, alignment_type 2, so evalue is a real e value. type 1 is
#   tmalign, it writes TM-score into the evalue column, so it is refused
# targets are canonical models of reference proteins as bare accessions, so they
#   join clusters.tsv and labels.tsv. isoform models are dropped, not stripped
# a query in the database with no foldseek rows at all is searched again with
#   repeat masking off. the target index masks long runs of one 3di letter, so a
#   mostly helical protein cannot even seed on its own entry
# max_seqs must clear the largest cluster or step 5 masks out every hit, and it
#   caps the prefilter, so a big family query needs it well above that
# alphafold models are the query structures, we never fold anything ourselves
# a query with no model needs foldseek prostt5, not implemented, all 24 have one


import argparse
import csv
import re
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

import yaml


### Settings ###

FOLDSEEK_FORMAT = "query,target,evalue,bits,alntmscore"

# entry names in the alphafold swiss-prot database
#   AF-P00698-F1-model_v6     canonical, kept as P00698
#   AF-P00698-2-F1-model_v6   isoform, dropped. the reference is canonical only
CANONICAL = re.compile(r"^AF-([A-Z0-9]+)-F1-model_v\d+$")
ISOFORM = re.compile(r"^AF-([A-Z0-9]+)-\d+-F1-model_v\d+$")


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
    # query model file names and phmmer targets both reduce to a plain uniprot
    # accession. accessions never contain a dot or an underscore, so splitting
    # on them is safe
    #   P00698.cif / P00698.cif_A / P00698_A -> P00698   our query models
    #   AF-P00698-F1-model_v6   -> P00698   alphafold database entry
    # foldseek targets go through CANONICAL instead, here an isoform would
    # collapse onto its canonical entry
    name = name.split("/")[-1]
    if name.startswith("AF-"):
        return name.split("-")[1]
    return name.split(".")[0].split("_")[0]


def read_clusters(path):
    # accession -> cluster_id for the whole reference, the same map step 3 builds
    with open(path, newline="", encoding="utf-8") as fh:
        return {r["accession"]: r["cluster_id"]
                for r in csv.DictReader(fh, delimiter="\t")}


def cluster_floor(cluster_of):
    # step 5 drops the query's whole cluster, so a cap below the largest cluster
    # can mask out every hit and make a query look dark. clear it, same as step 3
    sizes = Counter(cluster_of.values())
    return max(max(sizes.values(), default=0) + 500, 1000)


### Foldseek ###

def rescue_setting(fs_cfg):
    # rescue_mask_n_repeat, a whole number turns the retry on, null or false off
    value = fs_cfg.get("rescue_mask_n_repeat")
    if value is None or isinstance(value, bool):
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        print(f"rescue_mask_n_repeat should be a whole number or null, not {value!r}, "
              f"no retry")
        return None


def db_accessions(db_path):
    # canonical accessions the database holds, from its lookup file, so a query
    # with no rows can be told apart from a query that is not in there at all
    lookup = Path(f"{db_path}.lookup")
    if not lookup.exists():
        return None
    found = set()
    with open(lookup, encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            m = CANONICAL.match(f[1]) if len(f) > 1 else None
            if m:
                found.add(m.group(1))
    return found


def model_files(models):
    # accession -> model file, models is the directory or a single file
    p = Path(models)
    files = [p] if p.is_file() else sorted(p.iterdir())
    return {bare_accession(f.name): f for f in files}


def run_foldseek(inputs, db_path, out_raw, tmp, fs_cfg, max_seqs, threads,
                 mask_n_repeat=None):
    # inputs is the models dir for the main pass, a list of model files for a retry
    need("foldseek")
    if not Path(db_path).exists():
        print(f"foldseek database not found at {db_path}")
        print("build it once, it is a large download:")
        print(f"  foldseek databases {fs_cfg['database']} {db_path} tmp")
        sys.exit(1)

    print(f"foldseek: {' '.join(str(p) for p in inputs)} against {db_path}")
    cmd = ["foldseek", "easy-search", *[str(p) for p in inputs], str(db_path),
           str(out_raw), str(tmp),
           "--alignment-type", str(fs_cfg["alignment_type"]),
           "--format-output", FOLDSEEK_FORMAT,
           "-e", str(fs_cfg["evalue"]), "--max-seqs", str(max_seqs),
           "--threads", str(threads)]
    if mask_n_repeat is not None:
        cmd += ["--mask-n-repeat", str(mask_n_repeat)]
    subprocess.run(cmd, check=True)


def retry_silent(silent, args, fs_cfg, rescue_raw, tmp, max_seqs, threads, repeat):
    # no rows at all means the query did not even find itself, a failed search
    # not a result. retry those with repeat masking off. the retry is optional,
    # if it fails the main pass stands and the step carries on
    models = model_files(args.models)
    files = [models[a] for a in silent if a in models]
    if not files:
        return []
    if Path(f"{fs_cfg['db_path']}.idx").exists():
        print(f"no foldseek rows at all for {' '.join(silent)}, but a precomputed index "
              f"has repeat masking baked in, so a retry cannot help. drop the .idx files")
        return []
    print(f"no foldseek rows at all for {' '.join(silent)}, "
          f"retrying with --mask-n-repeat {repeat}")
    try:
        run_foldseek(files, fs_cfg["db_path"], rescue_raw, tmp, fs_cfg, max_seqs,
                     threads, mask_n_repeat=repeat)
    except subprocess.CalledProcessError as err:
        print(f"  retry failed, exit {err.returncode}, keeping the main pass")
        rescue_raw.unlink(missing_ok=True)
        return []
    return [a for a in silent if a in models]


def read_raw(path):
    # foldseek rows as written, query reduced to its accession, target untouched
    rows = []
    if path is None or not Path(path).exists():
        return rows
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5:
                rows.append((bare_accession(f[0]), f[1], f[2], f[3], f[4]))
    return rows


def normalize_foldseek(raw, rescue_raw, out, cluster_of, cut):
    # one row per query and target, and only targets step 5 can mask
    #   AF-P00698-F1-model_v6     kept, as P00698
    #   AF-P00698-2-F1-model_v6   isoform, dropped not stripped. the reference is
    #                             canonical only, diamond and phmmer never see it
    #   not in clusters.tsv       dropped, no cluster to mask, no labels to transfer
    main = read_raw(raw)
    seen = {r[0] for r in main}
    # a retry only speaks for queries the main pass found nothing for
    rescue = [r for r in read_raw(rescue_raw) if r[0] not in seen]

    # 3di+aa never reports a row above -e, tmalign mode puts TM-score there.
    # refuse rather than hand step 5 a column that sorts backwards
    above = sum(1 for r in main + rescue if float(r[2]) > float(cut))
    if above:
        print(f"{above} foldseek rows above the evalue cut {cut}. the raw file came from "
              f"tmalign mode or a looser cut, rerun without --reuse")
        sys.exit(1)

    dropped, missing, odd, best = Counter(), set(), set(), {}
    for q, entry, e, b, tm in main + rescue:
        m = CANONICAL.match(entry)
        if not m:
            if ISOFORM.match(entry):
                dropped["isoform"] += 1
            else:
                odd.add(entry)
            continue
        t = m.group(1)
        if t not in cluster_of:
            dropped["not in the reference"] += 1
            missing.add(t)
            continue
        # filter before dedupe, so an isoform row can never win a pair
        rank = (float(e), -float(b))
        if (q, t) in best:
            dropped["duplicate"] += 1
            if rank >= best[(q, t)][0]:
                continue
        best[(q, t)] = (rank, e, b, tm)

    # a name that is neither canonical nor isoform means a different database,
    # dropping its rows quietly would leave an empty file that looks fine
    if odd:
        print(f"{len(odd)} foldseek target names are not alphafold swiss-prot entries, "
              f"for example {sorted(odd)[0]}")
        print("this step expects foldseek databases Alphafold/Swiss-Prot")
        sys.exit(1)

    # foldseek threads write queries in any order, sort so a rerun is byte identical
    #   query, then best e value first, then target
    rows = sorted(best.items(), key=lambda kv: (kv[0][0], kv[1][0], kv[0][1]))
    with open(out, "w", newline="\n", encoding="utf-8") as dst:
        for (q, t), (_, e, b, tm) in rows:
            dst.write(f"{q}\t{t}\t{e}\t{b}\t{tm}\n")

    print(f"foldseek: {len(best)} hits -> {out}")
    print(f"  dropped {dropped['isoform']} isoform, {dropped['not in the reference']} "
          f"not in the reference, {dropped['duplicate']} duplicate")
    if missing:
        print(f"  not in the reference: {' '.join(sorted(missing))}")
    return sorted({r[0] for r in rescue})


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

def tally(path, cluster_of, method=None):
    # counts per query and method, every row, then the rows a preview of the
    # step 5 rule leaves. the rule is step 3's, drop the query and its cluster
    # foldseek passes its method, its last column is alntmscore not a method
    every, left, best_e, best_tm, selfs = Counter(), Counter(), {}, {}, set()
    if path is None or not Path(path).exists():
        return every, left, best_e, best_tm, selfs
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            q, t, e, _, last = line.rstrip("\n").split("\t")
            key = (q, method or last)
            every[key] += 1
            if t == q:
                selfs.add(q)
                continue
            if cluster_of.get(t) == cluster_of.get(q, ""):
                continue
            left[key] += 1
            best_e[key] = min(best_e.get(key, float("inf")), float(e))
            if method:
                best_tm[key] = max(best_tm.get(key, 0.0), float(last))
    return every, left, best_e, best_tm, selfs


def summarize(queries, cluster_of, foldseek_path, seq_path, retried, rescued):
    # a path is None when that search did not run in this call, so an old file
    # left in results never reads as this run's output
    fs_all, fs_left, fs_e, fs_tm, fs_self = tally(foldseek_path, cluster_of, "foldseek")
    seq_all, seq_left, _, _, _ = tally(seq_path, cluster_of)

    def efmt(v):
        return f"{v:.0e}" if v is not None else "-"

    # every row as written, then what a preview of the step 5 mask leaves
    print(f"\n{'accession':10} {'set':5} {'dark':4} {'fs':>5} {'left':>5} {'best E':>7} "
          f"{'best tm':>7} {'dmnd':>5} {'left':>5} {'phmm':>5} {'left':>5}")
    for q in queries:
        a = q["accession"]
        fs, dm, ph = (a, "foldseek"), (a, "diamond"), (a, "phmmer")
        tm = f"{fs_tm[fs]:.2f}" if fs in fs_tm else "-"
        print(f"{a:10} {q['set']:5} {q.get('sequence_dark', ''):4} "
              f"{fs_all[fs]:>5} {fs_left[fs]:>5} {efmt(fs_e.get(fs)):>7} {tm:>7} "
              f"{seq_all[dm]:>5} {seq_left[dm]:>5} {seq_all[ph]:>5} {seq_left[ph]:>5}")

    ### The lines that matter ###

    # a preview of the step 5 rule, not step 5. a hit left is not a label yet,
    # step 6 decides whether it transfers one and step 7 whether it is right
    known = [q["accession"] for q in queries if q["set"] == "known"]
    dark = [q["accession"] for q in queries if q.get("sequence_dark") == "yes"]
    print("\nafter a preview of the step 5 cluster mask, hits not labels")

    if foldseek_path is not None:
        lost = [a for a in known if not fs_left[(a, "foldseek")]]
        dark_fs = [a for a in dark if fs_left[(a, "foldseek")]]
        print(f"  known controls with a foldseek hit    {len(known) - len(lost)}/{len(known)}"
              + (f"  none for {' '.join(lost)}" if lost else ""))
        print(f"  sequence dark with a foldseek hit     {len(dark_fs)}/{len(dark)}  "
              f"{' '.join(dark_fs)}")
        if known and len(lost) == len(known):
            print("  none of the controls kept a structural hit, the search may be broken")

    if seq_path is not None:
        dark_ph = [a for a in dark if seq_left[(a, "phmmer")]]
        print(f"  sequence dark with a phmmer hit       {len(dark_ph)}/{len(dark)}  "
              f"{' '.join(dark_ph)}")
        # same rule as step 3, so diamond has to land on its n_hits_masked exactly
        same = [q for q in queries
                if str(seq_left[(q["accession"], "diamond")]) == q.get("n_hits_masked")]
        print(f"  diamond matches step 3 n_hits_masked  {len(same)}/{len(queries)}")

    if foldseek_path is not None:
        no_self = [q["accession"] for q in queries if q["accession"] not in fs_self]
        if no_self:
            print(f"\nno foldseek self hit, not in the database or a failed search: "
                  f"{' '.join(no_self)}")
        if retried:
            print(f"retried with repeat masking off: {' '.join(retried)}, "
                  f"rows back for {' '.join(rescued) or 'none'}")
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
    fs_cfg = search["foldseek"]
    threads = cfg.get("threads", 4)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    foldseek_out = outdir / "foldseek_hits.m8"
    foldseek_raw = outdir / "foldseek_hits_raw.m8"
    rescue_raw = outdir / "foldseek_hits_rescue_raw.m8"
    seq_out = outdir / "seq_hits.m8"
    diamond_out = outdir / "seq_hits_diamond.m8"
    phmmer_tbl = outdir / "seq_hits_phmmer.tbl"

    queries = read_tsv(args.queries)
    with_model = [q["accession"] for q in queries if q.get("has_model") == "yes"]
    no_model = [q["accession"] for q in queries if q.get("has_model") != "yes"]
    if no_model:
        print(f"no alphafold model, needs foldseek prostt5, skipping: {' '.join(no_model)}")

    # one read of the clusters. it sizes max_seqs, decides which foldseek targets
    # step 5 can mask and previews that mask in the summary
    cluster_of = read_clusters(args.clusters)

    # a cap below the largest cluster lets step 5 mask out every hit, clear it
    floor = cluster_floor(cluster_of)
    max_seqs = max(int(fs_cfg["max_seqs"]), floor)
    if max_seqs > int(fs_cfg["max_seqs"]):
        print(f"raising max_seqs to {max_seqs} to clear the largest cluster "
              f"(config says {fs_cfg['max_seqs']})")

    do_foldseek = not args.seq_only
    do_seq = not args.foldseek_only
    retried, rescued = [], []

    ### Foldseek ###

    if do_foldseek:
        if int(fs_cfg["alignment_type"]) == 1:
            print("alignment_type 1 is tmalign, it writes TM-score into the evalue column")
            print("set search.foldseek.alignment_type to 2 in config/config.yaml")
            sys.exit(1)
        # the download is whatever release is current, so say which one this is
        version = Path(f"{fs_cfg['db_path']}.version")
        if version.exists():
            have = " ".join(version.read_text().split())
            print(f"foldseek database {have}")
            want = fs_cfg.get("database_version")
            if want and have != want:
                print(f"warning: config expects {want}, hits will not match the release")
        repeat = rescue_setting(fs_cfg)
        tmp = outdir / "tmp_foldseek"
        if not args.reuse:
            run_foldseek([args.models], fs_cfg["db_path"], foldseek_raw, tmp,
                         fs_cfg, max_seqs, threads)
            # only once the main pass is done, so a run that dies early leaves the
            # last raw file and its retry together for --reuse
            rescue_raw.unlink(missing_ok=True)
            found = {r[0] for r in read_raw(foldseek_raw)}
            silent = [a for a in with_model if a not in found]
            # a query the database does not hold has nothing to find, that is a
            # real negative, only a query that should at least find itself retries
            held = db_accessions(fs_cfg["db_path"])
            if held is not None:
                absent = [a for a in silent if a not in held]
                if absent:
                    print(f"no foldseek rows, not in the database: {' '.join(absent)}")
                silent = [a for a in silent if a in held]
            if silent and repeat is None:
                print(f"no foldseek rows at all for {' '.join(silent)}, no retry, "
                      f"rescue_mask_n_repeat is off")
            elif silent:
                retried = retry_silent(silent, args, fs_cfg, rescue_raw, tmp,
                                       max_seqs, threads, repeat)
        if not foldseek_raw.exists():
            print(f"{foldseek_raw} not found, run without --reuse first")
            sys.exit(1)

        # max_seqs caps the prefilter, a query that fills it may have lost better
        # hits to weaker candidates, isoform models included
        per_query = Counter(r[0] for r in read_raw(foldseek_raw))
        capped = sorted(a for a, n in per_query.items() if n >= max_seqs)
        if capped:
            print(f"warning: {' '.join(capped)} filled the max_seqs cap of {max_seqs}, "
                  f"raise search.foldseek.max_seqs")

        rescued = normalize_foldseek(foldseek_raw, rescue_raw if repeat is not None else None,
                                     foldseek_out, cluster_of, fs_cfg["evalue"])

    ### Sequence baseline ###

    if do_seq:
        if not args.reuse:
            k = max(int(search["diamond"]["max_target_seqs"]), floor)
            run_diamond(args.queries_fasta, args.dmnd, diamond_out,
                        search["diamond"], k, threads)
            run_phmmer(args.queries_fasta, args.reference, phmmer_tbl,
                       search["hmmer"], threads)
        if not (diamond_out.exists() and phmmer_tbl.exists()):
            print("diamond or phmmer output missing, run without --reuse first")
            sys.exit(1)
        kept = write_seq_hits(diamond_out, parse_phmmer(phmmer_tbl), seq_out)
        print(f"sequence: {kept} hits -> {seq_out}")

    ### Report ###

    summarize(queries, cluster_of, foldseek_out if do_foldseek else None,
              seq_out if do_seq else None, retried, rescued)


if __name__ == "__main__":
    main()
