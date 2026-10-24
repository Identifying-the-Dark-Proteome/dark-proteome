##### Blind run, predict then reveal #####

### What this does ###

# runs the pipeline on a query set with everything that names the proteins stripped,
# writes the calls, and only then opens the answer key and grades them
#   1 seal      each protein gets an id, B01 to B12, in a seeded order. the key
#               goes to results/blind/key.tsv
#   2 strip     sequences go to a fasta with only the id in the header. models are
#               rewritten as bare PDB atom records, no accession, name or organism.
#               every input file is then searched for every real accession and name,
#               the run stops if one is found
#   3 search    foldseek, diamond and phmmer on the stripped files, config settings
#   4 mask      the harness drops each query's own entry and its cluster from the
#               hits. this needs the key, it is the test hiding the answer, nothing
#               that makes a prediction reads it
#   5 predict   step 6 transfer, the step 6b calibration refitted on dev without
#               these proteins, the combined answer, the predicted name. written to
#               results/blind/calls.tsv before the key is opened again
#   6 reveal    the key and the truth are read, the calls are graded
#   7 check     the blind labels are compared with the main run's labels for the same
#               proteins. names never reach the search tools, so they should agree

### Usage ###

# python workflow/scripts/blind_run.py --config config/config.yaml
# python workflow/scripts/blind_run.py --config config/config.yaml --set dark

### Output ###

# reports/predictions/blind_<set>.md     the side by side page
# reports/predictions/blind_<set>.tsv    the same as a table
# results/blind/                         stripped inputs, raw hits, key, calls

### Notes ###

# --set dark runs the uncharacterised proteins blind too, there is no truth to reveal,
# the page shows the calls and the check against the main run
# the foldseek rescue retry for queries with no rows is not repeated here


import argparse
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import yaml
from Bio.PDB import MMCIFParser, PDBIO

sys.path.insert(0, str(Path(__file__).parent))
import report as rp
from calibrate import apply_calibrators, get_calibrators
from evaluate import QUERIES, TRUTH, add_combined, load_truth
from search import (CANONICAL, FOLDSEEK_FORMAT, cluster_floor, normalize_foldseek,
                    parse_phmmer, read_clusters, run_diamond, run_foldseek, run_phmmer)
from transfer import get_label_table, method_params, transfer


### Settings ###

WORK = Path("results/blind")
QUERY_FASTA = Path("resources/queries/queries.fasta")
MODELS = Path("resources/queries/models")
REFERENCE = Path("resources/reference/proteome.fasta")
DMND = Path("results/reference.dmnd")
CLUSTERS = Path("results/clusters.tsv")
MAIN_PREDICTIONS = Path("results/predictions.parquet")
MAIN_CALIBRATED = Path("results/predictions_calibrated.parquet")
OUT = Path("reports/predictions")


### Seal and strip ###

def read_fasta(path):
    seqs, acc = {}, None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                acc = line[1:].split()[0]
                seqs[acc] = []
            elif acc:
                seqs[acc].append(line.strip())
    return {a: "".join(s) for a, s in seqs.items()}


def seal(accessions, seed):
    order = sorted(accessions)
    random.Random(seed).shuffle(order)
    return {f"B{i:02d}": a for i, a in enumerate(order, 1)}


def strip_inputs(key, work):
    # fasta with ids only, models as bare atom records
    inputs = work / "inputs"
    models = inputs / "models"
    models.mkdir(parents=True, exist_ok=True)
    seqs = read_fasta(QUERY_FASTA)
    with open(inputs / "queries.fasta", "w", newline="\n") as fh:
        for b, a in key.items():
            fh.write(f">{b}\n")
            s = seqs[a]
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")
    parser = MMCIFParser(QUIET=True)
    io = PDBIO()
    for b, a in key.items():
        structure = parser.get_structure(b, str(MODELS / f"{a}.cif"))
        io.set_structure(structure)
        io.save(str(models / f"{b}.pdb"))
    return inputs / "queries.fasta", models


def check_stripped(key, names, inputs_dir):
    # every stripped file, searched for every accession and every true name
    needles = set(key.values()) | {n for n in names if len(n) >= 6}
    leaks = []
    for f in sorted(Path(inputs_dir).rglob("*")):
        if not f.is_file():
            continue
        text = f.read_text(encoding="utf-8", errors="replace")
        for n in needles:
            if n in text:
                leaks.append((f.name, n))
    return leaks


### Search ###

def self_bits(fasta, work, threads):
    # bit score of each query against itself, found without knowing who it is
    db = work / "self"
    subprocess.run(["diamond", "makedb", "--in", str(fasta), "-d", str(db), "--quiet"],
                   check=True)
    out = work / "self_diamond.m8"
    subprocess.run(["diamond", "blastp", "-q", str(fasta), "-d", str(db), "-o", str(out),
                    "--very-sensitive", "--outfmt", "6", "qseqid", "sseqid", "bitscore",
                    "--threads", str(threads), "--quiet"], check=True)
    bits = {}
    for line in open(out, encoding="utf-8"):
        q, t, b = line.rstrip("\n").split("\t")
        if q == t:
            bits[(q, "diamond")] = max(float(b), bits.get((q, "diamond"), 0.0))
    tbl = work / "self_phmmer.tbl"
    subprocess.run(["phmmer", "--tblout", str(tbl), "--noali", "--cpu", str(threads),
                    str(fasta), str(fasta)], check=True, stdout=subprocess.DEVNULL)
    for q, t, e, b in parse_phmmer(tbl):
        if q == t:
            bits[(q, "phmmer")] = max(float(b), bits.get((q, "phmmer"), 0.0))
    return bits


def search(fasta, models, work, cfg, cluster_of):
    s = cfg["search"]
    threads = cfg.get("threads", 4)
    floor = cluster_floor(cluster_of)
    fs_cfg = s["foldseek"]
    max_seqs = max(int(fs_cfg["max_seqs"]), floor)
    raw = work / "foldseek_raw.m8"
    tmp = work / "tmp_foldseek"
    run_foldseek([models], fs_cfg["db_path"], raw, tmp, fs_cfg, max_seqs, threads)
    fs_out = work / "foldseek_hits.m8"
    normalize_foldseek(raw, None, fs_out, cluster_of, fs_cfg["evalue"])
    fs = pd.read_csv(fs_out, sep="\t", header=None,
                     names=["query", "target", "evalue", "bits", "alntmscore"])
    fs["method"] = "foldseek"

    k = max(int(s["diamond"]["max_target_seqs"]), floor)
    dm_out = work / "diamond.m8"
    run_diamond(fasta, DMND, dm_out, s["diamond"], k, threads)
    dm = pd.read_csv(dm_out, sep="\t", header=None, names=["query", "target", "evalue", "bits"])
    dm["method"] = "diamond"

    tbl = work / "phmmer.tbl"
    run_phmmer(fasta, REFERENCE, tbl, s["hmmer"], threads)
    ph = pd.DataFrame(parse_phmmer(tbl), columns=["query", "target", "evalue", "bits"])
    ph["method"] = "phmmer"

    seq = pd.concat([dm, ph], ignore_index=True)
    seq["alntmscore"] = 0.0
    hits = pd.concat([fs, seq], ignore_index=True)
    hits["evalue"] = hits["evalue"].astype(float)
    hits["bits"] = hits["bits"].astype(float)
    hits["alntmscore"] = hits["alntmscore"].astype(float)
    return hits[["query", "target", "evalue", "bits", "alntmscore", "method"]]


### Harness ###

def harness_mask(hits, key, cluster_of):
    # the only step before the reveal that reads the key
    own = hits["query"].map(key)
    own_cluster = own.map(cluster_of)
    keep = (hits["target"] != own) & (hits["target"].map(cluster_of) != own_cluster)
    return hits[keep].reset_index(drop=True)


### Check ###

def compare(blind, key, main):
    # blind calibrated labels against the main run's for the same proteins
    b = blind.assign(query=blind["query"].map(key))
    m = main[main["query"].isin(set(key.values()))]
    k = ["query", "method", "type", "prediction"]
    j = b.merge(m, on=k, how="outer", suffixes=("_blind", "_main"), indicator=True)
    both = j[j["_merge"] == "both"]
    raw = (both["raw_score_blind"] - both["raw_score_main"]).abs()
    cal = (both["score_blind"] - both["score_main"]).abs()
    # raw is the step 6 score and should match. calibrated can differ, the blind run
    # refits calibration without these proteins and the main run fitted with its dev ones
    return {"labels_both": int((j["_merge"] == "both").sum()),
            "only_blind": int((j["_merge"] == "left_only").sum()),
            "only_main": int((j["_merge"] == "right_only").sum()),
            "largest_raw_score_difference": float(raw.max()) if len(raw) else 0.0,
            "largest_calibrated_difference": float(cal.max()) if len(cal) else 0.0}


### Main ###

def main():
    ap = argparse.ArgumentParser(description="blind run, predict then reveal")
    ap.add_argument("--config", default="config/config.yaml")
    ap.add_argument("--set", help="query set to run blind, default report.blind_set")
    args = ap.parse_args()
    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    which = args.set or cfg.get("report", {}).get("blind_set", "known")
    work = WORK / which
    if work.exists():
        shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)

    queries = pd.read_csv(QUERIES, sep="\t", dtype=str).fillna("")
    accs = list(queries.loc[queries["set"] == which, "accession"])
    if not accs:
        print(f"no queries in set {which}")
        sys.exit(1)

    ### 1 and 2, seal and strip ###

    key = seal(accs, cfg.get("queries", {}).get("seed", 670))
    pd.DataFrame({"blind_id": list(key), "accession": list(key.values())}).to_csv(
        work / "key.tsv", sep="\t", index=False)
    fasta, models = strip_inputs(key, work)
    query_labels = pd.read_csv(rp.QUERY_LABELS, sep="\t", dtype=str).fillna("")
    true_names = [rp.short_name(n) for n in
                  query_labels.loc[query_labels["accession"].isin(accs), "name"]]
    leaks = check_stripped(key, true_names, work / "inputs")
    if leaks:
        print("identifying text found in the stripped inputs, stopping:")
        for f, n in leaks[:20]:
            print(f"  {f}: {n}")
        sys.exit(1)
    print(f"sealed {len(key)} proteins, stripped inputs hold no accession or name")

    ### 3, search ###

    cluster_of = read_clusters(CLUSTERS)
    hits = search(fasta, models, work, cfg, cluster_of)
    print(f"raw hits: " + ", ".join(f"{m} {n}" for m, n in hits["method"].value_counts().items()))

    ### 4, mask, the harness ###

    masked = harness_mask(hits, key, cluster_of)
    print(f"after the mask: " + ", ".join(
        f"{m} {n}" for m, n in masked["method"].value_counts().items()))

    ### 5, predict ###

    table, labelled = get_label_table(rp.REFERENCE_LABELS)
    params = {m: method_params(cfg, m) for m in ["foldseek", "diamond", "phmmer"]}
    raw_pred = transfer(masked, table, labelled, params, self_bits(fasta, work,
                                                                    cfg.get("threads", 4)))
    truth = load_truth(TRUTH, cfg.get("evaluate", {}).get("go_truth", "experimental"))
    # refitted on dev without these proteins, or the saved curves when the benchmark is off
    cals, _, _ = get_calibrators(cfg, pd.read_parquet(MAIN_PREDICTIONS), queries, truth,
                                 exclude=accs)
    pred = add_combined(apply_calibrators(raw_pred, cals))
    pred.to_parquet(work / "predictions.parquet")

    go, pfam_name, ec_name, ref = rp.load_names(cfg)
    calls = rp.predict(list(key), pred, masked, cfg, ref, go, pfam_name, ec_name)
    calls.to_csv(work / "calls.tsv", sep="\t", index=False)
    print(f"calls written to {work / 'calls.tsv'} before the key is opened")

    ### 6, reveal ###

    query_labels["name"] = query_labels["name"].map(rp.short_name)
    graded = rp.reveal(calls, key, truth, query_labels, go)
    has_truth = which != "dark"
    if not has_truth:
        graded[["ec_verdict", "pfam_verdict", "go_verdict", "name_same"]] = ""

    ### 7, check ###

    check = compare(pred[pred["method"] != "combined"], key, pd.read_parquet(MAIN_CALIBRATED))

    OUT.mkdir(parents=True, exist_ok=True)
    graded.to_csv(OUT / f"blind_{which}.tsv", sep="\t", index=False)
    intro = (f"Blind run. Each protein was given an id, its sequence and AlphaFold model were "
             f"stripped of every accession, name and organism, and the stripped files were "
             f"checked for leftovers before the search. The answer key was read only to mask "
             f"each protein's own cluster out of the hits and, after the calls were written, "
             f"to grade them.\n\nAgainst the main run for the same proteins: "
             f"{check['labels_both']} labels in both, {check['only_blind']} only blind, "
             f"{check['only_main']} only main, largest difference in the step 6 score "
             f"{check['largest_raw_score_difference']:.3g}. Calibrated chances can differ, "
             f"the blind run refits calibration without these proteins.")
    if has_truth:
        intro += "\n\n" + rp.summary(graded)
    (OUT / f"blind_{which}.md").write_text(
        rp.page(graded, f"Blind run, {which} set", intro, has_truth), encoding="utf-8")

    print(f"check against the main run: {check}")
    if has_truth:
        print(rp.summary(graded))
    print(f"saved {OUT / f'blind_{which}.md'} and {OUT / f'blind_{which}.tsv'}")


if __name__ == "__main__":
    main()
