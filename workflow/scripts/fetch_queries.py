##### Step 1a - Get the query sets #####

### What this does ###

# builds the three sets of proteins we test the pipeline with
#   known - twelve well characterised controls, we know the answer, these get scored
#   dark  - uncharacterised, nobody knows the answer, these go in the demo
#   bench - the scored benchmark, sampled by select_benchmark.py, see config
# pulls sequence, labels and the alphafold model for every one of them
# holds the known labels back in truth_labels.tsv so step 7 has something to score

### Usage ###

# python workflow/scripts/fetch_queries.py --config config/config.yaml
# python workflow/scripts/fetch_queries.py --config config/config.yaml --preview

### Notes ###

# download only, we never run alphafold
# known and dark are fixed lists in the config, bench is the committed
# config/benchmark.tsv, all three chosen once and written down
# the dark set was picked with a one off script kept outside the repo,
# the selection rule is recorded in the config comments
# dark proteins have no truth labels, that is the point, step 7 skips them
# already downloaded models are skipped, safe to rerun


import argparse
import csv
import sys
import time
from collections import Counter
from pathlib import Path

import requests
import yaml
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

sys.path.insert(0, str(Path(__file__).parent))
import schema


### Settings ###

UNIPROT = "https://rest.uniprot.org/uniprotkb/{acc}.json"
ALPHAFOLD = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"

PAUSE = 0.2
RETRIES = 3
TIMEOUT = 30


### Http ###

def get_json(url):
    for attempt in range(RETRIES):
        try:
            r = requests.get(url, timeout=TIMEOUT)
            if r.status_code == 200:
                return r.json()
            if r.status_code == 404:
                return None
        except requests.RequestException:
            pass
        time.sleep(2 ** attempt)
    print(f"  gave up on {url}", file=sys.stderr)
    return None


### Alphafold ###

def mean_plddt(path):
    # alphafold stores per residue plddt in the b factor column
    d = MMCIF2Dict(str(path))
    ca = [float(v) for v, a in zip(d["_atom_site.B_iso_or_equiv"],
                                   d["_atom_site.label_atom_id"]) if a == "CA"]
    return round(sum(ca) / len(ca), 2) if ca else ""


def fetch_model(acc, model_dir):
    meta = get_json(ALPHAFOLD.format(acc=acc))
    if not meta:
        return {"has_model": "no", "mean_plddt": "", "af_version": ""}

    rec = meta[0]
    path = model_dir / f"{acc}.cif"
    if not path.exists() or path.stat().st_size == 0:
        try:
            r = requests.get(rec["cifUrl"], timeout=TIMEOUT)
            r.raise_for_status()
            path.write_bytes(r.content)
        except requests.RequestException:
            return {"has_model": "download_failed", "mean_plddt": "", "af_version": ""}

    return {"has_model": "yes", "mean_plddt": mean_plddt(path),
            "af_version": rec.get("latestVersion", "")}


### Bench ###

def read_bench(path):
    # the committed list from select_benchmark.py, empty until that has run
    if not path.exists():
        print(f"{path} not found, no bench set. run select_benchmark.py first")
        return []
    with open(path, newline="", encoding="utf-8") as fh:
        return [r["accession"] for r in csv.DictReader(fh, delimiter="\t")]


### Writers ###

def write_fasta(rows, path):
    with open(path, "w", newline="\n") as fh:
        for r in rows:
            fh.write(f">{r['accession']} {r['name']}\n")
            seq = r["sequence"]
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


def write_tsv(rows, path, columns):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, delimiter="\t",
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


### Main ###

def main():
    ap = argparse.ArgumentParser(description="fetch the known and dark query sets")
    ap.add_argument("--config", required=True)
    ap.add_argument("--outdir", default="resources/queries")
    ap.add_argument("--preview", action="store_true",
                    help="list what would be fetched and stop")
    args = ap.parse_args()

    with open(args.config) as fh:
        full_cfg = yaml.safe_load(fh)
    cfg = full_cfg["query_sets"]

    known_accs = cfg["known"]
    dark_accs = cfg["dark"]["accessions"]
    cutoff = cfg.get("plddt_split", 70)
    bench_on = full_cfg["benchmark"].get("enabled", True)
    bench_accs = read_bench(Path(full_cfg["benchmark"]["accessions"])) if bench_on else []
    if not bench_on:
        print("benchmark.enabled is false, known and dark only")

    print(f"known: {len(known_accs)}   dark: {len(dark_accs)}   bench: {len(bench_accs)}")
    if args.preview:
        print("  known " + " ".join(known_accs))
        print("  dark  " + " ".join(dark_accs))
        print(f"  bench {len(bench_accs)} from the benchmark file")
        print("\npreview only, nothing downloaded")
        return

    wanted = ([(a, "known") for a in known_accs] + [(a, "dark") for a in dark_accs]
              + [(a, "bench") for a in bench_accs])

    outdir = Path(args.outdir)
    model_dir = outdir / "models"
    model_dir.mkdir(parents=True, exist_ok=True)

    labels, queries, truth, missing = [], [], [], []

    for i, (acc, which) in enumerate(wanted, 1):
        print(f"[{i}/{len(wanted)}] {acc} ({which})")

        entry = get_json(UNIPROT.format(acc=acc))
        if entry is None:
            print("  not found in uniprot, skipping")
            missing.append(acc)
            continue

        row = schema.from_json_entry(entry)
        labels.append(row)

        model = fetch_model(acc, model_dir)
        p = model["mean_plddt"]

        queries.append({
            "accession": acc,
            "set": which,
            "has_model": model["has_model"],
            "mean_plddt": p,
            "n_go_experimental": schema.count_experimental(row["go_evidence"]),
            "structure_class": ("" if p == "" else
                                "folded" if float(p) >= cutoff else "disordered"),
            # dark proteins have no answer to check against, step 7 must skip them
            "scoreable": "no" if which == "dark" else "yes",
        })

        if which != "dark":
            truth.append(row)

        time.sleep(PAUSE)

    ### Write ###

    write_fasta(labels, outdir / "queries.fasta")
    write_tsv(labels, outdir / "labels.tsv", schema.LABEL_COLUMNS)
    write_tsv(queries, outdir / "queries.tsv", schema.QUERY_COLUMNS)
    write_tsv(truth, outdir / "truth_labels.tsv", schema.TRUTH_COLUMNS)

    ### Summary ###

    n_model = sum(1 for q in queries if q["has_model"] == "yes")
    organisms = {r["organism"] for r in labels if r["organism"]}
    low = [q["accession"] for q in queries
           if q["mean_plddt"] != "" and float(q["mean_plddt"]) < cutoff]

    counts = Counter(q["set"] for q in queries)
    print(f"\nknown: {counts['known']}   dark: {counts['dark']}   "
          f"bench: {counts['bench']}   models: {n_model}/{len(queries)}")
    print(f"organisms: {len(organisms)}")
    print(f"truth labels written for the {len(truth)} known and bench proteins")
    if low:
        print(f"below pLDDT {cutoff}, likely disordered: {' '.join(low)}")
    if missing:
        print(f"not found: {' '.join(missing)}")


if __name__ == "__main__":
    main()
