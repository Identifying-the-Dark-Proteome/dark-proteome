##### Step 1a - Get the query sets #####

### What this does ###

# builds the two sets of proteins we test the pipeline with
#   known - well characterised, we know the answer, these get scored
#   dark  - uncharacterised, nobody knows the answer, these go in the demo
# pulls sequence, labels and the alphafold model for every one of them
# holds the known labels back in truth_labels.tsv so step 7 has something to score

### Usage ###

# python workflow/scripts/fetch_queries.py --config config/config.yaml
# python workflow/scripts/fetch_queries.py --config config/config.yaml --preview

### Notes ###

# download only, we never run alphafold
# --preview lists the dark candidates without downloading, look before you commit
# dark proteins have no truth labels, that is the point, step 7 skips them
# already downloaded models are skipped, safe to rerun


import argparse
import csv
import sys
import time
from pathlib import Path

import requests
import yaml
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

sys.path.insert(0, str(Path(__file__).parent))
import schema


### Settings ###

UNIPROT = "https://rest.uniprot.org/uniprotkb/{acc}.json"
SEARCH = "https://rest.uniprot.org/uniprotkb/search"
ALPHAFOLD = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"

PAUSE = 0.2
RETRIES = 3
TIMEOUT = 30


### Http ###

def get_json(url, params=None):
    for attempt in range(RETRIES):
        try:
            r = requests.get(url, params=params, timeout=TIMEOUT)
            if r.status_code == 200:
                return r.json()
            if r.status_code == 404:
                return None
        except requests.RequestException:
            pass
        time.sleep(2 ** attempt)
    print(f"  gave up on {url}", file=sys.stderr)
    return None


def uniprot_search(query, limit):
    # returns a list of accessions matching a uniprot query string
    r = requests.get(SEARCH, timeout=TIMEOUT,
                     params={"query": query, "format": "list", "size": min(limit, 500)})
    r.raise_for_status()
    return r.text.split()[:limit]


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
                    help="list the dark candidates and stop")
    args = ap.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)["query_sets"]

    ### Resolve the dark set from a uniprot query ###

    print(f"searching uniprot for dark candidates")
    dark_accs = uniprot_search(cfg["dark"]["uniprot_query"], cfg["dark"]["n"])
    print(f"  {len(dark_accs)} candidates: {' '.join(dark_accs)}")

    if args.preview:
        print("\npreview only, nothing downloaded")
        print("edit query_sets.dark.uniprot_query in the config to change the search")
        return

    known_accs = cfg["known"]
    wanted = [(a, "known") for a in known_accs] + [(a, "dark") for a in dark_accs]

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
        n_exp = schema.count_experimental(row["go_evidence"])

        queries.append({
            "accession": acc,
            "set": which,
            "has_model": model["has_model"],
            "mean_plddt": model["mean_plddt"],
            "n_go_experimental": n_exp,
            # dark proteins have no answer to check against, step 7 must skip them
            "scoreable": "yes" if which == "known" else "no",
        })

        if which == "known":
            truth.append(row)

        time.sleep(PAUSE)

    ### Write ###

    write_fasta(labels, outdir / "queries.fasta")
    write_tsv(labels, outdir / "labels.tsv", schema.LABEL_COLUMNS)
    write_tsv(queries, outdir / "queries.tsv", schema.QUERY_COLUMNS)
    write_tsv(truth, outdir / "truth_labels.tsv", schema.TRUTH_COLUMNS)

    ### Summary ###

    n_known = sum(1 for q in queries if q["set"] == "known")
    n_dark = sum(1 for q in queries if q["set"] == "dark")
    n_model = sum(1 for q in queries if q["has_model"] == "yes")
    low = [q["accession"] for q in queries
           if q["mean_plddt"] != "" and float(q["mean_plddt"]) < 70]

    print(f"\nknown: {n_known}   dark: {n_dark}   models: {n_model}/{len(queries)}")
    print(f"truth labels written for the {len(truth)} known proteins only")
    if low:
        print(f"mean pLDDT below 70, likely disordered: {' '.join(low)}")
    if missing:
        print(f"not found: {' '.join(missing)}")


if __name__ == "__main__":
    main()
