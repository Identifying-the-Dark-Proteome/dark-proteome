##### Step 1 - Get the data #####

### What this does ###

# takes a list of uniprot accessions
# pulls sequence, GO terms, EC numbers and pfam from uniprot
# downloads the matching alphafold model
# writes proteome.fasta, labels.tsv and models_meta.tsv into resources/

### Usage ###

# python workflow/scripts/fetch_data.py --config config/config.yaml --outdir resources
# python workflow/scripts/fetch_data.py --accessions P00698 P00760 --outdir resources

### Notes ###

# downloads only, we never run alphafold
# already downloaded files are skipped, safe to rerun
# a protein with no alphafold model is kept but flagged in models_meta.tsv


import argparse
import csv
import sys
import time
from pathlib import Path

import requests
import yaml
from Bio.PDB.MMCIF2Dict import MMCIF2Dict


### Settings ###

UNIPROT = "https://rest.uniprot.org/uniprotkb/{acc}.json"
ALPHAFOLD = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"

# these are public apis, do not hammer them
PAUSE = 0.2
RETRIES = 3
TIMEOUT = 30


### Http helpers ###

def get_json(url):
    # returns the parsed json, or None if the entry does not exist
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


def download(url, path):
    # skip if we already have it
    if path.exists() and path.stat().st_size > 0:
        return True
    for attempt in range(RETRIES):
        try:
            r = requests.get(url, timeout=TIMEOUT)
            if r.status_code == 200:
                path.write_bytes(r.content)
                return True
        except requests.RequestException:
            pass
        time.sleep(2 ** attempt)
    return False


### Uniprot parsing ###

def parse_entry(entry):
    # pulls the fields we need out of the uniprot json
    acc = entry["primaryAccession"]
    desc = entry.get("proteinDescription", {})
    rec = desc.get("recommendedName", {})

    go, evidence, pfam = [], [], []
    for x in entry.get("uniProtKBCrossReferences", []):
        if x["database"] == "GO":
            go.append(x["id"])
            code = ""
            for p in x.get("properties", []):
                if p["key"] == "GoEvidenceType":
                    # comes through as "IDA:UniProtKB", we only want the code
                    code = p["value"].split(":")[0]
            evidence.append(code)
        elif x["database"] == "Pfam":
            pfam.append(x["id"])

    return {
        "accession": acc,
        "name": rec.get("fullName", {}).get("value", ""),
        "organism": entry.get("organism", {}).get("scientificName", ""),
        "tax_id": entry.get("organism", {}).get("taxonId", ""),
        "length": entry["sequence"]["length"],
        "sequence": entry["sequence"]["value"],
        "ec": ";".join(e["value"] for e in rec.get("ecNumbers", [])),
        "pfam": ";".join(pfam),
        "go_terms": ";".join(go),
        "go_evidence": ";".join(evidence),
    }


### Alphafold ###

def mean_plddt(cif_path):
    # alphafold puts the per residue plddt in the b factor column
    d = MMCIF2Dict(str(cif_path))
    b = d["_atom_site.B_iso_or_equiv"]
    atom = d["_atom_site.label_atom_id"]
    ca = [float(v) for v, a in zip(b, atom) if a == "CA"]
    if not ca:
        return ""
    return round(sum(ca) / len(ca), 2)


def fetch_model(acc, model_dir):
    # returns a row for models_meta.tsv
    meta = get_json(ALPHAFOLD.format(acc=acc))
    if not meta:
        return {"accession": acc, "model_file": "", "af_version": "",
                "mean_plddt": "", "has_model": "no"}

    rec = meta[0]
    path = model_dir / f"{acc}.cif"
    if not download(rec["cifUrl"], path):
        return {"accession": acc, "model_file": "", "af_version": "",
                "mean_plddt": "", "has_model": "download_failed"}

    return {
        "accession": acc,
        "model_file": str(path.as_posix()),
        "af_version": rec.get("latestVersion", ""),
        "mean_plddt": mean_plddt(path),
        "has_model": "yes",
    }


### Writers ###

def write_fasta(rows, path):
    with open(path, "w", newline="\n") as fh:
        for r in rows:
            # accession is the record id, everything else is after the space
            fh.write(f">{r['accession']} {r['name']} OS={r['organism']}\n")
            for i in range(0, len(r["sequence"]), 60):
                fh.write(r["sequence"][i:i + 60] + "\n")


def write_tsv(rows, path, columns):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, delimiter="\t",
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


### Main ###

def main():
    ap = argparse.ArgumentParser(description="fetch sequences, labels and alphafold models")
    ap.add_argument("--accessions", nargs="+", help="uniprot accessions")
    ap.add_argument("--config", help="config file holding dev_set")
    ap.add_argument("--outdir", default="resources")
    args = ap.parse_args()

    accs = args.accessions
    if not accs and args.config:
        with open(args.config) as fh:
            accs = yaml.safe_load(fh)["dev_set"]
    if not accs:
        ap.error("give --accessions or --config")

    outdir = Path(args.outdir)
    model_dir = outdir / "models"
    model_dir.mkdir(parents=True, exist_ok=True)

    labels, meta, missing = [], [], []

    for i, acc in enumerate(accs, 1):
        print(f"[{i}/{len(accs)}] {acc}")

        entry = get_json(UNIPROT.format(acc=acc))
        if entry is None:
            # bad accession, or it was merged into another entry
            print(f"  not found in uniprot, skipping")
            missing.append(acc)
            continue
        labels.append(parse_entry(entry))

        meta.append(fetch_model(acc, model_dir))
        time.sleep(PAUSE)

    write_fasta(labels, outdir / "proteome.fasta")
    write_tsv(labels, outdir / "labels.tsv",
              ["accession", "name", "organism", "tax_id", "length",
               "ec", "pfam", "go_terms", "go_evidence"])
    write_tsv(meta, outdir / "models_meta.tsv",
              ["accession", "model_file", "af_version", "mean_plddt", "has_model"])

    ### Summary ###

    n_model = sum(1 for m in meta if m["has_model"] == "yes")
    print(f"\nwrote {len(labels)} entries to {outdir}")
    print(f"alphafold models: {n_model}/{len(labels)}")
    if missing:
        print(f"not found: {' '.join(missing)}")


if __name__ == "__main__":
    main()
