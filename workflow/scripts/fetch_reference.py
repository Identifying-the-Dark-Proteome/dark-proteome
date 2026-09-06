##### Step 1b - Get the reference set #####

### What this does ###

# pulls the reference we search against: reviewed swiss-prot
# sequences and labels only, this is a small download, roughly 100-300 MB
# structures do NOT come from here, foldseek ships a prebuilt swiss-prot
# structure database and step 4 pulls that instead

### Usage ###

# python workflow/scripts/fetch_reference.py --config config/config.yaml
# python workflow/scripts/fetch_reference.py --config config/config.yaml --taxon 83333

### Notes ###

# the brief says start from the swiss-prot alphafold subset, this is that
# a narrow reference makes proteins look dark for the wrong reason, so we
# take all of swiss-prot rather than a handful of model organisms
# --taxon narrows it for a fast test run, leave it off for the real thing
# labels go through schema.py so they match the query loader exactly
# fasta headers are rewritten to the bare accession, uniprot ships
# >sp|P00698|LYSC_CHICK which would not join against labels.tsv
# --normalize-only rewrites the headers of a file already on disk, no download


import argparse
import sys
import time
from pathlib import Path

import requests
import yaml

sys.path.insert(0, str(Path(__file__).parent))
import schema


### Settings ###

STREAM = "https://rest.uniprot.org/uniprotkb/stream"
TIMEOUT = 600
CHUNK = 1 << 20


### Download ###

def stream_to_file(params, path, label):
    # written in chunks, these files are too big to hold in memory
    n = 0
    with requests.get(STREAM, params=params, stream=True, timeout=TIMEOUT) as r:
        r.raise_for_status()
        with open(path, "wb") as fh:
            for chunk in r.iter_content(CHUNK):
                fh.write(chunk)
                n += len(chunk)
                print(f"\r  {label}: {n / 1e6:.0f} MB", end="", flush=True)
    print()
    return n


def accession_of(header):
    # >sp|P00698|LYSC_CHICK ...  ->  P00698
    # >P00698 ...                ->  P00698
    first = header.lstrip(">").split()[0]
    parts = first.split("|")
    return parts[1] if len(parts) >= 3 else parts[0]


def normalise_fasta(path):
    # rewrite headers in place so the accession is the record id everywhere
    tmp = path.with_suffix(".tmp")
    n = 0
    with open(path, encoding="utf-8") as src, open(tmp, "w", newline="\n") as dst:
        for line in src:
            if line.startswith(">"):
                dst.write(f">{accession_of(line)}\n")
                n += 1
            else:
                dst.write(line)
    tmp.replace(path)
    return n


def normalise_labels(raw, out):
    # uniprot tsv headers are not our headers, everything goes through schema.py
    n = 0
    with open(raw, encoding="utf-8") as src, open(out, "w", newline="\n") as dst:
        dst.write("\t".join(schema.LABEL_COLUMNS) + "\n")
        next(src)  # drop uniprot's header row
        for line in src:
            if not line.strip():
                continue
            row = schema.from_tsv_line(line)
            dst.write("\t".join(str(row[c]) for c in schema.LABEL_COLUMNS) + "\n")
            n += 1
    return n


### Main ###

def main():
    ap = argparse.ArgumentParser(description="fetch the swiss-prot reference set")
    ap.add_argument("--config", required=True)
    ap.add_argument("--outdir", default="resources/reference")
    ap.add_argument("--taxon", help="ncbi taxid, narrows the set for a test run")
    ap.add_argument("--normalize-only", action="store_true",
                    help="rewrite fasta headers of the file already on disk, no download")
    args = ap.parse_args()

    if args.normalize_only:
        fa = Path(args.outdir) / "proteome.fasta"
        if not fa.exists():
            print(f"{fa} not found")
            return
        print(f"rewriting headers in {fa}")
        print(f"  {normalise_fasta(fa)} records now keyed by bare accession")
        return

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)["reference"]

    taxon = args.taxon or cfg.get("taxon")
    query = "(reviewed:true)"
    if taxon:
        query += f" AND (organism_id:{taxon})"

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print(f"query: {query}")
    if not taxon:
        print("all of swiss-prot, expect a few hundred MB and several minutes")

    ### Sequences ###

    t0 = time.time()
    stream_to_file({"query": query, "format": "fasta"},
                   outdir / "proteome.fasta", "sequences")
    n_fa = normalise_fasta(outdir / "proteome.fasta")
    print(f"  headers rewritten to bare accession: {n_fa} records")

    ### Labels ###

    raw = outdir / "labels_raw.tsv"
    stream_to_file({"query": query, "format": "tsv",
                    "fields": schema.UNIPROT_TSV_FIELDS}, raw, "labels")

    n = normalise_labels(raw, outdir / "labels.tsv")
    raw.unlink()

    ### Summary ###

    size = sum(f.stat().st_size for f in outdir.rglob("*") if f.is_file())
    print(f"\nreference: {n} entries, {size / 1e6:.0f} MB, {time.time() - t0:.0f}s")
    print("structures are not downloaded here")
    print("step 4 pulls the prebuilt foldseek database instead:")
    print("  foldseek databases Alphafold/Swiss-Prot resources/foldseek_db tmp")


if __name__ == "__main__":
    main()
