##### Step 5 - Mask self hits and close homologs #####

### What this does ###

# Masks self-hits and close homologs so recovery is not trivial. Masks both self
# hits (query and target are the same accession) and all hits in the cluster of the 
# the query using cluster information from step 2.

### Usage ###

# python workflow/scripts/transfer.py --config config/config.yaml

### Output ###

# results/hits_masked.parquet  query target evalue bits alntmscore method (hmmer diamon or foldseek)

### Notes ###

# In output file, the alntmscore is zero for all sequence based hits
# Queries where no hits survive masking remain dark

import argparse
import csv
import pandas as pd
from collections import defaultdict

#import yaml

### Helpers ###

def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def load_fs_hits(path):
    by_query = defaultdict(list)
    with open(path, newline="", encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            print(float(f[2]))
            by_query[f[0]].append({"target": f[1], "evalue": float(f[2]), "bits": float(f[3]), "alntmscore": float(f[4])})
    return by_query
    
def load_seq_hits(path):
    by_query = defaultdict(list)
    with open(path, newline="", encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            by_query[f[0]].append({"target": f[1], "evalue": float(f[2]), "bits": float(f[3]), "method": f[4]})
    return by_query
    
def main():
	ap = argparse.ArgumentParser(description="")
	ap.add_argument("--config", required=True)
	ap.add_argument("--foldseek", default="results/foldseek_hits.m8")
	ap.add_argument("--sequence", default="results/seq_hits.m8")
	ap.add_argument("--clusters", default="results/clusters.tsv")
	ap.add_argument("--outdir", default="results")
	args = ap.parse_args()
    
    ### Cluster membership ###
    
	cluster_of = {}
	for r in read_tsv(args.clusters):
		cluster_of[r["accession"]] = r["cluster_id"]
	
	masked_hits = {"query": [], "target": [], "evalue": [], "bits": [], "alntmscore": [], "method": []}

	### Foldseek masking ###
	fs_by_query = load_fs_hits(args.foldseek)
	
	fs_dark = []
	print("---Foldseek hits---")

	for q in fs_by_query:
		cid = cluster_of.get(q, "")
		raw = fs_by_query.get(q, [])
        
		total_kept = 0
		for h in raw:
			target = h["target"]
			if target != q and cluster_of.get(target) != cid:
				total_kept += 1
				masked_hits["query"].append(q)
				masked_hits["target"].append(target)
				masked_hits["evalue"].append(h["evalue"])
				masked_hits["bits"].append(h["bits"])
				masked_hits["alntmscore"].append(h["alntmscore"])
				masked_hits["method"].append("foldseek")
		
		total_raw = len(raw)
		total_masked = total_raw - total_kept
		print(q)
		if total_kept > 0:
			print(f"Hits masked: {total_masked} of {total_raw}")
		else:
			fs_dark.append(q)
			print("Query is dark - all hits masked")
			
		print()
	
	### Sequence masking ###
	seq_by_query = load_seq_hits(args.sequence)
	
	seq_dark = []
	print("---Sequence hits---")
	print()
	for q in seq_by_query:
		cid = cluster_of.get(q, "")
		raw = seq_by_query.get(q, [])
        
		total_kept = 0
		for h in raw:
			target = h["target"]
			if target != q and cluster_of.get(target) != cid:
				total_kept += 1
				masked_hits["query"].append(q)
				masked_hits["target"].append(target)
				masked_hits["evalue"].append(h["evalue"])
				masked_hits["bits"].append(h["bits"])
				masked_hits["alntmscore"].append(0)
				masked_hits["method"].append(h["method"])
		
		total_raw = len(raw)
		total_masked = total_raw - total_kept
		print(q)
		if total_kept > 0:
			print(f"Hits masked: {total_masked} of {total_raw}")
		else:
			seq_dark.append(q)
			print("Query is dark - all hits masked")
		print()
	
	print(f"{len(seq_dark)} sequence dark queries")
	print(f"{len(fs_dark)} structural dark queries")

	print("Queries recovered by structural search")
	for q in seq_dark:
		if q not in fs_dark:
			print(q)

	pd.DataFrame(masked_hits).to_parquet(args.outdir + "/hits_masked.parquet")
			
if __name__ == "__main__":
    main()
