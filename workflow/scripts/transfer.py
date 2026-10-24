##### Step 6 - Transfer labels #####

### What this does ###

# Transfers labels (EC, pfam, and GO terms) for the top surviving hits and attaches
# a confidence score. Annotation labels were gathered in Step 1.

### Usage ###

# workflow/scripts/transfer.py --config config/config.yaml

### Output ###

# results/predictions.parquet

### Notes ###

# Top sequence hits defined by lowest e-value, and top struture hits defined by largest alntmscore (tm-score)
# Confidence score using bit score for sequence searches and alntmscore for structure searches

### Settings, transfer in config ###

# top_hits     how many surviving hits per query and method vote on a label
# scheme       how a label is scored
#   share      summed bit or TM score of the top hits carrying the label, divided by
#              the total for the top hits. measures agreement only, a lone weak hit
#              scores 1.0. the original step 6 score
#   share_q    share times the quality of the best top hit, so weak hits score low
#   max_q      the quality of the best top hit carrying the label
# quality      foldseek, TM-score. sequence, bit score over the query's self bit score
#              from the unmasked hit file, the blast score ratio. both 0 to 1
# min_tm       foldseek hits below this TM-score are dropped before ranking
# max_evalue   hits above this e value are dropped before ranking, null keeps all.
#              lets step 4 search wide once and the cut be tuned here
# the defaults are the original step 6, share, 10 hits, no TM cut
# tune_transfer.py picks these on the dev split, they are set per method

### Notes on the rewrite ###

# vectorised so tune_transfer.py can run it many times, same output as the
# original loop at the default settings, checked on the 2026-10-24 run
# ties keep file order, as pandas nlargest and nsmallest did


import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import yaml


### Settings ###

TYPES = ["ec", "pfam", "go_terms"]
DEFAULTS = {"top_hits": 10, "scheme": "share", "min_tm": 0.0, "max_evalue": None}


### Inputs ###

def get_label_table(file_name):
	# one row per reference protein, type and label
	raw = pd.read_csv(file_name, sep="\t", usecols=["accession"] + TYPES, dtype=str)
	parts = []
	for t in TYPES:
		col = raw[["accession", t]].dropna()
		col = col.assign(prediction=col[t].str.split(";")).explode("prediction")
		col = col[col["prediction"].str.len() > 0]
		parts.append(pd.DataFrame({"target": col["accession"], "type": t,
		                           "prediction": col["prediction"]}))
	table = pd.concat(parts, ignore_index=True)
	labelled = set(raw["accession"])
	return table, labelled


def get_self_bits(seq_path):
	# query -> method -> bit score of the query against itself, unmasked file
	if not seq_path or not Path(seq_path).exists():
		return {}
	seq = pd.read_csv(seq_path, sep="\t", header=None,
	                  names=["query", "target", "evalue", "bits", "method"])
	own = seq[seq["query"] == seq["target"]]
	return own.groupby(["query", "method"])["bits"].max().to_dict()


def method_params(cfg, method):
	# transfer settings, a per method block overrides the shared ones
	tcfg = cfg.get("transfer", {})
	out = {k: tcfg.get(k, v) for k, v in DEFAULTS.items()}
	out.update(tcfg.get(method, {}) or {})
	return out


### Transfer ###

def top_hits(hits, method, p):
	h = hits[hits["method"] == method]
	if p.get("max_evalue") is not None:
		h = h[h["evalue"] <= float(p["max_evalue"])]
	if method == "foldseek":
		h = h[h["alntmscore"] >= p["min_tm"]]
		key = -h["alntmscore"]
	else:
		key = h["evalue"]
	h = h.assign(_key=key.values, _order=np.arange(len(h)))
	h = h.sort_values(["query", "_key", "_order"], kind="stable")
	h = h[h.groupby("query", sort=False).cumcount() < int(p["top_hits"])]
	return h.drop(columns=["_key", "_order"])


def transfer(hits, label_table, labelled, params, self_bits=None):
	# hits: hits_masked rows. params: method -> settings. returns predictions
	self_bits = self_bits or {}
	out = []
	for method in sorted(hits["method"].unique()):
		p = params[method]
		top = top_hits(hits, method, p)
		top = top[top["target"].isin(labelled)]
		if top.empty:
			continue
		weight = top["alntmscore"] if method == "foldseek" else top["bits"]
		if method == "foldseek":
			quality = top["alntmscore"].clip(upper=1.0)
		else:
			own = [self_bits.get((q, method), np.nan) for q in top["query"]]
			quality = (top["bits"] / np.array(own, dtype=float)).clip(upper=1.0).fillna(0.0)
		top = top.assign(_w=weight.values, _q=quality.values)
		totals = top.groupby("query")["_w"].sum()
		best = top.groupby("query")["_q"].max()

		lab = top[["query", "target", "_w", "_q"]].merge(label_table, on="target")
		grouped = lab.groupby(["query", "type", "prediction"], sort=False)
		scores = grouped.agg(w=("_w", "sum"), q=("_q", "max")).reset_index()
		share = scores["w"] / scores["query"].map(totals)
		if p["scheme"] == "share":
			score = share
		elif p["scheme"] == "share_q":
			score = share * scores["query"].map(best)
		elif p["scheme"] == "max_q":
			score = scores["q"]
		else:
			raise ValueError(f"unknown scheme {p['scheme']}")
		out.append(pd.DataFrame({"query": scores["query"], "prediction": scores["prediction"],
		                         "type": scores["type"], "score": score.astype(float),
		                         "method": method}))
	return pd.concat(out, ignore_index=True)


### Main ###

def main():
	ap = argparse.ArgumentParser(description="step 6, transfer labels from hits")
	ap.add_argument("--config", required=True)
	ap.add_argument("--hits", default="results/hits_masked.parquet")
	ap.add_argument("--labels", default="resources/reference/labels.tsv")
	ap.add_argument("--sequence", default="results/seq_hits.m8",
	                help="unmasked sequence hits, for the self bit scores")
	ap.add_argument("--outdir", default="results")
	args = ap.parse_args()

	with open(args.config) as fh:
		cfg = yaml.safe_load(fh)

	hits = pd.read_parquet(args.hits)
	table, labelled = get_label_table(args.labels)
	params = {m: method_params(cfg, m) for m in hits["method"].unique()}
	for m, p in sorted(params.items()):
		print(f"{m:9} top_hits {p['top_hits']}  scheme {p['scheme']}  min_tm {p['min_tm']}  "
		      f"max_evalue {p['max_evalue']}")

	predictions = transfer(hits, table, labelled, params, get_self_bits(args.sequence))
	predictions.to_parquet(Path(args.outdir) / "predictions.parquet")

	n = predictions.groupby("method")["query"].nunique()
	print("queries with a label: " + ", ".join(f"{m} {v}" for m, v in n.items()))
	print(f"{len(predictions)} labels written to {Path(args.outdir) / 'predictions.parquet'}")


if __name__ == "__main__":
	main()
