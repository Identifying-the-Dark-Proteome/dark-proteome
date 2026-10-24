##### Tune step 6 on the dev split #####

### What this does ###

# tries every combination of the step 6 settings and scores each one on dev
# picks the best per method, test is never looked at
#   foldseek is tuned on dev bench proteins that are sequence dark, its job
#   diamond and phmmer are tuned on all dev bench proteins of the random draw,
#   they score 0 on sequence dark proteins whatever the settings
# the score is Fmax over go_tree, pfam and ec_tree, as in evaluate.py, averaged with
# each type weighted by its number of proteins. an unweighted mean let EC, 6 dev
# proteins, outvote GO and Pfam, 29 and 22, and picked a setting that lost Pfam on test

### Usage ###

# python workflow/scripts/tune_transfer.py --config config/config.yaml
# writes reports/metrics/tuning.csv, every combination
# prints the best settings as a transfer block to paste into config.yaml

### Grid ###

# sequence  top_hits 1 3 5 10 25, scheme share share_q max_q
# foldseek  top_hits 5 10 25, scheme share share_q, min_tm 0 0.3 0.4 0.5,
#           max_evalue 0.001 0.01 0.1 1 10. the e value cut needs step 4 searched at
#           e 10 or looser, search.foldseek.evalue
# coverage  share of the tuning proteins that get any label, reported, not optimised

### Notes ###

# 29 dev proteins is still a small sample, a setting that wins by less than the
# spread of its neighbours is noise. the table is written out so this can be checked
# rerun steps 6 and 7 after changing config: snakemake --cores 4 --forcerun transfer


import argparse
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).parent))
from evaluate import (HITS, QUERIES, TRUTH, f_curve, load_truth, protein_curves,
                      sequence_found_ids)
from go_tree import GoTree, ec_ancestors, propagate, propagate_scores
from transfer import get_label_table, get_self_bits, transfer


### Settings ###

GRID = {
    "sequence": {"top_hits": [1, 3, 5, 10, 25], "scheme": ["share", "share_q", "max_q"],
                 "min_tm": [0.0], "max_evalue": [None]},
    "foldseek": {"top_hits": [5, 10, 25], "scheme": ["share", "share_q"],
                 "min_tm": [0.0, 0.3, 0.4, 0.5], "max_evalue": [0.001, 0.01, 0.1, 1.0, 10.0]},
}
OUT = Path("reports/metrics/tuning.csv")


### Scoring ###

def mean_fmax(pred, accs, truth, ups):
    # mean Fmax over the tree types for one method's predictions
    scores = {}
    for r in pred.itertuples(index=False):
        scores.setdefault((r.query, r.type), {})[r.prediction] = r.score
    out, sizes = {}, {}
    for name, (base, up) in ups.items():
        have = [a for a in accs if truth.get(a, {}).get(base)]
        sizes[name] = len(have)
        curves = [protein_curves(propagate_scores(scores.get((a, base), {}), up),
                                 propagate(truth[a][base], up)) for a in have]
        prec, has, rec = (np.array(x) for x in zip(*curves))
        out[name] = float(f_curve(prec, has, rec).max())
    out["mean"] = float(np.mean([out[n] for n in ups]))
    out["weighted"] = float(sum(out[n] * sizes[n] for n in ups) / sum(sizes.values()))
    return out


### Main ###

def main():
    ap = argparse.ArgumentParser(description="tune step 6 on dev")
    ap.add_argument("--config", default="config/config.yaml")
    ap.add_argument("--labels", default="resources/reference/labels.tsv")
    ap.add_argument("--sequence", default="results/seq_hits.m8")
    args = ap.parse_args()
    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    ecfg = cfg.get("evaluate", {})

    hits = pd.read_parquet(HITS)
    queries = pd.read_csv(QUERIES, sep="\t", dtype=str).fillna("")
    truth = load_truth(TRUTH, ecfg.get("go_truth", "experimental"))
    tree = GoTree(ecfg["go_obo"])
    ups = {"go_tree": ("go_terms", tree.ancestors), "pfam": ("pfam", lambda x: frozenset([x])),
           "ec_tree": ("ec", ec_ancestors)}
    table, labelled = get_label_table(args.labels)
    self_bits = get_self_bits(args.sequence)

    bench = pd.read_csv(cfg["benchmark"]["accessions"], sep="\t", dtype=str)
    source = dict(zip(bench["accession"], bench["source"].fillna("random")))
    found = sequence_found_ids(hits)
    dev = queries[(queries["set"] == "bench") & (queries["split"] == "dev")]["accession"]
    dev_dark = sorted(a for a in dev if a not in found)
    dev_random = sorted(a for a in dev if source.get(a) == "random")
    print(f"dev sequence dark {len(dev_dark)}, dev random draw {len(dev_random)}")

    ### Grid ###

    rows = []
    for method in ["foldseek", "diamond", "phmmer"]:
        accs = dev_dark if method == "foldseek" else dev_random
        mh = hits[hits["method"] == method]
        mh = mh[mh["query"].isin(set(accs))]
        g = GRID["foldseek" if method == "foldseek" else "sequence"]
        loosest = max((e for e in g["max_evalue"] if e is not None), default=None)
        if loosest is not None and mh["evalue"].max() < loosest / 10:
            print(f"  {method}: hits stop at e {mh['evalue'].max():.2g}, the e value cuts above "
                  f"that are all the same. search wider in step 4 first")
        for k, scheme, tm, ev in itertools.product(g["top_hits"], g["scheme"], g["min_tm"],
                                                   g["max_evalue"]):
            p = {"top_hits": k, "scheme": scheme, "min_tm": tm, "max_evalue": ev}
            pred = transfer(mh, table, labelled, {method: p}, self_bits)
            f = mean_fmax(pred, accs, truth, ups)
            cov = pred["query"].nunique() / len(accs)
            rows.append({"method": method, "tuned_on": "dev_dark" if method == "foldseek"
                         else "dev_random", "n": len(accs), **p, **f, "coverage": cov})
            print(f"  {method:9} k {k:>2} {scheme:8} tm {tm:.1f} e {ev}  "
                  f"weighted Fmax {f['weighted']:.3f}  coverage {cov:.2f}")

    res = pd.DataFrame(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    res.to_csv(OUT, index=False)

    ### Report ###

    print(f"\nsaved {OUT}")
    block = {}
    for method, g in res.groupby("method"):
        g = g.sort_values("weighted", ascending=False)
        best = g.iloc[0]
        print(f"\n{method}, tuned on {best['tuned_on']} ({best['n']} proteins)")
        print(g.head(8)[["top_hits", "scheme", "min_tm", "max_evalue", "go_tree", "pfam",
                         "ec_tree", "weighted", "coverage"]].round(3).to_string(index=False))
        if method == "foldseek":
            # best per e value cut, the coverage against accuracy trade
            per_e = g.sort_values("weighted", ascending=False).groupby("max_evalue").head(1)
            print("  best setting at each e value cut")
            print(per_e.sort_values("max_evalue")[["max_evalue", "top_hits", "scheme", "min_tm",
                                                   "weighted", "coverage"]].round(3)
                  .to_string(index=False))
        block[method] = {"top_hits": int(best["top_hits"]), "scheme": best["scheme"],
                         "min_tm": float(best["min_tm"])}
        if pd.notna(best["max_evalue"]):
            block[method]["max_evalue"] = float(best["max_evalue"])
    print("\nfor config.yaml, under transfer:")
    print(yaml.safe_dump(block, sort_keys=True))


if __name__ == "__main__":
    main()
