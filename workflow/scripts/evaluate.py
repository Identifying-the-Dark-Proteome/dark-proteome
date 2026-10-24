##### Step 7 - Evaluate #####

### What this does ###

# scores the transferred labels against the truth for every scoreable query
# the headline is uplift, foldseek minus the best sequence method, on the bench
# proteins that are sequence dark, the question the brief asks
#   how often does structure recover the right function where sequence fails
# writes reports/metrics/metrics.csv, one row per set, split, subset, method, type
# writes reports/metrics/uplift.csv, one row per set, split, subset, type
# writes reports/metrics/fmax.csv and fmax_uplift.csv, the CAFA style scores
# writes reports/metrics/calibration.csv, raw and calibrated error per method

### Usage ###

# python workflow/scripts/evaluate.py --config config/config.yaml

### Definitions ###

# sets      known, the twelve controls. bench, the sampled benchmark. dark is
#           never scored, it has no truth
# subsets   all. sequence_dark, masked diamond and phmmer return no hit at all.
#           sequence_found, the rest
#           bench all and sequence_found use the random draw only. the dark_enriched
#           proteins were picked for being dark, so they only count in sequence_dark
#           sequence dark is decided here from hits_masked.parquet, after step 5,
#           not from the step 3 screen, so phmmer counts too
# truth     ec and pfam as uniprot has them. GO only with experimental evidence
#           when evaluate.go_truth is experimental. electronic GO terms were often
#           assigned by sequence similarity, scoring against them hands the
#           sequence baseline labels it partly made itself
# scoring   micro averaged over proteins, every predicted label counts, exact match
#           a protein with no truth of a type is skipped for that type, not a miss
# intervals 95% bootstrap over proteins, evaluate.bootstrap resamples, seeded
#           uplift intervals resample the same proteins for both methods, paired

### Fmax ###

# the exact F1 above counts every transferred label, whatever its score, and only
# an exact match is right. Fmax is the CAFA standard and fixes both
#   a threshold tau is swept over the transfer score, labels below it are dropped
#   precision is averaged over proteins with a label above tau, recall over all
#   Fmax is the best F over tau, picked for each method on its own, so no method
#   is held to a cutoff tuned for another
# five types. ec, pfam, go_terms exact as above. ec_tree and go_tree add every
# parent term to the truth and the predictions, a parent takes the best score of
# its children, so a right but less specific label earns partial credit
# go_tree needs go-basic.obo, evaluate.go_obo, go_tree.py downloads it
# the tau for Fmax is picked on the same proteins it is reported on, as in CAFA,
# so it is a ceiling. f1_at_dev_tau applies the tau picked on dev to test instead

### Calibrated scores and the combined answer ###

# reads results/predictions_calibrated.parquet from calibrate.py, falls back to the
# raw step 6 file if it is missing. calibration fixes what a score means, Fmax and
# coverage barely move
# combined is the answer an app would give: every label any method transferred, at the
# highest calibrated chance any method gave it. only fair on calibrated scores, which
# share one scale. it is scored by Fmax only, the exact F1 table has no combined rows
# combined_uplift in fmax_uplift.csv is combined minus the best sequence method

### Notes ###

# exact GO match is strict, a correct parent or child term counts as wrong
# that is what go_tree is for
# pfam truth comes from hmm models, which favours the sequence side
# load_truth and parse_labels are shared with plot_evaluation and evaluate_shuffled


import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).parent))
import schema
from go_tree import GoTree, ec_ancestors, propagate, propagate_scores


### Settings ###

PREDICTIONS = Path("results/predictions_calibrated.parquet")
RAW_PREDICTIONS = Path("results/predictions.parquet")
CALIBRATION = Path("reports/metrics/calibration.csv")
HITS = Path("results/hits_masked.parquet")
QUERIES = Path("resources/queries/queries.tsv")
TRUTH = Path("resources/queries/truth_labels.tsv")
METRICS = Path("reports/metrics/metrics.csv")
UPLIFT = Path("reports/metrics/uplift.csv")

TYPES = ["ec", "pfam", "go_terms"]
METHODS = ["diamond", "phmmer", "foldseek"]
FMAX_METHODS = METHODS + ["combined"]
SEQUENCE = ["diamond", "phmmer"]
SETS = ["known", "bench"]
SPLITS = ["dev", "test"]
SUBSETS = ["all", "sequence_dark", "sequence_found"]
FMAX = Path("reports/metrics/fmax.csv")
FMAX_UPLIFT = Path("reports/metrics/fmax_uplift.csv")
TAUS = np.round(np.arange(0, 1.0001, 0.01), 2)
TREE_BASE = {"ec": "ec", "pfam": "pfam", "go_terms": "go_terms",
             "ec_tree": "ec", "go_tree": "go_terms"}


### Shared helpers ###

def parse_labels(value):
    # semicolon separated field into a set, empty or NA is an empty set
    if pd.isna(value):
        return set()
    return {x.strip() for x in str(value).split(";") if x.strip()}


def load_truth(path=TRUTH, go_truth="experimental"):
    # accession -> {type: set of labels}
    # GO terms are paired with their evidence codes by position
    truth = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    out = {}
    for r in truth.itertuples(index=False):
        go = [g for g in r.go_terms.split(";") if g]
        ev = r.go_evidence.split(";") if r.go_evidence else []
        if go_truth == "experimental":
            if len(ev) != len(go):
                print(f"  {r.accession}: GO and evidence lengths differ, GO left out")
                go = []
            else:
                go = [g for g, e in zip(go, ev) if e in schema.EXPERIMENTAL_EVIDENCE]
        out[r.accession] = {"ec": parse_labels(r.ec), "pfam": parse_labels(r.pfam),
                            "go_terms": set(go)}
    return out


def sequence_found_ids(hits):
    # queries with at least one surviving diamond or phmmer hit after the step 5 mask
    # every other scored query is sequence dark
    return set(hits.loc[hits["method"].isin(SEQUENCE), "query"])


### Per protein counts ###

def counts(predictions, truth, accessions):
    # one row per protein, method and type, tp fp fn and whether it predicted
    by = {k: set(g["prediction"]) for k, g in
          predictions.groupby(["query", "method", "type"])}
    rows = []
    for acc in accessions:
        for t in TYPES:
            actual = truth.get(acc, {}).get(t, set())
            if not actual:
                continue
            for m in METHODS:
                pred = by.get((acc, m, t), set())
                rows.append({"accession": acc, "method": m, "type": t,
                             "tp": len(pred & actual), "fp": len(pred - actual),
                             "fn": len(actual - pred), "predicted": int(bool(pred))})
    return pd.DataFrame(rows, columns=["accession", "method", "type", "tp", "fp",
                                       "fn", "predicted"])


def f1_of(tp, fp, fn):
    # works on scalars and numpy arrays, zero where undefined
    tp, fp, fn = (np.asarray(x, dtype=float) for x in (tp, fp, fn))
    p = np.divide(tp, tp + fp, out=np.zeros_like(tp), where=(tp + fp) > 0)
    r = np.divide(tp, tp + fn, out=np.zeros_like(tp), where=(tp + fn) > 0)
    f = np.divide(2 * p * r, p + r, out=np.zeros_like(tp), where=(p + r) > 0)
    return p, r, f


### Bootstrap ###

def matrix(c, accs):
    # proteins x methods arrays of tp fp fn, zeros where a method has no row
    idx = {a: i for i, a in enumerate(accs)}
    out = {k: np.zeros((len(accs), len(METHODS))) for k in ("tp", "fp", "fn")}
    for r in c.itertuples(index=False):
        j = METHODS.index(r.method)
        for k in out:
            out[k][idx[r.accession], j] = getattr(r, k)
    return out


def bootstrap(mat, n_boot, rng):
    # resample proteins, f1 per method per resample, shape n_boot x methods
    n = mat["tp"].shape[0]
    pick = rng.integers(0, n, size=(n_boot, n))
    sums = {k: v[pick].sum(axis=1) for k, v in mat.items()}
    return f1_of(sums["tp"], sums["fp"], sums["fn"])[2]


### Fmax helpers ###

def protein_curves(pred_scores, truth_set):
    # one protein, arrays over TAUS: precision, has a label, recall
    if pred_scores:
        labels = list(pred_scores)
        s = np.array([pred_scores[l] for l in labels])
        hit = np.array([l in truth_set for l in labels])
        above = s[None, :] >= TAUS[:, None]
        n_pred = above.sum(1)
        tp = (above & hit[None, :]).sum(1)
    else:
        n_pred = np.zeros(len(TAUS))
        tp = np.zeros(len(TAUS))
    has = n_pred > 0
    prec = np.divide(tp, n_pred, out=np.zeros(len(TAUS)), where=has)
    return prec, has.astype(float), tp / len(truth_set)


def f_curve(prec, has, rec):
    # arrays shaped (..., proteins, taus) -> F over taus, shape (..., taus)
    n_has = has.sum(-2)
    p = np.divide(prec.sum(-2), n_has, out=np.zeros_like(n_has), where=n_has > 0)
    r = rec.mean(-2)
    return np.divide(2 * p * r, p + r, out=np.zeros_like(p), where=(p + r) > 0)


def fmax_rows(cfg, predictions, truth, groups, rng, n_boot):
    # groups: (set, split, subset) -> accessions. returns fmax and uplift rows
    tree = None
    obo = Path(cfg.get("evaluate", {}).get("go_obo", ""))
    if obo.is_file():
        tree = GoTree(obo)
        print(f"GO tree from {obo}, release {tree.version}")
    else:
        print(f"{obo} not found, go_tree skipped, run go_tree.py to download it")
    up = {"ec": lambda x: frozenset([x]), "pfam": lambda x: frozenset([x]),
          "go_terms": lambda x: frozenset([x]), "ec_tree": ec_ancestors,
          "go_tree": tree.ancestors if tree else None}
    types = [t for t in TREE_BASE if up[t] is not None]

    scores = {}
    for r in predictions.itertuples(index=False):
        d = scores.setdefault((r.query, r.method, r.type), {})
        d[r.prediction] = max(float(r.score), d.get(r.prediction, -1.0))

    rows, uplift, dev_tau = [], [], {}
    for (s, split, sub), accs in sorted(groups.items(), key=lambda kv: kv[0][1]):
        # dev sorts before test, so dev_tau is filled before test needs it
        for t in types:
            base, f = TREE_BASE[t], up[t]
            have = [a for a in accs if truth.get(a, {}).get(base)]
            if not have:
                continue
            true = {a: propagate(truth[a][base], f) for a in have}
            curves = {}
            for m in FMAX_METHODS:
                c = [protein_curves(propagate_scores(scores.get((a, m, base), {}), f), true[a])
                     for a in have]
                curves[m] = [np.array(x) for x in zip(*c)]
            pick = rng.integers(0, len(have), size=(n_boot, len(have)))
            boot = {}
            point = {}
            for m in FMAX_METHODS:
                prec, has, rec = curves[m]
                fc = f_curve(prec, has, rec)
                i = int(np.argmax(fc))
                point[m] = fc[i]
                boot[m] = f_curve(prec[pick], has[pick], rec[pick]).max(-1)
                key = (s, sub, t, m)
                if split == "dev":
                    dev_tau[key] = TAUS[i]
                j = int(np.searchsorted(TAUS, dev_tau[key])) if key in dev_tau else None
                lo, hi = np.percentile(boot[m], [2.5, 97.5])
                rows.append({"set": s, "split": split, "subset": sub, "method": m,
                             "type": t, "n_evaluable": len(have), "fmax": fc[i],
                             "fmax_lo": lo, "fmax_hi": hi, "tau": TAUS[i],
                             "coverage_at_tau": has[:, i].mean(),
                             "f1_at_dev_tau": fc[j] if (j is not None and split == "test")
                             else np.nan})
            best = max(SEQUENCE, key=lambda m: point[m])
            diff = boot["foldseek"] - boot[best]
            dlo, dhi = np.percentile(diff, [2.5, 97.5])
            clo, chi = np.percentile(boot["combined"] - boot[best], [2.5, 97.5])
            uplift.append({"set": s, "split": split, "subset": sub, "type": t,
                           "n_evaluable": len(have), "foldseek_fmax": point["foldseek"],
                           "best_sequence": best, "sequence_fmax": point[best],
                           "uplift": point["foldseek"] - point[best],
                           "uplift_lo": dlo, "uplift_hi": dhi,
                           "combined_fmax": point["combined"],
                           "combined_uplift": point["combined"] - point[best],
                           "combined_uplift_lo": clo, "combined_uplift_hi": chi})
    return pd.DataFrame(rows), pd.DataFrame(uplift)


### Calibration and combined ###

def add_combined(predictions):
    # every label any method gave, at the best score any method gave it
    best = (predictions.groupby(["query", "type", "prediction"], as_index=False)["score"]
            .max().assign(method="combined"))
    return pd.concat([predictions, best[predictions.columns.intersection(best.columns)]],
                     ignore_index=True)


def ece(scores, correct, bins=10):
    # expected calibration error, mean gap between score and fraction right, by bin
    df = pd.DataFrame({"s": scores, "c": correct})
    if df.empty:
        return np.nan
    df["b"] = np.minimum((df["s"] * bins).astype(int), bins - 1)
    g = df.groupby("b").agg(s=("s", "mean"), c=("c", "mean"), n=("c", "size"))
    return float((g["n"] * (g["s"] - g["c"]).abs()).sum() / g["n"].sum())


def calibration_rows(predictions, truth, queries):
    # test known and bench, every method, raw step 6 score against calibrated score
    test = set(queries.loc[queries["set"].isin(["known", "bench"])
                           & (queries["split"] == "test"), "accession"])
    p = predictions[predictions["query"].isin(test)]
    t = [truth.get(a, {}).get(ty, set()) for a, ty in zip(p["query"], p["type"])]
    keep = np.array([bool(x) for x in t])
    p = p[keep]
    ok = np.array([lab in x for lab, x in zip(p["prediction"], [x for x in t if x])])
    rows = []
    for m in FMAX_METHODS:
        sel = (p["method"] == m).values
        if not sel.any():
            continue
        row = {"method": m, "labels": int(sel.sum()), "fraction_correct": ok[sel].mean(),
               "ece_calibrated": ece(p["score"].values[sel], ok[sel])}
        if "raw_score" in p and m != "combined":
            row["ece_raw"] = ece(p["raw_score"].values[sel], ok[sel])
        rows.append(row)
    return pd.DataFrame(rows)


### Main ###

def evaluate(cfg):
    ecfg = cfg.get("evaluate", {})
    n_boot = int(ecfg.get("bootstrap", 1000))
    rng = np.random.default_rng(int(ecfg.get("seed", 670)))

    if PREDICTIONS.exists():
        predictions = pd.read_parquet(PREDICTIONS)
    else:
        print(f"{PREDICTIONS} not found, scoring the raw step 6 file, run calibrate.py")
        predictions = pd.read_parquet(RAW_PREDICTIONS)
    hits = pd.read_parquet(HITS)
    queries = pd.read_csv(QUERIES, sep="\t", dtype=str).fillna("")
    truth = load_truth(TRUTH, ecfg.get("go_truth", "experimental"))
    found = sequence_found_ids(hits)

    scored = queries[(queries["scoreable"] == "yes") & queries["set"].isin(SETS)]
    bpath = Path(cfg["benchmark"]["accessions"]) if "benchmark" in cfg else None
    source = {}
    if bpath is not None and bpath.exists():
        b = pd.read_csv(bpath, sep="\t", dtype=str)
        if "source" in b:
            source = dict(zip(b["accession"], b["source"].fillna("random")))
    metric_rows, uplift_rows, groups = [], [], {}

    for s in SETS:
        for split in SPLITS:
            base = scored[(scored["set"] == s) & (scored["split"] == split)]
            for sub in SUBSETS:
                accs = sorted(base["accession"])
                if sub != "sequence_dark":
                    accs = [a for a in accs if source.get(a, "random") == "random"]
                if sub == "sequence_dark":
                    accs = [a for a in accs if a not in found]
                elif sub == "sequence_found":
                    accs = [a for a in accs if a in found]
                groups[(s, split, sub)] = accs
                c = counts(predictions, truth, accs)

                for t in TYPES:
                    ct = c[c["type"] == t]
                    have = sorted(ct["accession"].unique())
                    if not have:
                        continue
                    mat = matrix(ct, have)
                    boot = bootstrap(mat, n_boot, rng)
                    lo, hi = np.percentile(boot, [2.5, 97.5], axis=0)

                    f1s = {}
                    for j, m in enumerate(METHODS):
                        cm = ct[ct["method"] == m]
                        tp, fp, fn = cm["tp"].sum(), cm["fp"].sum(), cm["fn"].sum()
                        p, r, f = (float(x) for x in f1_of(tp, fp, fn))
                        f1s[m] = f
                        metric_rows.append({
                            "set": s, "split": split, "subset": sub, "method": m,
                            "type": t, "n_evaluable": len(have), "tp": int(tp),
                            "fp": int(fp), "fn": int(fn), "precision": p,
                            "recall": r, "f1": f, "f1_lo": lo[j], "f1_hi": hi[j],
                            "coverage": cm["predicted"].sum() / len(have)})

                    # best sequence method by point estimate, kept fixed in the bootstrap
                    best = max(SEQUENCE, key=lambda m: f1s[m])
                    diff = boot[:, METHODS.index("foldseek")] - boot[:, METHODS.index(best)]
                    dlo, dhi = np.percentile(diff, [2.5, 97.5])
                    uplift_rows.append({
                        "set": s, "split": split, "subset": sub, "type": t,
                        "n_evaluable": len(have), "foldseek_f1": f1s["foldseek"],
                        "best_sequence": best, "sequence_f1": f1s[best],
                        "uplift": f1s["foldseek"] - f1s[best],
                        "uplift_lo": dlo, "uplift_hi": dhi})

    METRICS.parent.mkdir(parents=True, exist_ok=True)
    metrics = pd.DataFrame(metric_rows)
    uplift = pd.DataFrame(uplift_rows)
    metrics.to_csv(METRICS, index=False)
    uplift.to_csv(UPLIFT, index=False)
    fmax, fmax_up = fmax_rows(cfg, add_combined(predictions), truth, groups, rng, n_boot)
    cal = calibration_rows(add_combined(predictions), truth, queries)
    cal.to_csv(CALIBRATION, index=False)
    fmax.to_csv(FMAX, index=False)
    fmax_up.to_csv(FMAX_UPLIFT, index=False)

    ### Report ###

    n_dark = (~scored["accession"].isin(found)).groupby(
        [scored["set"], scored["split"]]).sum()
    print("sequence dark proteins after the step 5 mask")
    for (s, split), n in n_dark.items():
        total = ((scored["set"] == s) & (scored["split"] == split)).sum()
        print(f"  {s:6} {split:5} {n}/{total}")

    pd.set_option("display.width", 160)
    head = uplift[(uplift["set"] == "bench") & (uplift["subset"] == "sequence_dark")]
    print("\nheadline, bench sequence dark, foldseek F1 minus best sequence F1")
    print(head.round(3).to_string(index=False) if len(head) else "  no bench rows")
    fh = fmax_up[(fmax_up["set"] == "bench") & (fmax_up["subset"] == "sequence_dark")]
    print("\nFmax, bench sequence dark, foldseek minus best sequence")
    print(fh.round(3).to_string(index=False) if len(fh) else "  no bench rows")
    print("\ncalibration error on test, raw step 6 score against calibrated")
    print(cal.round(3).to_string(index=False))
    print(f"\nsaved {METRICS}, {UPLIFT}, {FMAX}, {FMAX_UPLIFT} and {CALIBRATION}")


def main():
    ap = argparse.ArgumentParser(description="step 7, score predictions")
    ap.add_argument("--config", default="config/config.yaml")
    args = ap.parse_args()
    with open(args.config) as fh:
        evaluate(yaml.safe_load(fh))


if __name__ == "__main__":
    main()
