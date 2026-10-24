##### Step 6b - Calibrate the transfer scores #####

### What this does ###

# turns each transfer score into the chance the label is right
# a score from step 6 measures how much the top hits agree, not how often a label
# with that score turns out correct, and the three methods are on different scales
# so for each method and label type an isotonic regression is fitted on dev,
# score in, fraction of labels that were correct out, and applied to every query
# writes results/predictions_calibrated.parquet, score is the calibrated chance,
# raw_score keeps the step 6 score

### Usage ###

# python workflow/scripts/calibrate.py --config config/config.yaml

### Notes ###

# fitted on dev known and bench proteins only, test and the dark set never are
# correct means an exact match to the truth, GO against experimental terms only, the
# same truth step 7 scores. GO truth is incomplete, so GO chances come out low
# isotonic keeps the order of scores within a method and type, so ties aside, Fmax
# and coverage do not move. what changes is what a score means
# a method and type with fewer than calibrate.min_labels dev labels is fitted on all
# of that method's dev labels instead
# calibrated scores are on one scale, which is what the combined answer in step 7 needs

### Saved curves ###

# with benchmark.enabled the curves are fitted on dev and written to calibrate.curves,
# committed. with the benchmark off there are only 4 dev proteins, too few to fit on,
# so the saved curves are read back instead, the same calibration the benchmark run used
# isotonic predict is a straight line between its thresholds, clipped at the ends, so
# the saved points reproduce it exactly


import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from sklearn.isotonic import IsotonicRegression

sys.path.insert(0, str(Path(__file__).parent))
from evaluate import QUERIES, TRUTH, load_truth


### Settings ###

IN = Path("results/predictions.parquet")
OUT = Path("results/predictions_calibrated.parquet")


### Fit ###

def labelled(pred, truth):
    # dev predictions with a truth of their type, and whether each one is right
    t = [truth.get(a, {}).get(ty, set()) for a, ty in zip(pred["query"], pred["type"])]
    keep = [bool(x) for x in t]
    out = pred[keep].copy()
    out["correct"] = [p in s for p, s in zip(out["prediction"], [x for x in t if x])]
    return out


def fit(x, y):
    iso = IsotonicRegression(y_min=0.0, y_max=1.0, out_of_bounds="clip")
    iso.fit(x, y)
    return iso


def fit_calibrators(train, keys, min_labels):
    # (method, type) -> fitted isotonic, and a line per pair saying what it was fitted on
    cals, notes = {}, []
    for m, t in keys:
        own = train[(train["method"] == m) & (train["type"] == t)]
        src = own if len(own) >= min_labels else train[train["method"] == m]
        if src.empty:
            notes.append(f"{m:9} {t:9} {0:>7}  nothing to fit, scores left raw")
            continue
        cals[(m, t)] = fit(src["score"], src["correct"])
        where = "its own labels" if src is own else f"all {m} labels"
        right = f"{own['correct'].mean():.2f}" if len(own) else "-"
        notes.append(f"{m:9} {t:9} {len(own):>7}  {where:14} {right}")
    return cals, notes


def apply_calibrators(pred, cals):
    # score becomes the calibrated chance, raw_score keeps the step 6 score
    out = pred.rename(columns={"score": "raw_score"}).copy()
    out["score"] = out["raw_score"]
    for (m, t), idx in out.groupby(["method", "type"]).groups.items():
        if (m, t) in cals:
            out.loc[idx, "score"] = cals[(m, t)].predict(out.loc[idx, "raw_score"])
    return out[["query", "prediction", "type", "score", "method", "raw_score"]]


class Curve:
    # a saved isotonic fit, predicts the same as the original
    def __init__(self, x, y):
        self.x, self.y = np.asarray(x, float), np.asarray(y, float)

    def predict(self, v):
        return np.interp(np.asarray(v, float), self.x, self.y)


def write_curves(cals, path):
    rows = []
    for (m, t), iso in sorted(cals.items()):
        for x, y in zip(iso.X_thresholds_, iso.y_thresholds_):
            rows.append({"method": m, "type": t, "score": float(x), "chance": float(y)})
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)


def read_curves(path):
    c = pd.read_csv(path, sep="\t")
    return {(m, t): Curve(g["score"], g["chance"]) for (m, t), g in c.groupby(["method", "type"])}


def get_calibrators(cfg, pred, queries, truth, exclude=()):
    # fitted on dev when the benchmark is on, the saved curves when it is off
    ccfg = cfg.get("calibrate", {})
    curves = Path(ccfg.get("curves", "reports/metrics/calibration_curves.tsv"))
    if not cfg.get("benchmark", {}).get("enabled", True) and curves.exists():
        return read_curves(curves), [f"benchmark off, saved curves from {curves}"], False
    train = dev_training(pred, queries, truth, exclude)
    keys = sorted(pred.groupby(["method", "type"]).groups)
    cals, notes = fit_calibrators(train, keys, int(ccfg.get("min_labels", 100)))
    notes.insert(0, f"fitted on {len(train)} dev labels from {train['query'].nunique()} proteins")
    return cals, notes, True


def dev_training(pred, queries, truth, exclude=()):
    dev = set(queries.loc[queries["set"].isin(["known", "bench"])
                          & (queries["split"] == "dev"), "accession"]) - set(exclude)
    return labelled(pred[pred["query"].isin(dev)], truth)


### Main ###

def main():
    ap = argparse.ArgumentParser(description="step 6b, calibrate transfer scores on dev")
    ap.add_argument("--config", default="config/config.yaml")
    ap.add_argument("--predictions", default=str(IN))
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()
    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    pred = pd.read_parquet(args.predictions)
    queries = pd.read_csv(QUERIES, sep="\t", dtype=str).fillna("")
    truth = load_truth(TRUTH, cfg.get("evaluate", {}).get("go_truth", "experimental"))
    cals, notes, fitted = get_calibrators(cfg, pred, queries, truth)
    print("\n".join(notes))
    if fitted and cfg.get("benchmark", {}).get("enabled", True):
        curves = cfg.get("calibrate", {}).get("curves", "reports/metrics/calibration_curves.tsv")
        write_curves(cals, curves)
        print(f"saved the fitted curves to {curves}")

    out = apply_calibrators(pred, cals)
    out.to_parquet(args.out)
    print(f"saved {args.out}")


if __name__ == "__main__":
    main()
