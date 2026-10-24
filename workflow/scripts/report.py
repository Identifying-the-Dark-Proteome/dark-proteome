##### Step 8 - Prediction report #####

### What this does ###

# what the pipeline says each query is, before anyone looks at the answer
#   predicted name     the recommended name of the best surviving hit. a sequence hit
#                      if one survived the mask, a foldseek hit if not
#   EC, Pfam, GO       the top labels of the combined answer, each with its calibrated
#                      chance of being right and the method that gave it
# then, only for queries with truth, the reveal: the real protein next to the call
# writes reports/predictions/report.tsv, every query, and two readable pages
#   known.md           the 12 known controls, call against truth
#   dark_set.md        the 12 uncharacterised proteins, calls only, nobody knows the truth

### Usage ###

# python workflow/scripts/report.py --config config/config.yaml
# blind_run.py imports predict and reveal and runs them on stripped inputs

### Verdicts ###

# EC     how many of the four levels of the top EC match a true EC, 3.2.1.17 against
#        3.2.1.17 is 4/4, against 3.2.1.4 is 3/4
# Pfam   is the top Pfam one of the true families
# GO     of the top five GO terms, how many are a true experimental term or a parent of
#        one, so right but maybe less specific
# name   same recommended name, ignoring case. names differ across species and
#        families, so a no here is a prompt to look, not a verdict

### Notes ###

# predict never reads a query's own name, labels or truth, only its hits
# GO names come from go-basic.obo, Pfam names from Pfam-A.clans.tsv, EC names from
# the expasy enzyme.dat, each downloaded once to report.* paths in config
# a missing names file only leaves the names blank


import argparse
import gzip
import sys
from pathlib import Path

import pandas as pd
import requests
import yaml

sys.path.insert(0, str(Path(__file__).parent))
from evaluate import HITS, QUERIES, TRUTH, add_combined, load_truth, parse_labels
from go_tree import GoTree, ec_ancestors, propagate
from transfer import method_params, top_hits


### Settings ###

PREDICTIONS = Path("results/predictions_calibrated.parquet")
QUERY_LABELS = Path("resources/queries/labels.tsv")
REFERENCE_LABELS = Path("resources/reference/labels.tsv")
OUT = Path("reports/predictions")
N_GO = 5
N_PFAM = 3
N_EC = 3
TIMEOUT = 300


### Names ###

def short_name(full):
    # uniprot packs alternative names into brackets after the recommended one,
    #   Lysozyme C (EC 3.2.4.17) (1,4-beta-N-acetylmuramidase C) -> Lysozyme C
    # a bracket that is part of the name is kept, it is not closed by ") " or the end
    #   DNA (cytosine-5)-methyltransferase 1 (Dnmt1) -> DNA (cytosine-5)-methyltransferase 1
    full = str(full or "").strip()
    i = 0
    while True:
        i = full.find(" (", i)
        if i < 0:
            return full
        depth, j = 0, i + 1
        while j < len(full):
            depth += {"(": 1, ")": -1}.get(full[j], 0)
            if depth == 0:
                break
            j += 1
        if j >= len(full) - 1 or full[j + 1] == " ":
            return full[:i].strip()
        i = j


def fetch(url, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with requests.get(url, stream=True, timeout=TIMEOUT) as r:
        r.raise_for_status()
        with open(path, "wb") as fh:
            for chunk in r.iter_content(1 << 20):
                fh.write(chunk)


def maybe_fetch(path, url):
    if path and url and not Path(path).exists():
        try:
            print(f"downloading {url}")
            fetch(url, path)
        except requests.RequestException as err:
            print(f"  could not download, names left blank: {err}")


def pfam_names(path):
    # PF00062 -> Glycosyl hydrolases family 22, from Pfam-A.clans.tsv(.gz)
    if not path or not Path(path).exists():
        return {}
    opener = gzip.open if str(path).endswith(".gz") else open
    out = {}
    with opener(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5:
                out[f[0]] = f[4]
    return out


def ec_names(path):
    # 3.2.1.17 -> lysozyme, from the expasy enzyme.dat ID and DE lines
    if not path or not Path(path).exists():
        return {}
    out, current = {}, None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("ID   "):
                current = line[5:].strip()
            elif line.startswith("DE   ") and current and current not in out:
                out[current] = line[5:].strip().rstrip(".")
    return out


def reference_names(path):
    ref = pd.read_csv(path, sep="\t", usecols=["accession", "name", "organism"], dtype=str)
    ref = ref.fillna("")
    return {a: (short_name(n), o) for a, n, o in zip(ref["accession"], ref["name"],
                                                     ref["organism"])}


### Predict ###

def best_hits(hits, cfg):
    # each query's top surviving hit per method, ranked the way step 6 ranks them
    out = {}
    for m in sorted(hits["method"].unique()):
        top = top_hits(hits, m, {**method_params(cfg, m), "top_hits": 1})
        for r in top.itertuples(index=False):
            out[(r.query, m)] = r
    return out


def fmt_label(label, prob, method, name=""):
    tail = f" {name}" if name else ""
    return f"{label}{tail} ({prob:.2f}, {method})"


def predict(queries, predictions, hits, cfg, ref, go, pfam_name, ec_name):
    # one row per query, the call only, nothing from the query's own entry
    comb = predictions[predictions["method"] == "combined"]
    single = predictions[predictions["method"] != "combined"]
    # the method behind each combined label, the one that gave it the highest chance
    src = (single.sort_values("score", ascending=False)
           .drop_duplicates(["query", "type", "prediction"])
           .set_index(["query", "type", "prediction"])["method"])
    best = best_hits(hits, cfg)
    rows = []
    for q in queries:
        row = {"query": q}
        seq = [best[(q, m)] for m in ("diamond", "phmmer") if (q, m) in best]
        seq = sorted(seq, key=lambda r: r.evalue)
        fs = best.get((q, "foldseek"))
        if seq:
            h, how = seq[0], f"{seq[0].method}, e {seq[0].evalue:.1e}"
        elif fs is not None:
            h, how = fs, f"foldseek, TM {fs.alntmscore:.2f}, e {fs.evalue:.1e}"
        else:
            h, how = None, ""
        if h is not None:
            name, org = ref.get(h.target, ("", ""))
            row.update(predicted_name=name, best_hit=h.target, best_hit_organism=org,
                       best_hit_from=how)
        else:
            row.update(predicted_name="no hit survived", best_hit="", best_hit_organism="",
                       best_hit_from="")
        if fs is not None:
            fname, _ = ref.get(fs.target, ("", ""))
            row["foldseek_best_hit"] = f"{fs.target} {fname} (TM {fs.alntmscore:.2f})"
        else:
            row["foldseek_best_hit"] = ""
        row["sequence_dark"] = "yes" if not seq else "no"

        mine = comb[comb["query"] == q]
        for t, n, namer in (("ec", N_EC, ec_name.get), ("pfam", N_PFAM, pfam_name.get),
                            ("go_terms", N_GO, go.name if go else lambda x: "")):
            top = mine[mine["type"] == t].sort_values("score", ascending=False).head(n)
            labels = list(top["prediction"])
            row[f"{t}_top"] = ";".join(labels)
            row[f"{t}_calls"] = "; ".join(
                fmt_label(l, s, src.get((q, t, l), "?"), namer(l) or "")
                for l, s in zip(top["prediction"], top["score"]))
        rows.append(row)
    return pd.DataFrame(rows)


### Reveal ###

def ec_level(pred, truths):
    # deepest of the four EC levels the predicted number shares with any true one
    p = [x for x in pred.split(".")]
    best = 0
    for t in truths:
        n = 0
        for a, b in zip(p, t.split(".")):
            if a != b or a == "-":
                break
            n += 1
        best = max(best, n)
    return best


def reveal(calls, key, truth, query_labels, go):
    # adds the true protein and the verdicts. key maps the id used in calls to the
    # real accession, an identity map when the run was not blind
    out = calls.copy()
    lab = query_labels.set_index("accession")
    cols = {k: [] for k in ("accession", "true_name", "true_organism", "true_ec",
                            "true_pfam", "n_true_go_experimental", "name_same",
                            "ec_verdict", "pfam_verdict", "go_verdict")}
    for r in out.itertuples(index=False):
        acc = key.get(r.query, r.query)
        t = truth.get(acc, {})
        cols["accession"].append(acc)
        cols["true_name"].append(lab.at[acc, "name"] if acc in lab.index else "")
        cols["true_organism"].append(lab.at[acc, "organism"] if acc in lab.index else "")
        cols["true_ec"].append(";".join(sorted(t.get("ec", []))))
        cols["true_pfam"].append(";".join(sorted(t.get("pfam", []))))
        cols["n_true_go_experimental"].append(len(t.get("go_terms", [])))
        tn = cols["true_name"][-1]
        cols["name_same"].append(
            "yes" if tn and r.predicted_name and r.predicted_name.lower() == tn.lower() else "no")

        ec_p = [x for x in r.ec_top.split(";") if x]
        if not t.get("ec"):
            cols["ec_verdict"].append("no true EC")
        elif not ec_p:
            cols["ec_verdict"].append("none predicted")
        else:
            cols["ec_verdict"].append(f"{ec_level(ec_p[0], t['ec'])}/4")

        pf_p = [x for x in r.pfam_top.split(";") if x]
        if not t.get("pfam"):
            cols["pfam_verdict"].append("no true Pfam")
        elif not pf_p:
            cols["pfam_verdict"].append("none predicted")
        else:
            cols["pfam_verdict"].append("right" if pf_p[0] in t["pfam"] else "wrong")

        go_p = [x for x in r.go_terms_top.split(";") if x]
        if not t.get("go_terms"):
            cols["go_verdict"].append("no experimental GO")
        elif not go_p:
            cols["go_verdict"].append("none predicted")
        elif go is None:
            right = sum(1 for g in go_p if g in t["go_terms"])
            cols["go_verdict"].append(f"{right}/{len(go_p)} exact")
        else:
            up = propagate(t["go_terms"], go.ancestors)
            right = sum(1 for g in go_p if go.primary.get(g, g) in up)
            cols["go_verdict"].append(f"{right}/{len(go_p)}")
    for k, v in cols.items():
        out[k] = v
    return out


### Pages ###

def md_escape(s):
    return str(s).replace("|", "/")


def page(rows, title, intro, with_truth):
    lines = [f"# {title}", "", intro, ""]
    head = ["Query", "Predicted name", "Best hit from"]
    if with_truth:
        head += ["True protein", "EC", "Pfam", "GO top 5"]
    lines.append("| " + " | ".join(head) + " |")
    lines.append("|" + "---|" * len(head))
    for r in rows.itertuples(index=False):
        cells = [r.query, r.predicted_name, r.best_hit_from or "-"]
        if with_truth:
            true = f"{r.accession} {r.true_name}"
            cells += [true, r.ec_verdict, r.pfam_verdict, r.go_verdict]
        lines.append("| " + " | ".join(md_escape(c) for c in cells) + " |")
    lines.append("")
    for r in rows.itertuples(index=False):
        lines.append(f"## {r.query}")
        lines.append("")
        lines.append(f"- Predicted: {r.predicted_name}"
                     + (f", best hit {r.best_hit} ({r.best_hit_organism}), {r.best_hit_from}"
                        if r.best_hit else ""))
        if r.foldseek_best_hit:
            lines.append(f"- Best structural hit: {r.foldseek_best_hit}")
        lines.append(f"- Sequence search after the mask: "
                     f"{'nothing' if r.sequence_dark == 'yes' else 'found hits'}")
        lines.append(f"- EC: {r.ec_calls or 'none'}")
        lines.append(f"- Pfam: {r.pfam_calls or 'none'}")
        lines.append(f"- GO: {r.go_terms_calls or 'none'}")
        if with_truth:
            lines.append(f"- Truth: {r.accession} {r.true_name}, {r.true_organism}. "
                         f"EC {r.true_ec or 'none'}, Pfam {r.true_pfam or 'none'}, "
                         f"{r.n_true_go_experimental} experimental GO terms")
            lines.append(f"- Verdict: EC {r.ec_verdict}, Pfam {r.pfam_verdict}, "
                         f"GO {r.go_verdict}, same name {r.name_same}")
        lines.append("")
    return "\n".join(lines)


def summary(rows):
    # counts for the top of a page
    n = len(rows)
    pf = rows["pfam_verdict"]
    ec = rows["ec_verdict"]
    go = rows["go_verdict"]
    pf_scored = pf.isin(["right", "wrong", "none predicted"])
    ec_scored = ~ec.isin(["no true EC"])
    lines = [f"{n} proteins.",
             f"Pfam right {int((pf == 'right').sum())} of {int(pf_scored.sum())}.",
             f"EC all four levels right {int((ec == '4/4').sum())} of {int(ec_scored.sum())}.",
             f"GO: {int(go.str.match(r'^[1-9]').sum())} of "
             f"{int((~go.isin(['no experimental GO'])).sum())} have at least one right term "
             f"in the top five."]
    return " ".join(lines)


### Shared loading ###

def load_names(cfg):
    rcfg = cfg.get("report", {})
    maybe_fetch(rcfg.get("pfam_clans"), rcfg.get("pfam_clans_url"))
    maybe_fetch(rcfg.get("enzyme"), rcfg.get("enzyme_url"))
    obo = Path(cfg.get("evaluate", {}).get("go_obo", ""))
    go = GoTree(obo) if obo.is_file() else None
    return (go, pfam_names(rcfg.get("pfam_clans")), ec_names(rcfg.get("enzyme")),
            reference_names(REFERENCE_LABELS))


### Main ###

def main():
    ap = argparse.ArgumentParser(description="step 8, prediction report")
    ap.add_argument("--config", default="config/config.yaml")
    args = ap.parse_args()
    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    go, pfam_name, ec_name, ref = load_names(cfg)
    predictions = add_combined(pd.read_parquet(PREDICTIONS))
    hits = pd.read_parquet(HITS)
    queries = pd.read_csv(QUERIES, sep="\t", dtype=str).fillna("")
    truth = load_truth(TRUTH, cfg.get("evaluate", {}).get("go_truth", "experimental"))
    query_labels = pd.read_csv(QUERY_LABELS, sep="\t", dtype=str).fillna("")
    query_labels["name"] = query_labels["name"].map(short_name)

    calls = predict(list(queries["accession"]), predictions, hits, cfg, ref, go,
                    pfam_name, ec_name)
    calls = calls.merge(queries[["accession", "set", "split"]],
                        left_on="query", right_on="accession").drop(columns="accession")
    report = reveal(calls, {}, truth, query_labels, go)
    dark = report["set"] == "dark"
    report.loc[dark, ["true_name", "true_organism", "ec_verdict", "pfam_verdict",
                      "go_verdict", "name_same"]] = ""

    OUT.mkdir(parents=True, exist_ok=True)
    report.to_csv(OUT / "report.tsv", sep="\t", index=False)

    known = report[report["set"] == "known"]
    (OUT / "known.md").write_text(page(
        known, "Known controls, call against truth",
        "Predicted from hits only, after the query and its cluster were masked out of the "
        "reference. " + summary(known), True), encoding="utf-8")
    (OUT / "dark_set.md").write_text(page(
        report[dark], "Uncharacterised proteins, calls only",
        "Nobody knows what these proteins do. These are the pipeline's calls, with the "
        "chance each label is right as measured on the benchmark.", False), encoding="utf-8")

    bench = report[report["set"] == "bench"]
    print("known  " + summary(known))
    print("bench  " + summary(bench))
    for split in ("dev", "test"):
        b = bench[(bench["split"] == split) & (bench["sequence_dark"] == "yes")]
        print(f"bench {split} sequence dark  " + summary(b))
    print(f"saved {OUT / 'report.tsv'}, {OUT / 'known.md'} and {OUT / 'dark_set.md'}")


if __name__ == "__main__":
    main()
