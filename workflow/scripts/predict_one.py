##### Predict one protein #####

### What this does ###

# the pipeline for a single protein, the engine behind the app and its command line
# input is a uniprot accession or a raw sequence
#   accession   annotation, sequence and alphafold model downloaded, as in step 1
#   sequence    an exact match in swiss-prot is found offline from the reference fasta.
#               no match, uniparc is asked online for a uniprotkb entry with that exact
#               sequence. a match gets that entry's alphafold model. no match, no model,
#               and the call comes from sequence search alone
# then steps 4 to 8, with the pipeline's own functions and config settings
#   search      search.py, foldseek, diamond and phmmer
#   mask        blind_run.harness_mask, test mode only
#   transfer    transfer.transfer
#   calibrate   calibrate.read_curves, the curves fitted on the benchmark
#   combined    evaluate.add_combined
#   call        report.predict, and report.reveal when the protein is annotated

### Test mode ###

# hides the protein's own swiss-prot entry and its frozen cluster from the hits, the
# benchmark mask. a known protein is then predicted as if it were unknown, and the call
# can be checked against its real annotation. off, every hit counts, which is what a
# real user with a real protein wants

### Usage ###

# python workflow/scripts/predict_one.py --accession P00698
# python workflow/scripts/predict_one.py --accession P00698 --no-mask
# python workflow/scripts/predict_one.py --sequence MRSLLILVLCFLPLAALG...
# python workflow/scripts/predict_one.py --fasta protein.fasta
# prints the call, writes results/app/<id>/ with the hits, the predictions and a page

### Notes ###

# needs the reference files from steps 1 to 3 and the foldseek database, as the
# pipeline does
# a sequence with no model is searched by sequence only. foldseek's ProstT5 mode can
# search a sequence by predicted structure, but gives no TM-score and was never
# benchmarked or calibrated, so it is left out
# the chances come from curves fitted with the mask on. without the mask, close
# relatives give scores at the top of the curve, so they read as the highest chances
# the benchmark saw, not higher


import argparse
import gzip
import hashlib
import json
import re
import shutil
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd
import requests
import yaml

sys.path.insert(0, str(Path(__file__).parent))
import report as rp
import schema
from blind_run import harness_mask, self_bits
from calibrate import apply_calibrators, read_curves
from evaluate import add_combined
from fetch_queries import UNIPROT, fetch_model, get_json
from go_tree import GoTree, ec_ancestors, propagate  # noqa: F401, used by the app
from search import (cluster_floor, normalize_foldseek, parse_phmmer, run_diamond,
                    run_foldseek, run_phmmer)
from transfer import get_label_table, method_params, top_hits, transfer


### Settings ###

REFERENCE_FASTA = Path("resources/reference/proteome.fasta")
REFERENCE_LABELS = Path("resources/reference/labels.tsv")
CLUSTERS = Path("results/clusters.tsv")
DMND = Path("results/reference.dmnd")
UNIPARC = "https://rest.uniprot.org/uniparc/search"
ACCESSION = re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$")
AMINO = set("ACDEFGHIKLMNPQRSTVWYBXZUO")
METHODS = ["foldseek", "diamond", "phmmer"]
ASPECTS = {"molecular_function": "MF", "biological_process": "BP",
           "cellular_component": "CC"}
UNKNOWN_FUNCTION = ("domain of unknown function", "protein of unknown function",
                    "uncharacterised", "uncharacterized")
TIMEOUT = 30


### Reference, loaded once ###

class Names:
    # accession -> (recommended name, organism), shortened only when asked for
    def __init__(self, labels):
        self.labels = labels

    def get(self, acc, default=("", "")):
        if acc not in self.labels.index:
            return default
        r = self.labels.loc[acc]
        return rp.short_name(r["name"]), r["organism"]


@dataclass
class Resources:
    cfg: dict
    cluster_of: dict
    labels: pd.DataFrame
    names: Names
    go: object
    pfam_name: dict
    ec_name: dict
    curves: dict
    seq_index: dict


def read_cluster_map(cfg):
    path = CLUSTERS if CLUSTERS.exists() else Path(cfg["cluster"]["frozen"])
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as fh:
        next(fh)
        return dict(line.rstrip("\n").split("\t") for line in fh if line.strip())


def sequence_md5(seq):
    return hashlib.md5(seq.encode("ascii")).hexdigest().upper()


def read_sequence_index(path):
    # md5 of each reference sequence -> accessions, for exact matches offline
    index, acc, chunks = {}, None, []

    def add():
        if acc:
            index.setdefault(sequence_md5("".join(chunks).upper()), []).append(acc)

    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                add()
                acc, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    add()
    return index


def load_resources(config="config/config.yaml", progress=print):
    with open(config) as fh:
        cfg = yaml.safe_load(fh)
    progress("reading the reference labels")
    labels = pd.read_csv(REFERENCE_LABELS, sep="\t", dtype=str,
                         usecols=["accession", "name", "organism", "ec", "pfam",
                                  "go_terms"]).fillna("").set_index("accession")
    progress("reading the clusters and the reference sequences")
    cluster_of = read_cluster_map(cfg)
    seq_index = read_sequence_index(REFERENCE_FASTA)
    progress("reading GO, Pfam and EC names")
    go, pfam_name, ec_name, _ = load_names(cfg)
    curves = read_curves(cfg["calibrate"]["curves"])
    return Resources(cfg, cluster_of, labels, Names(labels), go, pfam_name, ec_name,
                     curves, seq_index)


def load_names(cfg):
    # report.load_names without the 575k reference name table, Names covers that
    rcfg = cfg.get("report", {})
    rp.maybe_fetch(rcfg.get("pfam_clans"), rcfg.get("pfam_clans_url"))
    rp.maybe_fetch(rcfg.get("enzyme"), rcfg.get("enzyme_url"))
    obo = Path(cfg.get("evaluate", {}).get("go_obo", ""))
    go = GoTree(obo) if obo.is_file() else None
    return go, rp.pfam_names(rcfg.get("pfam_clans")), rp.ec_names(rcfg.get("enzyme")), None


### Input ###

@dataclass
class Query:
    qid: str
    sequence: str
    accession: str = ""
    entry: dict = None
    model: Path = None
    plddt: float = None
    in_reference: bool = False
    notes: list = field(default_factory=list)


def clean_sequence(text):
    records = sum(1 for l in str(text).splitlines() if l.startswith(">"))
    if records > 1:
        raise ValueError(f"{records} sequences given, one at a time")
    lines = [l for l in str(text).splitlines() if not l.startswith(">")]
    seq = re.sub(r"[\s\d*]", "", "".join(lines)).upper()
    bad = sorted(set(seq) - AMINO)
    if bad:
        raise ValueError(f"not an amino acid sequence, unexpected letters {' '.join(bad)}")
    if len(seq) < 20:
        raise ValueError("sequence shorter than 20 residues")
    if sum(seq.count(c) for c in "ACGTU") / len(seq) > 0.9:
        raise ValueError("this looks like DNA or RNA, give the protein sequence")
    return seq


def clean_accession(text):
    acc = str(text).strip().upper()
    if acc.startswith("AF-"):
        acc = acc.split("-")[1]
    acc = acc.split("-")[0]
    if not ACCESSION.match(acc):
        raise ValueError(f"{text!r} is not a UniProt accession, for example P00698")
    return acc


def online(url="https://rest.uniprot.org/"):
    # tells a missing entry apart from no connection
    try:
        requests.head(url, timeout=10)
        return True
    except requests.RequestException:
        return False


def uniprot_entry(acc):
    entry = get_json(UNIPROT.format(acc=acc))
    if not entry or "sequence" not in entry:
        return None
    return schema.from_json_entry(entry)


def uniparc_accessions(seq):
    # uniprotkb accessions whose sequence is exactly this one, from uniparc by md5
    try:
        r = requests.get(UNIPARC, timeout=TIMEOUT,
                         params={"query": f"checksum:{sequence_md5(seq)}",
                                 "fields": "upi,accession", "format": "tsv"})
        r.raise_for_status()
    except requests.RequestException:
        return []
    # the UniProtKB column lists active entries bare, P00698, and inactive ones with
    # their last version, B8YK79.1. only the active ones have an entry to fetch
    rows = r.text.strip().splitlines()[1:]
    accs = []
    for row in rows:
        cols = row.split("\t")
        if len(cols) > 1:
            accs += [a.strip() for a in cols[1].split(";") if a.strip() and "." not in a]
    return accs


def attach_model(q, work):
    models = work / "models"
    models.mkdir(parents=True, exist_ok=True)
    info = fetch_model(q.accession, models)
    if info["has_model"] == "yes":
        src = models / f"{q.accession}.cif"
        dst = models / f"{q.qid}.cif"
        if src != dst:
            shutil.move(str(src), dst)
        q.model, q.plddt = dst, info["mean_plddt"]
        v = info.get("af_version", "")
        q.notes.append(f"AlphaFold model{f' v{v}' if v else ''}, mean pLDDT {q.plddt}")
    else:
        q.notes.append("no AlphaFold model, sequence search only")


def resolve(kind, text, res, work, progress=print):
    # a Query from an accession or a sequence, with its model when one exists
    work.mkdir(parents=True, exist_ok=True)
    if kind == "accession":
        acc = clean_accession(text)
        progress(f"fetching {acc} from UniProt")
        entry = uniprot_entry(acc)
        if entry is None:
            if not online():
                raise ValueError("could not reach UniProt, check the internet connection")
            raise ValueError(f"{acc} not found in UniProt, or the entry is inactive")
        q = Query(qid=acc, sequence=entry["sequence"], accession=acc, entry=entry)
    else:
        seq = clean_sequence(text)
        q = Query(qid="QUERY", sequence=seq)
        hits = res.seq_index.get(sequence_md5(seq), [])
        if hits:
            q.accession = hits[0]
            q.notes.append(f"exact sequence match to Swiss-Prot {', '.join(hits[:3])}")
        elif res.cfg.get("app", {}).get("uniparc_lookup", True):
            progress("looking the sequence up in UniParc")
            for acc in uniparc_accessions(seq)[:5]:
                entry = uniprot_entry(acc)
                if entry and entry["sequence"] == seq:
                    q.accession = acc
                    q.notes.append(f"exact sequence match to UniProtKB {acc}")
                    break
        if q.accession:
            q.qid = q.accession
            q.entry = uniprot_entry(q.accession)
        else:
            q.notes.append("sequence not found in UniProt")
    q.in_reference = q.accession in res.cluster_of
    if q.accession:
        progress(f"fetching the AlphaFold model of {q.accession}")
        attach_model(q, work)
    with open(work / "query.fasta", "w", newline="\n") as fh:
        fh.write(f">{q.qid}\n")
        for i in range(0, len(q.sequence), 60):
            fh.write(q.sequence[i:i + 60] + "\n")
    return q


def plddt_profile(path):
    # per residue pLDDT from the model's CA atoms, alphafold keeps it in the b factor
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    d = MMCIF2Dict(str(path))
    rows = zip(d["_atom_site.label_atom_id"], d["_atom_site.label_seq_id"],
               d["_atom_site.B_iso_or_equiv"])
    return pd.DataFrame([(int(r), float(b)) for a, r, b in rows if a == "CA"],
                        columns=["residue", "plddt"])


### Search, step 4 ###

def search_hits(q, work, cfg, cluster_of, threads, progress=print):
    # the step 4 tools on one query, the same calls and settings as search.py
    s = cfg["search"]
    floor = cluster_floor(cluster_of)
    parts = []
    if q.model is not None:
        progress("searching structures with Foldseek")
        fs_cfg = s["foldseek"]
        raw = work / "foldseek_raw.m8"
        run_foldseek([q.model.parent], fs_cfg["db_path"], raw, work / "tmp_foldseek", fs_cfg,
                     max(int(fs_cfg["max_seqs"]), floor), threads)
        out = work / "foldseek_hits.m8"
        normalize_foldseek(raw, None, out, cluster_of, fs_cfg["evalue"])
        fs = pd.read_csv(out, sep="\t", header=None,
                         names=["query", "target", "evalue", "bits", "alntmscore"])
        parts.append(fs.assign(method="foldseek"))
    fasta = work / "query.fasta"
    progress("searching sequences with DIAMOND")
    dm_out = work / "diamond.m8"
    run_diamond(fasta, DMND, dm_out, s["diamond"],
                max(int(s["diamond"]["max_target_seqs"]), floor), threads)
    dm = pd.read_csv(dm_out, sep="\t", header=None, names=["query", "target", "evalue", "bits"])
    parts.append(dm.assign(method="diamond", alntmscore=0.0))
    progress("searching sequences with phmmer")
    tbl = work / "phmmer.tbl"
    run_phmmer(fasta, REFERENCE_FASTA, tbl, s["hmmer"], threads)
    ph = pd.DataFrame(parse_phmmer(tbl), columns=["query", "target", "evalue", "bits"])
    parts.append(ph.assign(method="phmmer", alntmscore=0.0))
    hits = pd.concat(parts, ignore_index=True)
    for c in ("evalue", "bits", "alntmscore"):
        hits[c] = hits[c].astype(float)
    hits["query"] = hits["query"].astype(str)
    return hits[["query", "target", "evalue", "bits", "alntmscore", "method"]]


### Steps 5 to 8 ###

@dataclass
class Result:
    query: Query
    masked: bool
    hits: pd.DataFrame
    predictions: pd.DataFrame
    top: dict
    call: dict
    verdict: dict
    sequence_dark: bool
    methods: list
    timings: dict
    work: Path
    notes: list


def label_subset(res, targets, work):
    # the reference labels of the hit targets only, through step 6's own reader
    have = res.labels.index.intersection(sorted(set(targets)))
    path = work / "target_labels.tsv"
    res.labels.loc[have, ["ec", "pfam", "go_terms"]].reset_index().to_csv(
        path, sep="\t", index=False)
    return get_label_table(path)


def describe(pred, res):
    # names, GO aspect and an unknown function flag on every label
    if pred.empty:
        return pred.assign(name="", aspect="", unknown_function=False)
    go = res.go

    def name(r):
        if r.type == "go_terms":
            return go.name(r.prediction) if go else ""
        if r.type == "pfam":
            return res.pfam_name.get(r.prediction, "")
        return res.ec_name.get(r.prediction, "")

    out = pred.copy()
    out["name"] = [name(r) for r in out.itertuples(index=False)]
    out["aspect"] = [ASPECTS.get(go.namespace(p), "") if (go and t == "go_terms") else ""
                     for p, t in zip(out["prediction"], out["type"])]
    out["unknown_function"] = out["name"].str.lower().str.startswith(UNKNOWN_FUNCTION)
    return out


def top_table(hits, method, params, res, n):
    # the best n surviving hits of one method, the first ones are those that voted
    t = top_hits(hits, method, {**params[method], "top_hits": n})
    if t.empty:
        return t
    voted = int(params[method]["top_hits"])
    named = [res.names.get(a) for a in t["target"]]
    return pd.DataFrame({
        "rank": range(1, len(t) + 1),
        "target": t["target"].values,
        "name": [n_ for n_, _ in named],
        "organism": [o for _, o in named],
        "evalue": t["evalue"].values,
        "bits": t["bits"].values,
        "tm_score": t["alntmscore"].clip(upper=1.0).values if method == "foldseek" else None,
        "voted": [i < voted for i in range(len(t))],
    })


def truth_of(entry):
    # the same truth step 7 scores, GO with experimental evidence only
    go = [g for g in entry["go_terms"].split(";") if g]
    ev = entry["go_evidence"].split(";") if entry["go_evidence"] else []
    if len(ev) == len(go):
        go = [g for g, e in zip(go, ev) if e in schema.EXPERIMENTAL_EVIDENCE]
    return {"ec": rp.parse_labels(entry["ec"]), "pfam": rp.parse_labels(entry["pfam"]),
            "go_terms": set(go)}


def predict(q, res, work, mask=True, threads=None, hits=None, progress=print):
    # steps 4 to 8 for one query. hits, when given, replays a saved search
    cfg = res.cfg
    threads = threads or cfg.get("threads", 4)
    work.mkdir(parents=True, exist_ok=True)
    timings, notes = {}, list(q.notes)
    t0 = time.time()
    if hits is None:
        hits = search_hits(q, work, cfg, res.cluster_of, threads, progress)
    timings["search"] = time.time() - t0
    hits.to_parquet(work / "hits_raw.parquet")

    masked_on = bool(mask and q.in_reference)
    if masked_on:
        progress("test mode, hiding the protein's own entry and its cluster")
        cluster = res.cluster_of[q.accession]
        size = sum(1 for c in res.cluster_of.values() if c == cluster)
        hits = harness_mask(hits, {q.qid: q.accession}, res.cluster_of)
        notes.append(f"test mode: {q.accession} and the {size - 1} other members of its "
                     f"cluster hidden from the hits")
    elif mask and not q.in_reference:
        notes.append("not in Swiss-Prot, nothing to hide, every hit counts")
    hits.to_parquet(work / "hits.parquet")

    progress("transferring and calibrating labels")
    t1 = time.time()
    params = {m: method_params(cfg, m) for m in METHODS}
    table, labelled = label_subset(res, hits["target"], work)
    sb = self_bits(work / "query.fasta", work, threads)
    try:
        raw = transfer(hits, table, labelled, params, sb)
        pred = add_combined(apply_calibrators(raw, res.curves))
    except ValueError:
        # nothing survived the step 6 cuts
        pred = pd.DataFrame(columns=["query", "prediction", "type", "score", "method",
                                     "raw_score"])
    pred = describe(pred, res)
    pred.to_parquet(work / "predictions.parquet")
    timings["transfer"] = time.time() - t1

    n = int(cfg.get("app", {}).get("hits_shown", 10))
    top = {m: top_table(hits, m, params, res, n) for m in METHODS
           if (hits["method"] == m).any()}
    calls = rp.predict([q.qid], pred, hits, cfg, res.names, res.go, res.pfam_name,
                       res.ec_name)
    verdict = None
    if q.entry is not None:
        ql = pd.DataFrame([{"accession": q.accession, "name": rp.short_name(q.entry["name"]),
                            "organism": q.entry["organism"]}])
        graded = rp.reveal(calls, {q.qid: q.accession}, {q.accession: truth_of(q.entry)},
                           ql, res.go)
        verdict = graded.iloc[0].to_dict()
        calls = graded
    call = calls.iloc[0].to_dict()
    seq_dark = not hits["method"].isin(["diamond", "phmmer"]).any()
    methods = (["foldseek"] if q.model is not None else []) + ["diamond", "phmmer"]
    result = Result(q, masked_on, hits, pred, top, call, verdict, seq_dark, methods,
                    timings, work, notes)
    write_outputs(result)
    return result


### Outputs ###

def page(result):
    # report.page for one protein, the same layout as known.md and blind_known.md
    df = pd.DataFrame([result.call])
    with_truth = result.verdict is not None
    intro = "; ".join(result.notes) + "."
    title = f"Prediction for {result.query.qid}"
    return rp.page(df, title, intro, with_truth)


def write_outputs(result):
    w = result.work
    (w / "report.md").write_text(page(result), encoding="utf-8")
    summary = {"query": result.query.qid, "accession": result.query.accession,
               "masked": result.masked, "sequence_dark": result.sequence_dark,
               "methods": result.methods, "notes": result.notes,
               "call": {k: (v if isinstance(v, (str, int, float, bool)) or v is None
                            else str(v)) for k, v in result.call.items()},
               "timings_s": {k: round(v, 1) for k, v in result.timings.items()}}
    (w / "result.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


def work_dir(cfg, key):
    base = Path(cfg.get("app", {}).get("work", "results/app"))
    tag = hashlib.md5(key.encode()).hexdigest()[:8]
    return base / f"{time.strftime('%Y%m%d_%H%M%S')}_{tag}"


### Main ###

def main():
    ap = argparse.ArgumentParser(description="predict the function of one protein")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--accession")
    g.add_argument("--sequence")
    g.add_argument("--fasta")
    ap.add_argument("--no-mask", action="store_true",
                    help="let the protein's own entry and cluster count, off is test mode")
    ap.add_argument("--config", default="config/config.yaml")
    ap.add_argument("--threads", type=int)
    args = ap.parse_args()

    res = load_resources(args.config)
    if args.accession:
        kind, text = "accession", args.accession
    else:
        kind = "sequence"
        text = args.sequence or Path(args.fasta).read_text(encoding="utf-8")
    work = work_dir(res.cfg, f"{kind}:{text}")
    try:
        q = resolve(kind, text, res, work)
    except ValueError as err:
        print(f"error: {err}")
        sys.exit(1)
    result = predict(q, res, work, mask=not args.no_mask, threads=args.threads)
    print()
    print(page(result))
    print(f"saved {work}")


if __name__ == "__main__":
    main()
