##### Dark Proteome app #####

### What this does ###

# a web page over predict_one.py. a uniprot accession or a protein sequence goes in,
# the predicted identity and function come out, each label with its calibrated chance,
# with the hits behind it, the structure, and for an annotated protein the check
# against uniprot
# every number on the page comes from predict_one.predict, the pipeline's own code

### Usage ###

# from the repo root, inside the conda env
#   conda install -c conda-forge --freeze-installed streamlit=1.59.1 starlette=1.7.0   once
#   streamlit run app/app.py
# then open http://localhost:8501
# .streamlit/config.toml in the repo root hides the Deploy button and skips the first
# run prompt. local only, the databases the app needs are not in git
# a fresh env from lock.yaml already has both. 1.59.1 is the newest streamlit that
# accepts lock.yaml's pyarrow 25.0.0, and it drops page requests under starlette 1.8
# and newer, so starlette stays at 1.7.0. pyarrow 25.0.0 segfaults on a rerun, the
# allocator line below avoids it

### Notes ###

# test mode, on by default, hides the protein's own entry and its cluster the way the
# benchmark did, so a known protein is predicted as if unknown and then checked
# the reference loads once per server, the first query waits for it
# a query takes about a minute, most of it the foldseek and phmmer searches
# 3Dmol.js for the structure viewer comes from cdnjs, so the viewer needs internet


import json
import os
import shutil
import sys
from pathlib import Path

# pyarrow 25.0.0 bundles a mimalloc that segfaults once the thread that first loaded it
# exits and another thread allocates, which is every streamlit rerun (apache/arrow
# #50471). the system allocator avoids it. has to be set before pyarrow loads
os.environ.setdefault("ARROW_DEFAULT_MEMORY_POOL", "system")

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402
import streamlit.components.v1 as components

ROOT = Path(__file__).resolve().parent.parent
os.chdir(ROOT)
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import predict_one as po  # noqa: E402


### Settings ###

BENCHMARK = ROOT / "reports" / "benchmark_2026-10-24" / "metrics"
VIEWER_JS = "https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.4.2/3Dmol-min.js"
PLDDT_BANDS = [(90, "#0053D6", "very high"), (70, "#65CBF3", "confident"),
               (50, "#FFDB13", "low"), (0, "#FF7D45", "very low")]
EXAMPLES = {
    "Lysozyme C, chicken": ("accession", "P00698"),
    "Myoglobin, human": ("accession", "P02144"),
    "Uncharacterized protein, African swine fever virus": ("accession", "Q65196"),
    "Uncharacterized protein, human": ("accession", "Q9NWQ9"),
}
LINKS = {
    "uniprot": "https://www.uniprot.org/uniprotkb/{}/entry",
    "go_terms": "https://www.ebi.ac.uk/QuickGO/term/{}",
    "pfam": "https://www.ebi.ac.uk/interpro/entry/pfam/{}",
    "ec": "https://enzyme.expasy.org/EC/{}",
}
ASPECT_NAMES = {"MF": "Molecular function", "BP": "Biological process",
                "CC": "Cellular component"}
METHOD_NAMES = {"foldseek": "Foldseek", "diamond": "DIAMOND", "phmmer": "phmmer"}

st.set_page_config(page_title="Dark Proteome", page_icon="🧬", layout="wide")


### Loading ###

@st.cache_resource(show_spinner="Loading the reference, under a minute the first time")
def resources():
    return po.load_resources("config/config.yaml", progress=lambda m: None)


@st.cache_data
def benchmark():
    # headline numbers from the benchmark, to put a chance in context
    out = {}
    f = BENCHMARK / "fmax_uplift.csv"
    if f.exists():
        u = pd.read_csv(f)
        u = u[(u["set"] == "bench") & (u["split"] == "test")]
        out["fmax"] = u
    c = BENCHMARK / "calibration.csv"
    if c.exists():
        out["calibration"] = pd.read_csv(c)
    return out


def missing_tools():
    return [t for t in ("foldseek", "diamond", "phmmer") if shutil.which(t) is None]


def version_problem():
    # streamlit before 1.62 drops page requests under starlette 1.8 and newer, the fix
    # is starlette 1.7.0, a pure python package, nothing else in the env changes
    from importlib.metadata import version
    try:
        sv, lv = version("streamlit"), version("starlette")
        if (tuple(int(x) for x in sv.split(".")[:2]) < (1, 62)
                and tuple(int(x) for x in lv.split(".")[:2]) >= (1, 8)):
            # -p names the env this page runs from, so the fix cannot land in another one
            return (f"Streamlit {sv} with Starlette {lv} drops some page requests. Stop the "
                    f"app with Ctrl+C, run `conda install -y -p {sys.prefix} -c conda-forge "
                    f"starlette=1.7.0`, then start it again.")
    except Exception:
        return None
    return None


def software():
    # versions and the arrow allocator, for the Details tab
    from importlib.metadata import version
    import pyarrow
    return (f"Streamlit {version('streamlit')}, pyarrow {pyarrow.__version__}, Arrow memory "
            f"pool {pyarrow.default_memory_pool().backend_name}")


### Helpers ###

def link(kind, value):
    return LINKS[kind].format(value) if value else ""


def pct(x):
    return f"{x:.0%}" if pd.notna(x) else "-"


def pretty_from(text):
    # "diamond, e 1.8e-40" as "DIAMOND, E value 1.8e-40"
    for k, v in METHOD_NAMES.items():
        text = text.replace(k, v)
    return text.replace(", e ", ", E value ")


def short_organism(org):
    # "Homo sapiens (Human)" as "Homo sapiens", strain notes dropped too
    return str(org).split(" (")[0]


def combined(r):
    # the combined labels, each with the chance every single method gave it
    p = r.predictions
    if p.empty:
        return p
    single = p[p["method"] != "combined"]
    per = single.pivot_table(index=["type", "prediction"], columns="method", values="score",
                             aggfunc="max")
    comb = p[p["method"] == "combined"].copy()
    for m in METHOD_NAMES:
        col = per[m] if m in per.columns else pd.Series(dtype=float)
        comb[m] = [col.get((t, x)) for t, x in zip(comb["type"], comb["prediction"])]
    return comb.sort_values("score", ascending=False)


def truth_sets(r, res):
    # the protein's own uniprot labels, parents included, to mark the calls
    e = r.query.entry
    if e is None:
        return None
    t = po.truth_of(e)
    all_go = {g for g in e["go_terms"].split(";") if g}
    up = res.go.ancestors if res.go else (lambda x: frozenset([x]))
    return {"go_exp": po.propagate(t["go_terms"], up), "go_all": po.propagate(all_go, up),
            "pfam": t["pfam"], "ec": po.propagate(t["ec"], po.ec_ancestors)}


def mark(t, kind, label):
    # whether the protein's own UniProt entry has the label, parents count
    if t is None:
        return ""
    if kind == "go_terms":
        if label in t["go_exp"]:
            return "experimental"
        if label in t["go_all"]:
            return "electronic"
        return "no"
    if kind == "pfam":
        return "yes" if label in t["pfam"] else "no"
    return "yes" if label in t["ec"] else "no"


def label_frame(df, kind, t, with_truth):
    # chances as percents, the combined one as a bar and each method's beside it
    out = pd.DataFrame({
        "Label": [link(kind, x) for x in df["prediction"]],
        "Name": df["name"].fillna("").values,
        "Chance": (df["score"].astype(float) * 100).values,
    })
    if kind == "pfam":
        out["Name"] = [f"{n} (no known function)" if u else n
                       for n, u in zip(df["name"].fillna(""), df["unknown_function"])]
    for m, name in METHOD_NAMES.items():
        # text, so a method that said nothing shows an empty cell, not None
        out[name] = [f"{v:.0%}" if pd.notna(v) else "" for v in df[m].astype(float)]
    if with_truth:
        out["In UniProt"] = [mark(t, kind, x) for x in df["prediction"]]
    return out


def show_labels(df, kind, t, with_truth, key):
    if df.empty:
        st.caption("None.")
        return
    pattern = {"go_terms": r".*/term/(.*)", "pfam": r".*/pfam/(.*)", "ec": r".*/EC/(.*)"}[kind]
    config = {
        "Label": st.column_config.LinkColumn("Label", display_text=pattern, width=100),
        "Name": st.column_config.TextColumn("Name", width="large"),
        "Chance": st.column_config.ProgressColumn(
            "Chance", min_value=0, max_value=100, format="%.0f%%", width="small",
            help="Combined chance, the highest any method gave after calibration"),
    }
    for name in METHOD_NAMES.values():
        config[name] = st.column_config.TextColumn(
            name, width="small",
            help=f"Chance from {name} alone, empty when its hits did not carry this label")
    config["In UniProt"] = st.column_config.TextColumn(
        "In UniProt", width="small",
        help="Whether the protein's own UniProt entry has this label or a child of it. "
             "For GO, experimental or electronic evidence")
    st.dataframe(label_frame(df, kind, t, with_truth), hide_index=True, width="stretch",
                 key=key, column_config=config)


def viewer(path, height=430, key="v"):
    # the model as a cartoon, coloured by pLDDT the way the alphafold database does
    data = json.dumps(Path(path).read_text(encoding="utf-8", errors="replace"))
    colour = " : ".join(f'a.b >= {lo} ? "{c}"' for lo, c, _ in PLDDT_BANDS[:-1])
    colour += f' : "{PLDDT_BANDS[-1][1]}"'
    html = f"""
<div id="{key}" style="width:100%;height:{height}px;position:relative;"></div>
<script src="{VIEWER_JS}"></script>
<script>
  const box = document.getElementById("{key}");
  if (typeof $3Dmol === "undefined") {{
    box.innerHTML = "<p style='font-family:sans-serif;color:#666'>The 3D viewer could not " +
      "load 3Dmol.js from cdnjs. It needs an internet connection.</p>";
  }} else {{
    const v = $3Dmol.createViewer(box, {{backgroundColor: "white"}});
    v.addModel({data}, "cif");
    v.setStyle({{}}, {{cartoon: {{colorfunc: function(a) {{ return {colour}; }}}}}});
    v.zoomTo();
    v.render();
  }}
</script>"""
    if hasattr(st, "iframe"):
        st.iframe(html, height=height + 10)
    else:
        components.html(html, height=height + 10)


def legend():
    chips = " ".join(
        f'<span style="display:inline-block;width:12px;height:12px;background:{c};'
        f'margin:0 4px 0 12px;vertical-align:middle;"></span>{name} ({"≥" + str(lo) if lo else "<50"})'
        for lo, c, name in PLDDT_BANDS)
    st.markdown(f"<small>pLDDT {chips}</small>", unsafe_allow_html=True)


### Sidebar ###

def sidebar(res):
    st.sidebar.header("Settings")
    mask = st.sidebar.toggle(
        "Test mode", value=True,
        help="Hides the protein's own Swiss-Prot entry and its close relatives from the "
             "search, the way the benchmark did, so a known protein is predicted as if it "
             "were unknown and the call can be checked against UniProt. Off, every hit "
             "counts. Only matters for proteins in Swiss-Prot.")
    cpus = os.cpu_count() or 4
    # half the machine by default, or the config's threads if that is more
    start = min(max(int(res.cfg.get("threads", 4)), cpus // 2), cpus)
    threads = st.sidebar.slider("CPU threads", 1, cpus, start)

    st.sidebar.header("How good is it")
    b = benchmark()
    if "fmax" in b:
        u = b["fmax"]
        rows = []
        for t, name in (("go_tree", "GO"), ("ec_tree", "EC"), ("pfam", "Pfam")):
            d = u[(u["subset"] == "sequence_dark") & (u["type"] == t)]
            a = u[(u["subset"] == "all") & (u["type"] == t)]
            if len(d) and len(a):
                rows.append({"Label": name,
                             "Sequence dark": float(d["combined_fmax"].iloc[0]),
                             "All proteins": float(a["combined_fmax"].iloc[0])})
        st.sidebar.dataframe(
            pd.DataFrame(rows), hide_index=True, width="stretch",
            column_config={c: st.column_config.NumberColumn(c, format="%.2f")
                           for c in ("Sequence dark", "All proteins")})
        st.sidebar.caption(
            "Fmax on benchmark test proteins, 1 is perfect. Sequence dark means DIAMOND and "
            "phmmer find nothing once close relatives are hidden, structure is all there is. "
            "GO and EC count a correct parent term.")
    if "calibration" in b:
        c = b["calibration"].set_index("method")
        if "combined" in c.index:
            st.sidebar.caption(
                f"Chances are calibrated on the benchmark: average gap between the chance "
                f"and how often a label was right, {c.at['combined', 'ece_calibrated']:.2f} "
                f"on test proteins.")
    st.sidebar.header("Earlier results")
    hist = st.session_state.get("history", [])
    if hist:
        labels = [h[0] for h in hist]
        pick = st.sidebar.radio("Show", labels, index=0, label_visibility="collapsed")
        st.session_state["shown"] = labels.index(pick)
    else:
        st.sidebar.caption("None yet.")
    return mask, threads


### Input ###

def use_example():
    name = st.session_state.get("example")
    if name in EXAMPLES:
        kind, value = EXAMPLES[name]
        st.session_state["kind"] = "UniProt accession" if kind == "accession" else "Sequence"
        st.session_state["acc_text" if kind == "accession" else "seq_text"] = value


def inputs():
    st.selectbox("Try an example", ["", *EXAMPLES], key="example", on_change=use_example,
                 format_func=lambda x: x or "Pick one")
    # the choice sits outside the form, a widget inside one does not rerun the page,
    # so the box would not switch until the next Predict
    kind = st.radio("Input", ["UniProt accession", "Sequence"], horizontal=True, key="kind")
    with st.form("query"):
        if kind == "UniProt accession":
            text = st.text_input("UniProt accession", key="acc_text", placeholder="P00698")
        else:
            text = st.text_area("Protein sequence, plain or FASTA", key="seq_text", height=140,
                                placeholder=">my protein\nMRSLLILVLCFLPLAALGKVFGRCELAAAMKRHGLDNYRG...")
        go = st.form_submit_button("Predict", type="primary")
    return ("accession" if kind == "UniProt accession" else "sequence"), text, go


def run(kind, text, mask, threads, res):
    work = po.work_dir(res.cfg, f"{kind}:{text}:{mask}")
    r, error = None, None
    with st.status("Running the pipeline", expanded=True) as status:
        try:
            q = po.resolve(kind, text, res, work, progress=status.write)
            r = po.predict(q, res, work, mask=mask, threads=threads, progress=status.write)
        except ValueError as err:
            error = str(err)
        except SystemExit:
            error = ("A search step stopped. Check the terminal running streamlit for the "
                     "message, usually a missing tool or database.")
        if error:
            status.update(label="Stopped", state="error", expanded=False)
        else:
            status.update(label=f"Done in {sum(r.timings.values()):.0f} s", state="complete",
                          expanded=False)
    # outside the status box, which closes, so the reason stays in view
    if error:
        st.error(error)
    return r


### Result ###

def headline(r):
    c, q = r.call, r.query
    st.caption(f"PREDICTION FOR {q.qid}" if q.accession else "PREDICTION FOR YOUR SEQUENCE")
    # report.predict names a query with no surviving hit "no hit survived"
    st.markdown(f"## {c.get('predicted_name') if c.get('best_hit') else 'No prediction'}")
    if c.get("best_hit"):
        st.caption(f"Named after its closest hit [{c['best_hit']}]({link('uniprot', c['best_hit'])}), "
                   f"{c.get('best_hit_organism', '')}, {pretty_from(c.get('best_hit_from', ''))}. "
                   f"Query {q.qid}, {len(q.sequence)} residues.")
    comb = combined(r)
    cols = st.columns(4)
    cols[0].metric("Best label chance", pct(comb["score"].max()) if len(comb) else "-",
                   help="The highest calibrated chance among the predicted labels.")
    cols[1].metric("Sequence search", "Dark" if r.sequence_dark else "Found",
                   help="Found means DIAMOND or phmmer found relatives. Dark means they found "
                        "nothing, the call rests on structure alone.")
    cols[2].metric("Structure", f"pLDDT {float(q.plddt):.0f}" if q.plddt not in (None, "") else
                   ("Model, no pLDDT" if q.model is not None else "No model"),
                   help="Mean pLDDT of the AlphaFold model, above 70 is a confident fold.")
    cols[3].metric("Mode", "Test" if r.masked else "Full search",
                   help="Test hides the protein's own entry and its cluster from the search.")
    for n in r.notes:
        st.caption(n)

    best = {}
    for t in ("ec", "pfam"):
        d = comb[comb["type"] == t]
        if len(d):
            best[t] = d.iloc[0]
    go = comb[comb["type"] == "go_terms"]
    lines = []
    if "ec" in best:
        e = best["ec"]
        name = f" {e['name']}" if e["name"] else ""
        lines.append(f"**Enzyme** EC {e['prediction']}{name}, chance {pct(e['score'])}")
    if "pfam" in best:
        p = best["pfam"]
        name = f" {p['name']}" if p["name"] else ""
        flag = ", a family with no known function" if p["unknown_function"] else ""
        lines.append(f"**Family** {p['prediction']}{name}{flag}, chance {pct(p['score'])}")
    for asp in ("MF", "BP"):
        g = go[go["aspect"] == asp]
        if len(g):
            lines.append(f"**{ASPECT_NAMES[asp]}** {g.iloc[0]['name']}, chance "
                         f"{pct(g.iloc[0]['score'])}")
    if lines:
        st.markdown("  \n".join(lines))
    else:
        st.warning("No labels survived. Nothing in the reference is close enough, by sequence "
                   "or by structure, to transfer a function from.")
    if r.verdict is not None and r.masked:
        v = r.verdict
        who = f"{v['accession']} {v['true_name']}"
        parts = [p for p in (verdict_words("EC", v["ec_verdict"]),
                             verdict_words("Pfam", v["pfam_verdict"]),
                             verdict_words("GO", v["go_verdict"])) if p]
        if parts:
            st.info(f"Check against UniProt, {who}: {', '.join(parts)}.")
        else:
            st.info(f"UniProt has no EC, Pfam or experimental GO for {who}, so there is "
                    f"nothing to check this call against.")


def verdict_value(v):
    # report.reveal says "no true EC" when uniprot has nothing to grade against
    return "none in UniProt" if v.startswith(("no true", "no experimental")) else v


def verdict_words(kind, v):
    # one verdict for the check line, None when uniprot has nothing to grade against
    if v.startswith(("no true", "no experimental")):
        return None
    if v == "none predicted":
        return f"no {kind} predicted"
    return {"EC": f"EC {v}", "Pfam": f"Pfam {v}", "GO": f"GO top five {v} right"}[kind]


def tab_function(r, t, with_truth, n_go):
    comb = combined(r)
    go = comb[comb["type"] == "go_terms"]
    st.caption("Chance is calibrated on the benchmark: a label at 70% was right about 70% of "
               "the time. The three method columns show what structure and sequence each said "
               "on their own. GO chances run low because UniProt's experimental GO is "
               "incomplete, a right term often has no experiment behind it yet.")
    for asp in ("MF", "BP", "CC"):
        st.markdown(f"**{ASPECT_NAMES[asp]}**")
        show_labels(go[go["aspect"] == asp].head(n_go), "go_terms", t, with_truth, f"go_{asp}")


def tab_families(r, t, with_truth):
    comb = combined(r)
    st.markdown("**Pfam families**")
    show_labels(comb[comb["type"] == "pfam"], "pfam", t, with_truth, "pfam")
    st.markdown("**Enzyme classes**")
    show_labels(comb[comb["type"] == "ec"], "ec", t, with_truth, "ec")


def tab_hits(r):
    names = {"foldseek": "Foldseek, structure", "diamond": "DIAMOND, sequence",
             "phmmer": "phmmer, sequence"}
    have = [m for m in ("foldseek", "diamond", "phmmer") if m in r.top and not r.top[m].empty]
    if not have:
        st.caption("No hits survived.")
        return
    st.caption("The best surviving hits per method. Voted marks the ones that transferred "
               "labels. A TM score above 0.5 means the same fold.")
    for m, tab in zip(have, st.tabs([names[m] for m in have])):
        with tab:
            t = r.top[m]
            d = pd.DataFrame({
                "Rank": t["rank"].values,
                "Hit": [link("uniprot", a) for a in t["target"]],
                "Name": t["name"].values,
                "Organism": [short_organism(o) for o in t["organism"]],
            })
            if m == "foldseek":
                d["TM score"] = t["tm_score"].astype(float).values
            d["E value"] = t["evalue"].astype(float).values
            d["Bits"] = t["bits"].astype(float).values
            d["Voted"] = t["voted"].values
            if m == "foldseek":
                st.caption("Ranked by TM score, the order step 6 uses.")
            st.dataframe(d, hide_index=True, width="stretch", key=f"hits_{m}",
                         column_config={
                             "Rank": st.column_config.NumberColumn("Rank", width=50),
                             "Hit": st.column_config.LinkColumn(
                                 "Hit", display_text=r".*/uniprotkb/(.*)/entry", width="small"),
                             "Name": st.column_config.TextColumn("Name", width="large"),
                             "Organism": st.column_config.TextColumn("Organism", width="medium"),
                             "TM score": st.column_config.NumberColumn(
                                 "TM score", format="%.2f", width="small"),
                             "E value": st.column_config.NumberColumn(
                                 "E value", format="%.1e", width="small"),
                             "Bits": st.column_config.NumberColumn(
                                 "Bits", format="%.0f", width="small"),
                             "Voted": st.column_config.CheckboxColumn("Voted", width="small"),
                         })
    missing = [METHOD_NAMES[m] for m in r.methods if m not in have]
    if missing:
        st.caption(f"No surviving hits from {', '.join(missing)}.")


def tab_structure(r, res):
    q = r.query
    if q.model is None:
        st.info("No AlphaFold model for this query, so it was searched by sequence only. "
                "Enter a UniProt accession, or a sequence that is in UniProt, to search by "
                "structure too.")
        return
    left, right = st.columns(2)
    with left:
        plddt = f", mean pLDDT {float(q.plddt):.0f}" if q.plddt not in (None, "") else ""
        st.markdown(f"**Query, {q.qid}**{plddt}")
        viewer(q.model, key="query_model")
        legend()
    with right:
        fs = r.top.get("foldseek")
        if fs is None or fs.empty:
            st.caption("No surviving structural hit to compare.")
        else:
            h = fs.iloc[0]
            st.markdown(f"**Best structural hit, {h['target']}** {h['name']}, "
                        f"TM score {h['tm_score']:.2f}")
            path = r.work / "hit_models" / f"{h['target']}.cif"
            if not path.exists():
                slot = st.empty()
                if slot.button("Load its model", key="load_hit"):
                    path.parent.mkdir(parents=True, exist_ok=True)
                    with st.spinner("Fetching the model from AlphaFold"):
                        po.fetch_model(h["target"], path.parent)
                    slot.empty()
                    if not path.exists():
                        st.caption("No AlphaFold model could be fetched for this hit.")
            if path.exists():
                viewer(path, key="hit_model")
    prof = po.plddt_profile(q.model)
    st.markdown("**pLDDT along the sequence**")
    st.area_chart(prof.set_index("residue"), height=180)


def tab_check(r, res, t):
    e = r.query.entry
    if e is None:
        st.caption("Not in UniProt, nothing to check against.")
        return
    v = r.verdict or {}
    if not r.masked:
        st.warning("Test mode is off, so the protein's own entry and close relatives were "
                   "searchable. Matches here are expected and are not a test. Turn test mode "
                   "on to predict it as if it were unknown.")
    st.markdown(f"**{e['accession']}, {po.rp.short_name(e['name'])}**, {e['organism']}  \n"
                f"[Open in UniProt]({link('uniprot', e['accession'])})")
    cols = st.columns(3)
    cols[0].metric("EC, levels right", verdict_value(v.get("ec_verdict", "-")))
    cols[1].metric("Pfam, top call", verdict_value(v.get("pfam_verdict", "-")))
    cols[2].metric("GO, top five right", verdict_value(v.get("go_verdict", "-")))
    st.caption("GO counts a predicted term as right when it is an experimental term of the "
               "protein or a parent of one, the same rule as the benchmark.")
    rows = []
    for g in sorted(po.truth_of(e)["go_terms"]):
        rows.append({"Experimental GO": link("go_terms", g),
                     "Name": res.go.name(g) if res.go else "",
                     "Aspect": po.ASPECTS.get(res.go.namespace(g), "") if res.go else ""})
    c1, c2 = st.columns([2, 1])
    with c1:
        if rows:
            st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch",
                         column_config={"Experimental GO": st.column_config.LinkColumn(
                             "Experimental GO", display_text=r".*/term/(.*)")})
        else:
            st.caption("No experimental GO terms.")
    with c2:
        ec = [f"{x} {res.ec_name.get(x, '')}" for x in e["ec"].split(";") if x]
        st.markdown("**EC** " + ("; ".join(ec) or "none"))
        pf = [f"{x} {res.pfam_name.get(x, '')}" for x in e["pfam"].split(";") if x]
        st.markdown("**Pfam** " + ("; ".join(pf) or "none"))


def tab_details(r, res):
    cfg = res.cfg
    tr = {m: po.method_params(cfg, m) for m in po.METHODS}
    st.markdown("**What ran**")
    st.markdown(
        "".join(f"- {n}\n" for n in r.notes) +
        f"- Searches: {', '.join(METHOD_NAMES[m] for m in r.methods)}\n"
        f"- Foldseek: E value up to {tr['foldseek'].get('max_evalue')}, top "
        f"{tr['foldseek']['top_hits']} hits vote, score `{tr['foldseek']['scheme']}`\n"
        f"- DIAMOND and phmmer: E value up to {cfg['search']['diamond']['evalue']}, top "
        f"{tr['diamond']['top_hits']} hits vote, score `{tr['diamond']['scheme']}`\n"
        f"- Calibration: `{cfg['calibrate']['curves']}`\n"
        f"- Time: " + ", ".join(f"{k} {v:.0f} s" for k, v in r.timings.items()) + "\n"
        f"- Software: {software()}")
    st.markdown("**Downloads**")
    c = st.columns(4)
    w = r.work
    c[0].download_button("Report, markdown", (w / "report.md").read_bytes(),
                         file_name=f"{r.query.qid}_report.md")
    c[1].download_button("Labels, CSV", combined(r).to_csv(index=False).encode(),
                         file_name=f"{r.query.qid}_labels.csv")
    c[2].download_button("Hits, CSV", r.hits.to_csv(index=False).encode(),
                         file_name=f"{r.query.qid}_hits.csv")
    c[3].download_button("Summary, JSON", (w / "result.json").read_bytes(),
                         file_name=f"{r.query.qid}_result.json")
    st.caption(f"Everything for this run is in `{w}`.")


def show(r, res, n_go):
    headline(r)
    t = truth_sets(r, res)
    with_truth = t is not None
    tabs = st.tabs(["Function", "Families and enzymes", "Hits", "Structure",
                    "Check against UniProt", "Details"])
    with tabs[0]:
        tab_function(r, t, with_truth, n_go)
    with tabs[1]:
        tab_families(r, t, with_truth)
    with tabs[2]:
        tab_hits(r)
    with tabs[3]:
        tab_structure(r, res)
    with tabs[4]:
        tab_check(r, res, t)
    with tabs[5]:
        tab_details(r, res)


### Page ###

def main():
    st.title("Dark Proteome")
    st.caption("Predict what a protein is and what it does from its structure and sequence. "
               "BIOT 670i, Fall 2026.")
    problem = version_problem()
    if problem:
        st.warning(problem)
    gone = missing_tools()
    if gone:
        st.error(f"Not found on PATH: {', '.join(gone)}. Start streamlit from the pipeline's "
                 f"conda env, for example `conda activate dark-proteome-rebuild`.")
    res = resources()
    mask, threads = sidebar(res)
    kind, text, go = inputs()
    if go and not text.strip():
        st.warning("Enter a UniProt accession or a protein sequence first.")
    if go and text.strip():
        r = run(kind, text.strip(), mask, threads, res)
        if r is not None:
            q = r.query
            name = q.qid if q.accession else f"sequence {q.sequence[:8]}"
            label = f"{name}, {'test' if r.masked else 'full'}"
            hist = [h for h in st.session_state.get("history", []) if h[0] != label]
            st.session_state["history"] = [(label, r)] + hist[:4]
            st.session_state["shown"] = 0
            st.rerun()
    hist = st.session_state.get("history", [])
    if hist:
        n_go = int(res.cfg.get("app", {}).get("go_shown", 12))
        show(hist[st.session_state.get("shown", 0)][1], res, n_go)


main()
