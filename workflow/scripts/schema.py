##### Shared file schema #####

### Why this exists ###

# the reference loader and the query loader both write labels.tsv
# they pull from different uniprot endpoints which return different headers
# everything goes through here so roles 3 and 4 only ever see one schema

### Notes ###

# accession is the join key everywhere, do not rename it
# multi valued fields are joined with a semicolon, never a comma
# an empty field is an empty string, not NA or None


### Columns ###

LABEL_COLUMNS = [
    "accession",
    "name",
    "organism",
    "tax_id",
    "length",
    "ec",
    "pfam",
    "go_terms",
    "go_evidence",
]

QUERY_COLUMNS = [
    "accession",
    "set",              # known, dark or bench
    "has_model",
    "mean_plddt",
    "n_go_experimental",
    "structure_class",  # folded or disordered, split on mean plddt
    "scoreable",        # yes for known and bench, no for dark, step 7 reads this
]

TRUTH_COLUMNS = [
    "accession",
    "ec",
    "pfam",
    "go_terms",
    "go_evidence",
]

# fields we ask uniprot for, in this order
# the tsv comes back in the same order so we map by position, not by header text
UNIPROT_TSV_FIELDS = (
    "accession,protein_name,organism_name,organism_id,length,ec,xref_pfam,go_id"
)

# GO evidence codes that mean a human looked at an experiment
# everything else is electronic and was often assigned by sequence similarity
EXPERIMENTAL_EVIDENCE = {"EXP", "IDA", "IPI", "IMP", "IGI", "IEP", "TAS", "IC", "HDA", "HMP"}


### Converters ###

def from_tsv_line(line):
    # one row of the uniprot tsv stream into our schema
    parts = line.rstrip("\n").split("\t")
    parts += [""] * (8 - len(parts))
    acc, name, org, taxid, length, ec, pfam, go = parts[:8]
    return {
        "accession": acc,
        "name": name,
        "organism": org,
        "tax_id": taxid,
        "length": length,
        "ec": clean_list(ec),
        "pfam": clean_list(pfam),
        "go_terms": clean_list(go),
        "go_evidence": "",   # not available in the tsv export, see note above
    }


def from_json_entry(entry):
    # one uniprot json entry into our schema, this path keeps evidence codes
    desc = entry.get("proteinDescription", {})
    rec = desc.get("recommendedName", {})
    if not rec:
        # uncharacterized entries often have submittedName instead
        sub = desc.get("submissionNames") or desc.get("submittedName") or []
        rec = sub[0] if isinstance(sub, list) and sub else {}

    go, evidence, pfam = [], [], []
    for x in entry.get("uniProtKBCrossReferences", []):
        if x["database"] == "GO":
            go.append(x["id"])
            code = ""
            for p in x.get("properties", []):
                if p["key"] == "GoEvidenceType":
                    # arrives as "IDA:UniProtKB", we want the code
                    code = p["value"].split(":")[0]
            evidence.append(code)
        elif x["database"] == "Pfam":
            pfam.append(x["id"])

    return {
        "accession": entry["primaryAccession"],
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


def clean_list(field):
    # uniprot tsv separates with "; ", we use ";" with no space
    return ";".join(p.strip() for p in field.split(";") if p.strip())


def count_experimental(evidence_field):
    # how many GO terms rest on an experiment rather than on homology
    codes = [c for c in evidence_field.split(";") if c]
    return sum(1 for c in codes if c in EXPERIMENTAL_EVIDENCE)
