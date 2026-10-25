##### GO and EC hierarchies #####

### What this does ###

# parent terms for GO and EC, so step 7 can give credit for a correct label that
# is less specific than the truth, the way CAFA scores function prediction
# GO parents come from go-basic.obo, is_a and part_of edges
# EC parents come from the number itself, 3.2.1.17 implies 3, 3.2 and 3.2.1

### Usage ###

# python workflow/scripts/go_tree.py --config config/config.yaml
# downloads go-basic.obo to evaluate.go_obo, skips it if it is already there

### Notes ###

# go-basic has no edges that cross the three GO namespaces, so a term's ancestors
# stay in its own namespace
# the three namespace roots are dropped, every protein would get them for free
# alt_id terms are mapped to their primary id, obsolete terms have no parents
# the obo release changes monthly, the data-version line is printed and logged


import argparse
import sys
from collections import defaultdict
from pathlib import Path

import requests
import yaml


### Settings ###

ROOTS = {"GO:0008150", "GO:0003674", "GO:0005575"}
TIMEOUT = 300


### GO ###

class GoTree:

    def __init__(self, path):
        self.parents = defaultdict(set)
        self.primary = {}
        self.names = {}
        self.namespaces = {}
        self.version = ""
        self._memo = {}
        current = None
        in_term = False
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                line = line.rstrip("\n")
                if line.startswith("data-version:"):
                    self.version = line.split(":", 1)[1].strip()
                if line.startswith("["):
                    in_term = line == "[Term]"
                    current = None
                    continue
                if not in_term or ": " not in line:
                    continue
                key, value = line.split(": ", 1)
                if key == "id":
                    current = value
                elif current is None:
                    continue
                elif key == "name":
                    self.names[current] = value
                elif key == "namespace":
                    self.namespaces[current] = value
                elif key == "alt_id":
                    self.primary[value] = current
                elif key == "is_a":
                    self.parents[current].add(value.split()[0])
                elif key == "relationship":
                    rel, target = value.split()[:2]
                    if rel == "part_of":
                        self.parents[current].add(target)

    def name(self, term):
        return self.names.get(self.primary.get(term, term), "")

    def namespace(self, term):
        # molecular_function, biological_process or cellular_component
        return self.namespaces.get(self.primary.get(term, term), "")

    def ancestors(self, term):
        # the term itself and everything above it, roots removed
        term = self.primary.get(term, term)
        if term in self._memo:
            return self._memo[term]
        seen, stack = set(), [term]
        while stack:
            t = stack.pop()
            if t in seen:
                continue
            seen.add(t)
            stack.extend(self.parents.get(t, ()))
        out = frozenset(seen - ROOTS)
        self._memo[term] = out
        return out


### EC ###

def ec_ancestors(ec):
    # 3.2.1.17 -> 3, 3.2, 3.2.1, 3.2.1.17. a dash ends the number, 3.2.2.- -> 3, 3.2, 3.2.2
    parts = []
    for p in ec.split("."):
        if p in ("", "-"):
            break
        parts.append(p)
    return frozenset(".".join(parts[:i]) for i in range(1, len(parts) + 1))


### Propagation ###

def propagate(labels, up):
    # a set of labels and everything above them
    out = set()
    for label in labels:
        out |= up(label)
    return out


def propagate_scores(scores, up):
    # label -> score, a parent takes the highest score of any child predicted under it
    out = {}
    for label, s in scores.items():
        for a in up(label):
            if s > out.get(a, -1.0):
                out[a] = s
    return out


### Download ###

def fetch(url, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    with requests.get(url, stream=True, timeout=TIMEOUT) as r:
        r.raise_for_status()
        with open(tmp, "wb") as fh:
            for chunk in r.iter_content(1 << 20):
                fh.write(chunk)
    tmp.replace(path)


def main():
    ap = argparse.ArgumentParser(description="download go-basic.obo")
    ap.add_argument("--config", default="config/config.yaml")
    args = ap.parse_args()
    with open(args.config) as fh:
        ecfg = yaml.safe_load(fh)["evaluate"]
    path = Path(ecfg["go_obo"])
    if not path.exists():
        print(f"downloading {ecfg['go_obo_url']}")
        fetch(ecfg["go_obo_url"], path)
    tree = GoTree(path)
    print(f"{path}: {len(tree.parents)} terms with parents, release {tree.version}")
    if len(tree.parents) < 10000:
        print("fewer terms than expected, the download may be truncated")
        sys.exit(1)


if __name__ == "__main__":
    main()
