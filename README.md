![Dark Proteome](docs/banner.svg)

# Identifying the Dark Proteome

BIOT 670i Capstone in Bioinformatics, Fall 2026. Dr. Wolfgang Rumpf.
Tyler Maire, Matt Kubit, Crystal Canales, Roxana Mobini.

Predict protein function from structural similarity instead of sequence similarity.
DIAMOND and HMMER are the baseline. Does structure recover function that sequence
search misses?

## Steps

| # | Step | Role | Rule file | Status |
|---|------|------|-----------|--------|
| 1 | Get the data. Query sets and the reference. | 1 | `01_data.smk` | done |
| 2 | Cluster the reference with MMseqs2. | 1 | `02_cluster.smk` | done |
| 3 | Build the query set, dark flag, dev/test split. | 1 | `03_queries.smk` | done |
| 4 | Structures and search. Foldseek, DIAMOND, HMMER. | 2 | `04_search.smk` | open |
| 5 | Mask self hits and close homologs. | 3 | `05_mask.smk` | |
| 6 | Transfer GO, EC and Pfam with a confidence score. | 3 | `06_transfer.smk` | |
| 7 | Evaluate. Uplift over the baseline, calibration. | 4 | `07_evaluate.smk` | |

## Setup

Needs Linux. MMseqs2, Foldseek, DIAMOND and HMMER have no Windows build.

On Windows, `wsl --install` in admin PowerShell. Your drives mount under `/mnt`, so
`cd` to wherever you cloned this. Set your git name and email inside WSL, it does not
inherit them. On Mac and Linux nothing extra is needed.

Miniconda if you do not have it: https://docs.conda.io/en/latest/miniconda.html

```bash
conda env create -f workflow/envs/environment.yaml
conda activate dark-proteome
which mmseqs foldseek diamond hmmscan
```

All four must resolve inside the environment. Versions pinned in
`workflow/envs/lock.yaml`.

Working under `/mnt` is about 40% slower than the Linux filesystem. Fine so far. If
Foldseek crawls in step 4, move `resources/` across.

## Running it

Run in this order, each one needs the last.

```bash
python workflow/scripts/fetch_queries.py --config config/config.yaml      # 40s
python workflow/scripts/fetch_reference.py --config config/config.yaml    # 8 min, 350 MB
python workflow/scripts/cluster_reference.py --config config/config.yaml  # 5 min
python workflow/scripts/build_queries.py --config config/config.yaml      # 5 min
python workflow/scripts/make_tables.py
python workflow/scripts/plot_query_sets.py
```

Or through snakemake, which does the same thing:

```bash
snakemake --use-conda --cores 4
```

Steps 4 to 7 are stubs, so snakemake reports missing input for `metrics.csv`.

Flags. `fetch_reference.py --taxon 83333` restricts to *E. coli* for a fast test.
`--normalize-only` rewrites FASTA headers without re-downloading.
`cluster_reference.py --convert-only` skips MMseqs2. `build_queries.py --screen-only`
reuses an existing screen. Everything caches, rerunning is cheap.

`python workflow/scripts/status.py` prints where the pipeline stands.

## Layout

```
config/config.yaml     every parameter, nothing hard coded in a rule
workflow/
  Snakefile            wires the seven steps together
  rules/               one .smk per step, one owner each
  scripts/             python called by the rules
  envs/                environment.yaml and lock.yaml
resources/             downloaded data, not in git
results/               intermediates, not in git
reports/metrics/       tables, committed
reports/figures/       figures, committed
docs/notes.md          what the query sets are and what we found
```

Not in git: structures, sequence databases, search hits, anything large. If a script
cannot regenerate it, it does not belong here.

## File contract

Do not change a schema without telling everyone.

| File | Columns | From |
|---|---|---|
| `resources/queries/queries.fasta` | accession is the record id | 1 |
| `resources/queries/labels.tsv` | accession, name, organism, tax_id, length, ec, pfam, go_terms, go_evidence | 1 |
| `resources/queries/queries.tsv` | accession, set, split, has_model, mean_plddt, n_go_experimental, structure_class, scoreable, cluster_id, cluster_size, n_hits_raw, n_hits_masked, best_evalue_masked, best_pident_masked, best_hit_masked, sequence_dark | 1, 3 |
| `resources/queries/truth_labels.tsv` | accession, ec, pfam, go_terms, go_evidence. Known set only | 1 |
| `resources/queries/models/*.cif` | one AlphaFold model per query | 1 |
| `resources/reference/proteome.fasta` | Swiss-Prot, bare accession headers | 1 |
| `resources/reference/labels.tsv` | same columns as the query labels | 1 |
| `results/clusters.tsv` | accession, cluster_id | 2 |
| `results/reference.dmnd` | DIAMOND database of the reference | 3 |
| `results/dark_screen.m8` | qseqid, sseqid, pident, length, evalue, bitscore | 3 |
| `reports/metrics/manifest.tsv` | file, md5. The freeze | 3 |
| `results/foldseek_hits.m8` | query, target, evalue, bits, alntmscore. Bare accessions, unmasked | 4 |
| `results/seq_hits.m8` | query, target, evalue, bits, method (diamond or phmmer). Unmasked | 4 |

Accession is the join key everywhere. No renaming, no stripping isoform suffixes. Both
label files go through `workflow/scripts/schema.py`, add columns there.

## Who does what

Role 1, Tyler. Steps 1 to 3. Done.
Role 2. Step 4. Open, claim it in Discord.
Role 3. Steps 5 and 6.
Role 4. Step 7, plus the demo and the writeup.

### Step 4

In: `queries.fasta`, `queries/models/*.cif`, `reference/proteome.fasta`,
`results/reference.dmnd` (already built, reuse it).

Out: `results/foldseek_hits.m8` (query, target, evalue, bits, alntmscore) and
`results/seq_hits.m8` (query, target, evalue, bits, method).

Reference structures are not in `resources/`. Pull the prebuilt Foldseek database:

```bash
foldseek databases Alphafold/Swiss-Prot resources/foldseek_db tmp
```

- TM-score is not in Foldseek's default output. Use `--alignment-type 1` or add
  `alntmscore` to `--format-output`.
- `-k` must clear 1,663, the largest cluster. Step 3 used largest plus 500.
- Do not mask. Step 5 owns that. Hand over every hit.
- Targets must be bare accessions. The Foldseek database may use `AF-P00698-F1`.
- No AlphaFold model means ProstT5 mode, not ESMFold. All 24 queries have one.
- DIAMOND settings are in `config.yaml` under `search.diamond`. Match step 3.

### Steps 5 and 6

Mask by `cluster_id` from `results/clusters.tsv`. Query plus everything in its cluster
comes out. Same mask on both hit lists. Keep a `mask_reason` column.

A DUF hit is not a recovered annotation. Six of the dark twelve hit families with no
function attached. Names in `reports/metrics/pfam_names.tsv`.

### Step 7

`scoreable` is yes for known, no for dark. Only scoreable rows go in `metrics.csv`.
`structure_class` is folded or disordered, split at pLDDT 70. Report split on it.

Open decision: Q9NWQ9, P64581, P76498 and Q8GW20 are dark but have experimental GO
terms, so they are partly scoreable. Decide before writing the evaluation.

## Working on it

- One branch per person. Someone else reviews before it merges to main.
- Parameters go in `config/config.yaml`, not in a rule or a script.
- Say so before you change an interface, not after.
- One off scripts stay out of the repo. Write the method in `docs/notes.md`.
