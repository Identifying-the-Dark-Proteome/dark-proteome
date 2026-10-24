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
| 4 | Structures and search. Foldseek, DIAMOND, phmmer. | 2 | `04_search.smk` | done |
| 5 | Mask self hits and close homologs. | 3 | `05_mask.smk` | done |
| 6 | Transfer GO, EC and Pfam with a confidence score. | 3 | `06_transfer.smk` | done |
| 7 | Evaluate. Uplift over the baseline, calibration. | 4 | `07_evaluate.smk` | done |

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
python workflow/scripts/select_benchmark.py --config config/config.yaml   # once only, list is committed
python workflow/scripts/fetch_queries.py --config config/config.yaml      # a few minutes with the bench set
python workflow/scripts/fetch_reference.py --config config/config.yaml    # 8 min, 350 MB
python workflow/scripts/cluster_reference.py --config config/config.yaml  # 5 min
python workflow/scripts/build_queries.py --config config/config.yaml      # 5 min
python workflow/scripts/make_tables.py
python workflow/scripts/plot_query_sets.py
python workflow/scripts/search.py --config config/config.yaml             # needs the Foldseek database, about 1 min, see step 4
python workflow/scripts/apply_mask.py --config config/config.yaml
python workflow/scripts/transfer.py --config config/config.yaml
```

Or through snakemake, which does the same thing:

```bash
snakemake --use-conda --cores 4
```

Steps 1 to 6 run through snakemake. Step 7 is still a stub, so `snakemake` on its own
reports missing input for `metrics.csv`. To run up to step 6:

```bash
snakemake --use-conda --cores 4 results/predictions.parquet
```

Flags. `fetch_reference.py --taxon 83333` restricts to *E. coli* for a fast test.
`--normalize-only` rewrites FASTA headers without re-downloading.
`cluster_reference.py --convert-only` converts an existing MMseqs2 output. `build_queries.py --screen-only`
reuses an existing screen. `search.py --reuse` reprocesses raw output without searching
again, `--foldseek-only` and `--seq-only` run one side. Everything caches, rerunning is cheap.

`fetch_reference.py` times out on the full Swiss-Prot download. Until that is fixed, pull
`uniprot_sprot.fasta.gz` from the UniProt FTP into `resources/reference/` and run
`fetch_reference.py --normalize-only`. Details in `docs/notes.md`.

The clusters are frozen. MMseqs2 does not give the same clusters twice on Swiss-Prot,
two runs differed in about 6% of clusters and trypsin's went from 322 members to 202. So
step 2 copies the committed `resources/frozen/clusters.tsv.gz` and never reclusters on its
own. `cluster_reference.py --recluster` runs MMseqs2 and reports how far it drifted from the
freeze, add `--freeze` to replace it. Step 3 checks its md5s against the committed
`reports/metrics/freeze.tsv` and fails if they differ. `build_queries.py --refreeze` accepts
a deliberate change. Either one, commit the file and tell the group.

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
| `resources/frozen/clusters.tsv.gz` | accession, cluster_id. Committed, the frozen clusters | 2 |
| `reports/metrics/manifest.tsv` | file, md5. This run | 3 |
| `reports/metrics/freeze.tsv` | file, md5. Committed, the freeze | 3 |
| `results/foldseek_hits.m8` | query, target, evalue, bits, alntmscore. Canonical models only, bare accessions, real E values, unmasked | 4 |
| `results/seq_hits.m8` | query, target, evalue, bits, method (diamond or phmmer). Unmasked | 4 |
| `results/hits_masked.parquet` | query, target, evalue, bits, alntmscore, method. Both hit lists after masking. alntmscore is 0 for sequence hits | 5 |
| `results/predictions.parquet` | query, prediction, type (ec, pfam or go_terms), score, method | 6 |

Accession is the join key everywhere. No renaming, no stripping isoform suffixes. Both
label files go through `workflow/scripts/schema.py`, add columns there.

## Who does what

Role 1, Tyler. Steps 1 to 3. Done.
Role 2, Matt. Step 4. Done, merged in PR #1.
Role 3, Crystal. Steps 5 and 6. Done, merged in PR #2.
Role 4. Step 7, plus the demo and the writeup. Open, this is next.

### Step 4 (done)

Corrected run 2026-10-06 on Swiss-Prot 2026_03. After the step 5 mask, all 12 known
controls keep a structural hit and 1 of the 8 sequence dark queries does, Q65196. The
first run's 6 of 8 counted hits before masking. Full write up in `docs/notes.md`.

HMMER is phmmer against the reference proteome, not hmmscan against Pfam, so its targets
are reference proteins that step 5 can mask and step 6 can transfer from.

In: `queries.tsv`, `queries.fasta`, `queries/models/*.cif`, `reference/proteome.fasta`,
`results/reference.dmnd` (already built, reuse it), `results/clusters.tsv`.

Out: `results/foldseek_hits.m8` (query, target, evalue, bits, alntmscore) and
`results/seq_hits.m8` (query, target, evalue, bits, method).

Reference structures are not in `resources/`. Pull the prebuilt Foldseek database, 2.4 GB:

```bash
foldseek databases Alphafold/Swiss-Prot resources/foldseek_db tmp
```

- Foldseek runs 3Di+AA, `alignment_type: 2`, so `evalue` is a real E value. TM-score
  comes from `alntmscore`. Not `--alignment-type 1`, TM-align mode writes TM-score into
  the evalue column.
- One E value cut for all three tools, 0.001.
- Foldseek `max_seqs` is 20,000, a prefilter cap per query. At 2,169 EGFR filled it and
  lost ERBB3 and ERBB4. DIAMOND `-k` is the largest cluster plus 500, same rule as step 3,
  2,169 on the current clusters.
- Targets are canonical models of reference proteins, as bare accessions. Isoform models
  like `AF-P00698-2-F1` and accessions missing from `clusters.tsv` are dropped, not
  stripped.
- A query in the database with no Foldseek rows at all is searched again with repeat
  masking off. P64581, one long helix, needs it.
- Do not mask. Step 5 owns that. Hand over every hit on a reference protein.
- No AlphaFold model means ProstT5 mode, not ESMFold. All 24 queries have one.
- DIAMOND settings are in `config.yaml` under `search.diamond`. Match step 3.

The hit files are not in git. Rerun step 4, about a minute once the database is
down. Run it alone: without `--allowed-rules` snakemake redoes steps 2 and 3 first, see
`docs/notes.md`.

```bash
snakemake results/foldseek_hits.m8 results/seq_hits.m8 --cores 4 --allowed-rules search
```

For steps 5 and 6:

- `evalue` is a real E value in both files, lower is better. `bits` does not compare
  across tools, rank within a method.
- `alntmscore` reads slightly above 1 on near identical alignments, max 1.01, an off by
  one in Foldseek's normalisation. Clip at 1 before it feeds a score.
- 4.5% of the reference has no AlphaFold model, so structure cannot reach it. Sequence can.

### Steps 5 and 6 (done)

Mask by `cluster_id` from `results/clusters.tsv`. Query plus everything in its cluster
comes out. Same mask on both hit lists. Keep a `mask_reason` column.

`apply_mask.py` writes `results/hits_masked.parquet`, both hit lists
together. `transfer.py` takes the top `transfer.top_hits` surviving hits per query and
method (Foldseek ranked by TM score, DIAMOND and phmmer by e value). A label's score is the
summed TM score or bit score of the top hits carrying it, divided by the total for those
hits. So 1.0 means every top hit agrees.

A DUF hit is not a recovered annotation. Six of the dark twelve hit families with no
function attached. Names in `reports/metrics/pfam_names.tsv`.

### Step 7 (done, Role 4, extended for the bench set)

In: `results/predictions.parquet` (query, prediction, type, score, method),
`resources/queries/queries.tsv` (set, split, scoreable, structure_class, sequence_dark),
`resources/queries/truth_labels.tsv` (ec, pfam, go_terms for the known set).
The input paths in the comments of `07_evaluate.smk` are out of date, use these.

Out: `reports/metrics/metrics.csv`, `reports/figures/uplift.png`,
`reports/figures/calibration.png`.

To get the inputs, run everything in Running it above. Steps 1 to 3 take about 20
minutes, step 4 needs the Foldseek database download first.

- The headline number is uplift of Foldseek over the sequence baseline (DIAMOND and
  phmmer), not raw accuracy.
- Compare a prediction to the truth label by `type`. EC, Pfam and GO are scored separately.
- Calibration: does a higher `score` mean a prediction is more often right? Bin the
  scores and plot fraction correct per bin.
- Tune any threshold on the `dev` split only, report on `test`.
- Run the shuffled label control. Transfer from random reference proteins and the
  metrics should collapse. If they do not, something upstream is leaking.
- A query missing from `predictions.parquet` got no surviving hit. Count it as no
  prediction, not as wrong.

`scoreable` is yes for known and bench, no for dark. Only scoreable rows go in `metrics.csv`.
`structure_class` is folded or disordered, split at pLDDT 70. Report split on it.

Open decision: Q9NWQ9, P64581, P76498 and Q8GW20 are dark but have experimental GO
terms, so they are partly scoreable. Decide before writing the evaluation.

### The benchmark (bench set)

Off by default, `benchmark.enabled: false`. A normal run tests the 12 known and 12 dark
proteins only, with the same settings the benchmark tuned. Calibration uses the curves
fitted on the benchmark, `reports/metrics/calibration_curves.tsv`. The full benchmark
results are kept in `reports/benchmark_2026-10-24/`. Set `enabled: true` and rerun from
`fetch_queries` to reproduce them, `build_queries.py --refreeze` included.


The 12 known controls are too few to say anything, and the dark set has no truth
labels, so neither can carry the headline. The bench set is the benchmark the brief
asks for: 200 Swiss-Prot proteins with experimental GO and an AlphaFold model at pLDDT
70 or above, one per frozen cluster, half from singleton clusters. Selected once by
`select_benchmark.py`, committed as `config/benchmark.tsv`, rule in `config.yaml`.

The random 200 gave only 28 sequence dark proteins. `select_benchmark.py --enrich` adds
100 more, screened with the same masked DIAMOND search as step 3 and checked the same way,
marked `dark_enriched` in `config/benchmark.tsv`. They count only in the sequence dark
subset. The all and sequence found numbers come from the random 200.

Step 7 calls a scored protein sequence dark when masked DIAMOND and phmmer both return
nothing. The headline is in `reports/metrics/uplift.csv`: Foldseek F1 minus the best
sequence method's F1 on bench test proteins that are sequence dark, with a 95%
bootstrap interval. GO is scored against experimental terms only (`evaluate.go_truth`),
since electronic GO is often itself assigned by sequence similarity.

`fmax.csv` and `fmax_uplift.csv` score the same predictions the CAFA way. A score
threshold is swept and the best F kept for each method, and `ec_tree` and `go_tree` give
credit for a correct parent term. `go_tree` needs `go-basic.obo`, which the `fetch_go`
rule downloads.

Step 6 settings were tuned on dev with `tune_transfer.py`, results in
`reports/metrics/tuning.csv`. Neither the number of top hits nor a TM-score cut changed
dev Fmax by more than 0.005, so they stay at the original values. Foldseek labels use
`share_q`, which scales the agreement score by the best hit's TM-score: same dev Fmax,
better calibrated. The sequence baseline keeps its best setting, `share`.

Step 6b, `calibrate.py`, turns each transfer score into the chance the label is right,
fitted on dev with isotonic regression per method and label type. On test it cuts
calibration error from about 0.2 to under 0.04 for every method. Step 7 scores the
calibrated file and adds `combined`: every label any method gave, at the highest
calibrated chance. That is the answer an app would give.

`uplift.png` is the headline figure. `dark_coverage.png` is the old coverage figure for
the uncharacterised dark set, coverage only, no accuracy.

## Working on it

- One branch per person. Someone else reviews before it merges to main.
- Parameters go in `config/config.yaml`, not in a rule or a script.
- Say so before you change an interface, not after.
- One off scripts stay out of the repo. Write the method in `docs/notes.md`.
