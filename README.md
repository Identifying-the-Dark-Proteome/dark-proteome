![Dark Proteome](docs/banner.svg)

# Identifying the Dark Proteome

BIOT 670i Capstone in Bioinformatics, Fall 2026. Dr. Wolfgang Rumpf.
Tyler Maire, Matt Kubit, Crystal Canales, Roxana Mobini.

Predict protein function from structural similarity instead of sequence similarity.
DIAMOND and HMMER are the baseline. Does structure recover function that sequence
search misses, and how far can its confidence be trusted?

## Results

From the 300 protein benchmark, `reports/benchmark_2026-10-24/`. Test split only, 95%
bootstrap intervals, Fmax.

Sequence dark test proteins, where masked DIAMOND and phmmer find nothing. Sequence scores
0 here, so these are the uplift.

| Label | Proteins | Structure Fmax |
|---|---|---|
| GO, parent terms count | 73 | 0.30 (0.23 to 0.37) |
| EC, parent levels count | 15 | 0.36 (0.17 to 0.56) |
| Pfam | 60 | 0.18 (0.10 to 0.30) |

- 58 of the 73 get a structural answer at all. 15 get none.
- Where sequence works, sequence is better. Structure alone trails by 0.07 to 0.14.
- The combined answer, every method's labels at the best calibrated chance, ties the best
  sequence method on ordinary proteins and keeps the structural gain on dark ones.
- Calibration error on test, raw score to calibrated: Foldseek 0.20 to 0.02, DIAMOND
  0.21 to 0.02, phmmer 0.22 to 0.03. A calibrated 0.7 is right about 70% of the time.
- Shuffled label control: every F1 0.03 or below. Nothing leaks.

Blind run on the 12 known controls, `reports/predictions/blind_known.md`. Names,
accessions and organisms stripped from every input, calls written before the key was
opened.

- Pfam right 12 of 12. EC right to all four levels 5 of 7. 11 of 12 have a right GO term
  in their top five.
- Labels identical to the unblinded run, 1,478 of 1,478, scores identical.

Limits.

- 73 dark test proteins, so the intervals are wide.
- Test was looked at once before the final Foldseek E value cut was chosen. The setting
  was still picked on dev.
- GO truth is experimental terms only and incomplete, so GO numbers are a floor.
- On the 8 known test proteins alone the calibrated scores look worse than raw. They are
  famous, richly annotated proteins, not a calibration sample. Use the benchmark numbers.

## Steps

| # | Step | Role | Rule file | Status |
|---|------|------|-----------|--------|
| 1 | Get the data. Query sets and the reference. | 1 | `01_data.smk` | done |
| 2 | Cluster the reference. Frozen. | 1 | `02_cluster.smk` | done |
| 3 | Build the query set, dark flag, dev/test split, freeze. | 1 | `03_queries.smk` | done |
| 4 | Search. Foldseek, DIAMOND, phmmer. | 2 | `04_search.smk` | done |
| 5 | Mask self hits and close homologs. | 3 | `05_mask.smk` | done |
| 6 | Transfer GO, EC and Pfam with a score. | 3 | `06_transfer.smk` | done |
| 6b | Calibrate the score into a chance of being right. | 3 | `06_transfer.smk` | done |
| 7 | Evaluate. Fmax, uplift, calibration, shuffled control. | 4 | `07_evaluate.smk` | done |
| 8 | Prediction report, and the blind run. | 4 | `08_report.smk` | done |

## Setup

Needs Linux. MMseqs2, Foldseek, DIAMOND and HMMER have no Windows build.

On Windows, `wsl --install` in admin PowerShell. Your drives mount under `/mnt`, so
`cd` to wherever you cloned this. Set your git name and email inside WSL, it does not
inherit them. On Mac and Linux nothing extra is needed.

Miniconda if you do not have it: https://docs.conda.io/en/latest/miniconda.html

```bash
conda env create -f workflow/envs/environment.yaml
conda activate dark-proteome
which mmseqs foldseek diamond phmmer
```

All four must resolve inside the environment. Versions pinned in
`workflow/envs/lock.yaml`.

Reference structures are not in `resources/`. Pull the prebuilt Foldseek database once,
2.4 GB:

```bash
foldseek databases Alphafold/Swiss-Prot resources/foldseek_db tmp
```

Working under `/mnt` is about 40% slower than the Linux filesystem. If Foldseek crawls,
move `resources/` across.

## Running it

```bash
snakemake --use-conda --cores 4
```

Runs steps 1 to 8 on the 12 known and 12 dark proteins. Then the blind run, not a rule
because it searches again on stripped inputs:

```bash
python workflow/scripts/blind_run.py --config config/config.yaml --set known
python workflow/scripts/blind_run.py --config config/config.yaml --set dark
```

By hand, in order:

```bash
python workflow/scripts/fetch_queries.py --config config/config.yaml
python workflow/scripts/fetch_reference.py --config config/config.yaml
python workflow/scripts/cluster_reference.py --config config/config.yaml
python workflow/scripts/build_queries.py --config config/config.yaml
python workflow/scripts/search.py --config config/config.yaml
python workflow/scripts/apply_mask.py --config config/config.yaml
python workflow/scripts/transfer.py --config config/config.yaml
python workflow/scripts/calibrate.py --config config/config.yaml
python workflow/scripts/go_tree.py --config config/config.yaml
python workflow/scripts/evaluate.py --config config/config.yaml
python workflow/scripts/plot_evaluation.py --config config/config.yaml
python workflow/scripts/report.py --config config/config.yaml
```

`fetch_reference.py` times out on the full Swiss-Prot download. Pull
`uniprot_sprot.fasta.gz` from the UniProt FTP into `resources/reference/` and run
`fetch_reference.py --normalize-only`. Details in `docs/notes.md`.

Flags.

- `fetch_reference.py --taxon 83333` restricts to *E. coli* for a fast test.
- `cluster_reference.py --recluster` runs MMseqs2 and reports the drift from the freeze,
  `--freeze` keeps it.
- `build_queries.py --refreeze` accepts a deliberate change to the freeze.
- `search.py --reuse` reprocesses raw output, `--foldseek-only` and `--seq-only` run one
  side.
- `python workflow/scripts/status.py` prints where the pipeline stands.

### The freeze

MMseqs2 does not give the same clusters twice on Swiss-Prot. Two runs differed in about 6%
of clusters, trypsin's went from 322 members to 202. Step 2 copies the committed
`resources/frozen/clusters.tsv.gz` and never reclusters on its own. Step 3 checks its md5s
against `reports/metrics/freeze.tsv` and fails if they differ. Change either one on
purpose, commit it, tell the group.

### The benchmark

Off by default, `benchmark.enabled: false` in `config/config.yaml`. A normal run is the 24
queries only, with the settings the benchmark tuned and the calibration it fitted,
`reports/metrics/calibration_curves.tsv`.

To reproduce the benchmark, about an hour more:

```bash
# set benchmark.enabled: true in config/config.yaml
snakemake --cores 4 --forcerun fetch_queries --until cluster_reference
python workflow/scripts/build_queries.py --config config/config.yaml --refreeze
snakemake --cores 4
```

What it is.

- 200 Swiss-Prot proteins drawn at random, one per frozen cluster, each with experimental
  GO and an AlphaFold model at pLDDT 70 or above. `select_benchmark.py`, list committed
  as `config/benchmark.tsv`.
- The random 200 gave 28 sequence dark proteins, too few. `select_benchmark.py --enrich`
  added 100 screened to be dark with the step 3 DIAMOND screen, marked `dark_enriched`.
  They count only in the sequence dark subset.
- Requiring experimental GO pulls the sample toward well studied proteins, which are
  less often dark. 26% of screened singletons were dark, 7% of the bench singletons.

## Method

### Masking, steps 3 and 5

A query and every protein in its frozen cluster come out of the reference, MMseqs2 at 30%
identity and 80% coverage. Same mask on all three hit lists. Sequence dark means nothing
survives from masked DIAMOND and phmmer.

### Search, step 4

- Foldseek 3Di+AA, `alignment_type: 2`, so `evalue` is a real E value. TM score comes
  from `alntmscore`. Searched wide at E 10, the cut used is set in step 6.
- DIAMOND `--very-sensitive` and phmmer against the reference, E 0.001. phmmer, not
  hmmscan against Pfam, so its targets are reference proteins step 5 can mask.
- Foldseek `max_seqs` and DIAMOND `-k` are 20,000. At 2,169 EGFR filled the cap and lost
  ERBB3 and ERBB4.
- Targets are canonical models, bare accessions. Isoform models are dropped.
- A query with no Foldseek rows is retried with repeat masking off. P64581, one long
  helix, needs it.
- `alntmscore` reads slightly above 1 on near identical alignments. Clipped at 1.
- 4.5% of the reference has no AlphaFold model, so structure cannot reach it.

### Transfer, step 6

Top surviving hits per query and method vote on each label. Foldseek ranked by TM score,
sequence by E value. Settings in `config.yaml` under `transfer`, tuned on dev with
`tune_transfer.py`, grid in `reports/metrics/tuning.csv`.

| | Foldseek | DIAMOND, phmmer |
|---|---|---|
| E value cut | 0.1 | 0.001 |
| Top hits | 5 | 10 |
| Score | `share_q` | `share` |

- `share` is the summed bit or TM score of the top hits carrying a label over the total.
  1.0 means every top hit agrees.
- `share_q` is `share` times the best hit's TM score, so a lone weak hit scores low.
- Foldseek E 0.001 to 0.1 took dev sequence dark coverage from 48% to 72% with no loss in
  Fmax. E 10 lost Pfam.
- Tuned on Fmax weighted by proteins per label type. An unweighted mean let EC, 6 dev
  proteins, outvote GO and Pfam.

### Calibration, step 6b

`calibrate.py` maps each score to the chance the label is right, isotonic regression per
method and label type, fitted on dev. Order within a method is kept, so Fmax barely moves.
With the benchmark off there are 4 dev proteins, so the saved benchmark curves are used.

### Evaluation, step 7

- Truth: EC and Pfam from UniProt, GO experimental evidence only, `evaluate.go_truth`.
  Electronic GO is often itself assigned by sequence similarity.
- Fmax, the CAFA score. A threshold is swept over the score and the best F kept per
  method. `f1_at_dev_tau` applies the dev threshold to test.
- `ec_tree` and `go_tree` count a correct parent term. GO parents from `go-basic.obo`,
  release logged.
- Headline is uplift on sequence dark proteins, Foldseek or combined minus the best
  sequence method, paired bootstrap.
- `combined` is every label any method gave at its highest calibrated chance. What an app
  would return.
- Shuffled control: labels shuffled across the reference before transfer. Metrics must
  collapse.

### Report and blind run, step 8

`report.py` writes, per query, the predicted name from the best surviving hit, a sequence
hit if one survived, a structural one if not, then the top EC, Pfam and GO labels with
their calibrated chance and source method. The truth is joined after.

`blind_run.py`:

1. Seals the set as B01 to B12, key in `results/blind/<set>/key.tsv`.
2. Writes sequences with the id only and models as bare PDB atom records, then searches
   every input file for every accession and name. Stops on a hit.
3. Searches again on the stripped files.
4. Masks each query's cluster. The only step before grading that reads the key.
5. Transfers, calibrates and writes the calls before the key is opened again.
6. Grades, and compares every label with the unblinded run.

## Layout

```
config/config.yaml             every parameter, nothing hard coded in a rule
config/benchmark.tsv           the benchmark list
app/app.py                     the Streamlit page
workflow/
  Snakefile                    wires the steps together
  rules/                       one .smk per step
  scripts/                     python called by the rules
  envs/                        environment.yaml and lock.yaml
resources/                     downloaded data, not in git
resources/frozen/              the frozen clusters, committed
results/                       intermediates, not in git
results/app/                   one folder per app query, not in git
reports/metrics/               tables, committed
reports/figures/               figures, committed
reports/predictions/           prediction report and blind runs, committed
reports/benchmark_2026-10-24/  the full benchmark results and the config behind them
docs/notes.md                  what the query sets are and what we found
```

## File contract

Do not change a schema without telling everyone.

| File | Columns | Step |
|---|---|---|
| `resources/queries/queries.fasta` | accession is the record id | 1 |
| `resources/queries/labels.tsv` | accession, name, organism, tax_id, length, ec, pfam, go_terms, go_evidence | 1 |
| `resources/queries/queries.tsv` | accession, set (known, dark, bench), split, has_model, mean_plddt, n_go_experimental, structure_class, scoreable, cluster_id, cluster_size, n_hits_raw, n_hits_masked, best_evalue_masked, best_pident_masked, best_hit_masked, sequence_dark | 1, 3 |
| `resources/queries/truth_labels.tsv` | accession, ec, pfam, go_terms, go_evidence. Known and bench only | 1 |
| `resources/queries/models/*.cif` | one AlphaFold model per query | 1 |
| `resources/reference/proteome.fasta` | Swiss-Prot, bare accession headers | 1 |
| `resources/reference/labels.tsv` | same columns as the query labels | 1 |
| `resources/frozen/clusters.tsv.gz` | accession, cluster_id. Committed | 2 |
| `results/clusters.tsv` | accession, cluster_id | 2 |
| `results/reference.dmnd` | DIAMOND database of the reference | 3 |
| `results/dark_screen.m8` | qseqid, sseqid, pident, length, evalue, bitscore | 3 |
| `reports/metrics/manifest.tsv` | file, md5. This run | 3 |
| `reports/metrics/freeze.tsv` | file, md5. Committed | 3 |
| `results/foldseek_hits.m8` | query, target, evalue, bits, alntmscore. Unmasked | 4 |
| `results/seq_hits.m8` | query, target, evalue, bits, method. Unmasked | 4 |
| `results/hits_masked.parquet` | query, target, evalue, bits, alntmscore, method. alntmscore 0 for sequence | 5 |
| `results/predictions.parquet` | query, prediction, type (ec, pfam, go_terms), score, method | 6 |
| `results/predictions_calibrated.parquet` | the same, score is the calibrated chance, raw_score keeps step 6 | 6b |
| `reports/metrics/calibration_curves.tsv` | method, type, score, chance. Committed | 6b |
| `reports/metrics/fmax.csv`, `fmax_uplift.csv` | Fmax per set, split, subset, method, type, and the uplift | 7 |
| `reports/metrics/calibration.csv` | calibration error per method, raw and calibrated | 7 |
| `reports/predictions/report.tsv` | per query, the call, the truth, the verdicts | 8 |

Accession is the join key everywhere. No renaming, no stripping isoform suffixes. Both
label files go through `workflow/scripts/schema.py`, add columns there.

## Who does what

- Role 1, Tyler. Steps 1 to 3, the freeze, the benchmark, scoring, calibration, report and
  blind run.
- Role 2, Matt. Step 4.
- Role 3, Crystal. Steps 5 and 6.
- Role 4, Roxana. Step 7, the shuffled control, the demo and the writeup.

Open: Q9NWQ9, P64581, P76498 and Q8GW20 are in the dark set but have experimental GO
terms, so they are partly scoreable. Not scored yet.

## Working on it

- One branch per person. Someone else reviews before it merges to main.
- Parameters go in `config/config.yaml`, not in a rule or a script.
- Say so before you change an interface, not after.
- One off scripts stay out of the repo. Write the method in `docs/notes.md`.

## App

A web page over the pipeline. A UniProt accession or a protein sequence goes in, the
predicted identity and function come out, each label with its calibrated chance.
`workflow/scripts/predict_one.py` runs steps 4 to 8 on one protein with the pipeline's own
functions. `app/app.py` is the page on top of it.

### Running the app

1. Activate the conda env. A fresh env from `lock.yaml` has Streamlit already. An env made
   from an older `lock.yaml` needs it once:

   ```bash
   conda install -c conda-forge --freeze-installed streamlit=1.59.1 starlette=1.7.0
   ```

2. From the repo root:

   ```bash
   streamlit run app/app.py --server.headless true
   ```

3. Open http://localhost:8501. Enter a UniProt accession or paste a sequence, plain or
   FASTA, and press Predict. About a minute a query, mostly Foldseek and phmmer.
4. Ctrl+C in the terminal stops it.

`--server.headless true` skips Streamlit's first run email prompt and the attempt to open a
browser from WSL.

The same prediction without the page:

```bash
python workflow/scripts/predict_one.py --accession P00698
python workflow/scripts/predict_one.py --fasta my_protein.fasta
python workflow/scripts/predict_one.py --accession P00698 --no-mask
```

### What it does

- An accession fetches the UniProt entry and the AlphaFold model.
- A sequence is matched to Swiss-Prot by md5, then to the rest of UniProt through UniParc.
  A match gets that entry's model. No match is searched by sequence only.
- Foldseek, DIAMOND and phmmer with the step 4 settings. Transfer with the step 6
  settings, the saved calibration curves, the combined answer, the call from `report.py`.
- Test mode, on by default. Hides the protein's own entry and its cluster the way the
  benchmark did, so a known protein is predicted as if it were unknown, then checked
  against UniProt. `--no-mask` or the toggle turns it off. A protein not in Swiss-Prot
  has nothing to hide.
- Each query writes `results/app/<time>_<id>/`, with the hits, the predictions,
  `report.md` and `result.json`.

### What the page shows

- The predicted name, from the closest surviving hit, and the top EC, Pfam, molecular
  function and biological process with their chance.
- GO, Pfam and EC tables. The combined chance, what Foldseek, DIAMOND and phmmer each said
  alone, and for a protein in UniProt whether its entry has the label.
- The hits behind it, ranked the way step 6 ranks them.
- The AlphaFold model coloured by pLDDT, the best structural hit beside it, pLDDT along
  the sequence. The viewer loads 3Dmol.js from cdnjs, so it needs internet.
- The check against UniProt with the benchmark's rules, and the benchmark Fmax and
  calibration error in the sidebar to read a chance against.

### Versions

- Streamlit 1.59.1 is the newest that accepts the pinned pyarrow 25.0.0. Newer ones want
  a different pyarrow, and conda refuses to move it against the lock.
- Streamlit 1.59.1 drops page requests under Starlette 1.8 and newer, so Starlette stays
  at 1.7.0. The page warns when it sees a bad pair, with the command to fix it.
- pyarrow 25.0.0 segfaults on the page's second run, when a new thread allocates after the
  one that loaded it has exited, apache/arrow #50471. `app.py` switches Arrow to the
  system allocator, which avoids it.

### Notes

- The reference loads once per server, so the first query waits a little longer.
- On P00698 the app's DIAMOND and phmmer hits match the main run's, 152 and 151 targets
  with identical bit scores, and its labels and calibrated chances are identical.
- A sequence with no AlphaFold model gets no structure search. ProstT5 could predict one,
  but it has no TM score and no calibration curve.
