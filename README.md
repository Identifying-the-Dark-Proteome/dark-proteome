![Dark Proteome](docs/banner.svg)

# Identifying the Dark Proteome

BIOT 670i Capstone in Bioinformatics, Fall 2026. Dr. Wolfgang Rumpf.
Tyler Maire, Matt Kubit, Crystal Canales, Roxana Mobini.

Predict protein function from structural similarity instead of sequence similarity.
DIAMOND and HMMER are the baseline. Does structure recover function that sequence
search misses, and how far can its confidence be trusted?

## Results

300 protein benchmark, test split, Fmax with 95% bootstrap intervals. Full results in
`reports/benchmark_2026-10-24/`.

On sequence dark proteins, where masked DIAMOND and phmmer find nothing, structure is the
only answer:

| Label | Proteins | Structure Fmax |
|---|---|---|
| GO, parent terms count | 73 | 0.30 (0.23 to 0.37) |
| EC, parent levels count | 15 | 0.36 (0.17 to 0.56) |
| Pfam | 60 | 0.18 (0.10 to 0.30) |

- 58 of the 73 get a structural answer at all.
- Where sequence works, it beats structure by 0.07 to 0.14. The combined answer ties the
  best sequence method there and keeps the structural gain on dark proteins.
- Calibration cuts the error on test about tenfold, 0.20 raw to 0.02 for Foldseek and
  similar for DIAMOND and phmmer. A calibrated 0.7 is right about 70% of the time.
- Shuffled labels score 0.03 or below. Nothing leaks.
- Blind run on the 12 known proteins, names, accessions and organisms stripped: Pfam right
  12 of 12, EC right to all four levels 5 of 7, a right GO term in the top five for 11 of
  12. `reports/predictions/blind_known.md`.

Limits: only 73 dark test proteins, so the intervals are wide. GO truth is experimental
terms only, so GO numbers are a floor. Test was looked at once before the final Foldseek
E value cut was picked on dev. On the 8 known test proteins alone calibrated scores look
worse than raw, they are famous, richly annotated proteins, so use the benchmark numbers.

## Steps

| # | Step | Rule |
|---|---|---|
| 1 | Get the query sets and the Swiss-Prot reference | `01_data.smk` |
| 2 | Cluster the reference, frozen | `02_cluster.smk` |
| 3 | Build the query set, dark flag, dev and test split | `03_queries.smk` |
| 4 | Search with Foldseek, DIAMOND and phmmer | `04_search.smk` |
| 5 | Mask self hits and close homologs | `05_mask.smk` |
| 6 | Transfer GO, EC and Pfam with a score | `06_transfer.smk` |
| 6b | Calibrate the score into a chance of being right | `06_transfer.smk` |
| 7 | Evaluate: Fmax, uplift, calibration, shuffled control | `07_evaluate.smk` |
| 8 | Prediction report and blind run | `08_report.smk` |

## Setup

Needs Linux. The search tools have no Windows build, so on Windows use WSL:
`wsl --install` in an admin PowerShell, then set your git name and email inside it.

```bash
conda env create -f workflow/envs/environment.yaml
conda activate dark-proteome
foldseek databases Alphafold/Swiss-Prot resources/foldseek_db tmp
```

The last line pulls the AlphaFold Swiss-Prot database once, 2.4 GB. Exact versions are
pinned in `workflow/envs/lock.yaml`. Under `/mnt` in WSL everything runs about 40% slower,
so move `resources/` to the Linux side if Foldseek crawls.

## Running it

```bash
snakemake --use-conda --cores 4
python workflow/scripts/blind_run.py --config config/config.yaml --set known
python workflow/scripts/blind_run.py --config config/config.yaml --set dark
```

Snakemake runs steps 1 to 8 on the 12 known and 12 dark proteins. The blind runs search
again on stripped inputs, so they sit outside Snakemake.
`python workflow/scripts/status.py` shows where the pipeline stands.

<details>
<summary>Steps by hand, and flags</summary>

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

- `fetch_reference.py` times out on the full Swiss-Prot download. Put
  `uniprot_sprot.fasta.gz` from the UniProt FTP in `resources/reference/` and run it with
  `--normalize-only`. Details in `docs/notes.md`.
- `fetch_reference.py --taxon 83333` restricts to *E. coli* for a fast test.
- `cluster_reference.py --recluster` reclusters and reports the drift, `--freeze` keeps it.
- `build_queries.py --refreeze` accepts a deliberate change to the freeze.
- `search.py --reuse` reprocesses raw output. `--foldseek-only` and `--seq-only` run one
  side.

</details>

### The freeze

MMseqs2 gives different clusters from run to run, about 6% differ on Swiss-Prot. Step 2
copies the committed `resources/frozen/clusters.tsv.gz`, and step 3 stops if the md5s
differ from `reports/metrics/freeze.tsv`. Change either on purpose, commit it, tell the
group.

### The benchmark

Off by default, `benchmark.enabled: false` in `config/config.yaml`. A normal run uses the
settings and calibration curves the benchmark produced. To reproduce it, about an hour
more:

```bash
# set benchmark.enabled: true in config/config.yaml
snakemake --cores 4 --forcerun fetch_queries --until cluster_reference
python workflow/scripts/build_queries.py --config config/config.yaml --refreeze
snakemake --cores 4
```

It is 200 random Swiss-Prot proteins, one per cluster, each with experimental GO and an
AlphaFold model at pLDDT 70 or above, plus 100 screened to be sequence dark, which count
only in the dark subset. The list is `config/benchmark.tsv`, made by
`select_benchmark.py`.

## Method

### Masking, steps 3 and 5

A query and its whole frozen cluster, MMseqs2 at 30% identity and 80% coverage, come out
of all three hit lists. Sequence dark means nothing survives from DIAMOND and phmmer.

### Search, step 4

Foldseek 3Di+AA against AlphaFold Swiss-Prot, DIAMOND `--very-sensitive` and phmmer
against Swiss-Prot. Foldseek and DIAMOND keep up to 20,000 hits so big families are not
cut short. 4.5% of the reference has no AlphaFold model, so structure cannot reach it.

### Transfer, step 6

The top surviving hits vote on each label. Settings tuned on dev with `tune_transfer.py`:

| | Foldseek | DIAMOND, phmmer |
|---|---|---|
| E value cut | 0.1 | 0.001 |
| Top hits | 5 | 10 |
| Score | `share_q` | `share` |

`share` is the summed bit or TM score of the hits carrying a label over the total.
`share_q` multiplies it by the best hit's TM score, so a lone weak hit scores low.

### Calibration, step 6b

Isotonic regression per method and label type maps each score to the chance the label is
right, fitted on the benchmark dev split and saved in
`reports/metrics/calibration_curves.tsv`. The combined answer takes each label at its
highest calibrated chance across the three methods.

### Evaluation, step 7

Truth is UniProt EC and Pfam and experimentally supported GO. Fmax, the CAFA score, with
credit for a correct parent term. The headline is the uplift on sequence dark proteins
with a paired bootstrap, checked against a shuffled label control.

### Report and blind run, step 8

`report.py` writes the predicted name and top labels per query, with the truth joined
after. `blind_run.py` strips names, accessions and organisms from every input, checks
nothing leaked, searches again, and writes the calls before the key is opened.

<details>
<summary>Method details</summary>

- Foldseek runs 3Di+AA, `alignment_type: 2`, so `evalue` is a real E value, and searches
  wide at E 10. The cut used is set in step 6. TM score comes from `alntmscore`, clipped at
  1 because it reads slightly above on near identical alignments.
- phmmer, not hmmscan against Pfam, so its targets are reference proteins step 5 can mask.
- The 20,000 hit cap matters. At 2,169 EGFR filled it and lost ERBB3 and ERBB4.
- Targets are canonical models with bare accessions, isoform models are dropped. A query
  with no Foldseek rows is retried with repeat masking off, P64581, one long helix, needs it.
- Foldseek ranks hits by TM score, sequence by E value. Raising the Foldseek cut from E
  0.001 to 0.1 took dev sequence dark coverage from 48% to 72% with no loss in Fmax. E 10
  lost Pfam.
- Tuning used Fmax weighted by proteins per label type. An unweighted mean let EC, 6 dev
  proteins, outvote GO and Pfam. The grid is in `reports/metrics/tuning.csv`.
- Calibration keeps the order within a method, so Fmax barely moves. With the benchmark
  off there are 4 dev proteins, so the saved curves are used.
- Electronic GO is left out of the truth because it is often itself assigned by sequence
  similarity. GO parents come from `go-basic.obo`, release logged. `f1_at_dev_tau` applies
  the dev threshold to test.
- `blind_run.py` seals the set as B01 to B12 with the key in `results/blind/<set>/key.tsv`,
  writes models as bare PDB atom records, and stops if any input still holds an accession
  or name. The cluster mask is the only step before grading that reads the key. Every
  label is then compared with the unblinded run.

</details>

## Layout

```
config/config.yaml             every parameter, nothing hard coded in a rule
config/benchmark.tsv           the benchmark list
app/app.py                     the Streamlit page
.streamlit/config.toml         Streamlit settings, hides the Deploy button
workflow/
  Snakefile                    wires the steps together
  rules/                       one .smk per step
  scripts/                     python called by the rules
  envs/                        environment.yaml and lock.yaml
resources/                     downloaded data, not in git
resources/frozen/              the frozen clusters, committed
results/                       intermediates, not in git
reports/metrics/               tables, committed
reports/figures/               figures, committed
reports/predictions/           prediction report and blind runs, committed
reports/benchmark_2026-10-24/  the full benchmark results and the config behind them
docs/notes.md                  what the query sets are and what we found
```

## File contract

Do not change a schema without telling everyone. Accession is the join key everywhere, no
renaming, no stripping isoform suffixes. Both label files go through
`workflow/scripts/schema.py`, add columns there.

<details>
<summary>Every file, its columns and the step that writes it</summary>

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

</details>

## Who does what

- Role 1, Tyler. Steps 1 to 3, the freeze, the benchmark, scoring, calibration, report,
  blind run and the app.
- Role 2, Matt. Step 4.
- Role 3, Crystal. Steps 5 and 6.
- Role 4, Roxana. Step 7, the shuffled control and the writeup.

Open: Q9NWQ9, P64581, P76498 and Q8GW20 are in the dark set but have experimental GO
terms, so they are partly scoreable. Not scored yet.

## Working on it

- One branch per person. Someone else reviews before it merges to main.
- Parameters go in `config/config.yaml`, not in a rule or a script.
- Say so before you change an interface, not after.
- One off scripts stay out of the repo. Write the method in `docs/notes.md`.

## App

A web page over the pipeline. Enter a UniProt accession or a protein sequence and get the
predicted identity and function, each label with its calibrated chance.
`workflow/scripts/predict_one.py` runs steps 4 to 8 on one protein with the pipeline's own
code, and `app/app.py` is the page on top of it.

**Local only, do not deploy it.** The app needs the Foldseek and DIAMOND databases and the
Swiss-Prot files, about 3 GB kept out of git, plus Foldseek, DIAMOND and phmmer, so
Streamlit Community Cloud cannot run it. `.streamlit/config.toml` hides Streamlit's Deploy
button, as long as the app is started from the repo root.

### Running the app

1. Once, in the conda env. A fresh env from `lock.yaml` already has both.

   ```bash
   conda install -c conda-forge --freeze-installed streamlit=1.59.1 starlette=1.7.0
   ```

2. Start it from the repo root, then open http://localhost:8501.

   ```bash
   streamlit run app/app.py
   ```

3. Enter an accession or paste a sequence, plain or FASTA, and press Predict. About a
   minute a query. Ctrl+C in the terminal stops the app.

The same prediction from the command line, `--fasta` for a file, `--no-mask` for a full
search:

```bash
python workflow/scripts/predict_one.py --accession P00698
```

### What you get

- The predicted name from the closest surviving hit, and the top EC, Pfam and GO terms
  with their chance.
- What Foldseek, DIAMOND and phmmer each said, the hits behind it, and the AlphaFold model
  coloured by pLDDT.
- Test mode, on by default, hides the protein's own entry and cluster the way the
  benchmark did, so a known protein is predicted blind and then checked against UniProt.
- A sequence is matched to UniProt to get its model. With no match it is searched by
  sequence only.
- Each query is saved in `results/app/`. On P00698 the app's hits and labels match the
  main run exactly.

### Versions

Streamlit 1.59.1 is the newest that fits the pinned pyarrow 25.0.0, and it needs Starlette
1.7.0, since newer Starlette drops page requests. pyarrow 25.0.0 also crashes Streamlit on
a rerun, apache/arrow #50471, so `app.py` switches Arrow to the system allocator. The page
warns if it finds a bad version pair.
