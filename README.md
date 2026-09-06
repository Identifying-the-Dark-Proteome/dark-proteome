# Identifying the Dark Proteome

A structural protein search tool.

BIOT 670i Capstone in Bioinformatics, Fall 2026. Dr. Wolfgang Rumpf.
Tyler Maire, Matt Kubit, Crystal Canales, Roxana Mobini.

Take a protein of unknown function, predict what it does by searching for proteins with
a similar structure instead of a similar sequence. DIAMOND and HMMER are the baseline.
The question is whether structure recovers function that sequence search misses.

## Steps

| # | Step | Role | Rule file | Status |
|---|------|------|-----------|--------|
| 1 | Get the data. Query sets and the reference. | 1 | `01_data.smk` | done |
| 2 | Cluster the reference with MMseqs2. | 1 | `02_cluster.smk` | done |
| 3 | Build the query set with truth labels and the sequence dark flag. | 1 | `03_queries.smk` | next |
| 4 | Retrieve structures and search. Foldseek, DIAMOND, HMMER. | 2 | `04_search.smk` | |
| 5 | Mask self hits and close homologs. | 3 | `05_mask.smk` | |
| 6 | Transfer GO, EC and Pfam with a confidence score. | 3 | `06_transfer.smk` | |
| 7 | Evaluate. Uplift over the baseline, calibration. | 4 | `07_evaluate.smk` | |

Data rule. A query protein cannot be in the database we search, and it cannot have been
in the training data of any tool we use to predict its structure.

## Setup

MMseqs2, Foldseek, DIAMOND and HMMER have no Windows build. On Windows use WSL2.

```powershell
wsl --install
```

`D:` is at `/mnt/d` inside WSL, so it is the same working copy. Edit in Windows, run in
Linux. Set your git name and email inside WSL too, it does not inherit them.

```bash
conda env create -f workflow/envs/environment.yaml
conda activate dark-proteome
which mmseqs foldseek diamond hmmscan
```

All four must resolve inside the environment. Versions in `workflow/envs/lock.yaml`.
Currently Foldseek 10.941cd33, DIAMOND 2.2.6, HMMER 3.4.

Disk under `/mnt/` is slow. Fine for clustering. If Foldseek crawls in step 4, copy
`resources/` onto the Linux side.

## Query sets

24 proteins, two sets.

Known, 12. Well characterised, spread across enzyme classes, sizes and folds. All have
experimental GO annotations. These get scored.

Dark, 12. Uncharacterised, across 7 clades and 4 kingdoms: human, *E. coli*,
*Arabidopsis*, *Drosophila*, zebrafish, *C. elegans*, two viruses. No truth labels, so
they are demo material, not scored.

The dark set was picked with a one off script that is not in this repo. The rule was:

- reviewed UniProt entries named "Uncharacterized protein"
- searched one clade at a time, so the spread is deliberate
- rejected if it carries a characterised Pfam family, since HMMER would transfer real
  function from it
- a DUF is allowed, HMMER matches the family and still learns nothing
- mean pLDDT at or above 70

64 candidates were rejected for carrying a real Pfam family. Most proteins UniProt calls
uncharacterised are not sequence dark.

Six of the twelve carry DUF only Pfam hits, six carry no Pfam. Report them separately.

## Reference

Reviewed Swiss-Prot, 575,748 entries. Sequences and labels only, 422 MB. FASTA headers
are rewritten to the bare accession. UniProt ships `>sp|P00698|LYSC_CHICK`, which does
not join against `labels.tsv`.

No structures here. See Role 2 below.

## Clustering

575,748 sequences into 77,625 clusters at 30% identity, 80% coverage. 42,871 singletons,
largest cluster 1,663. About 5 minutes on 4 threads.

| Set | Cluster sizes |
|---|---|
| known | 8 to 1073. GroEL 1073, hemoglobin alpha 801, GAPDH 361 |
| dark | 1 to 10. Seven are singletons |

Masking a known protein strips its whole family from the reference. For the seven dark
singletons it removes only the query, so DIAMOND still searches nearly everything and
has to come up empty for them to count as sequence dark. Step 4 tests that.

Median cluster size is 1 because most clusters are singletons. Most sequences are not.
Around 533,000 of 575,748 sit in the 35,000 non singleton clusters. Do not quote the
median as "most proteins have no homologs".

## File contract

Only interface between roles. Do not change a schema without telling everyone.

| File | Columns | From |
|---|---|---|
| `resources/queries/queries.fasta` | accession is the record id | step 1 |
| `resources/queries/labels.tsv` | accession, name, organism, tax_id, length, ec, pfam, go_terms, go_evidence | step 1 |
| `resources/queries/queries.tsv` | accession, set, has_model, mean_plddt, n_go_experimental, structure_class, scoreable | step 1 |
| `resources/queries/truth_labels.tsv` | accession, ec, pfam, go_terms, go_evidence. Known set only | step 1 |
| `resources/queries/models/*.cif` | one AlphaFold model per query | step 1 |
| `resources/reference/proteome.fasta` | Swiss-Prot, bare accession headers | step 1 |
| `resources/reference/labels.tsv` | same columns as the query labels | step 1 |
| `results/clusters.tsv` | accession, cluster_id | step 2 |
| `reports/metrics/` | tables, committed | tables script |
| `reports/figures/` | figures, committed | plot script |

Both label files go through `workflow/scripts/schema.py`. Add columns there, not in one
loader.

Accession is the join key everywhere. No renaming, no stripping isoform suffixes.

## Role notes

Role 2, search. Reference structures are not in `resources/`. Downloading 57,000
AlphaFold models cost 15 GB so we dropped it. Foldseek ships Swiss-Prot prebuilt and
already in 3Di:

```bash
foldseek databases Alphafold/Swiss-Prot resources/foldseek_db tmp
```

TM-score is not in Foldseek's default output. Use `--alignment-type 1` or add
`alntmscore` to `--format-output`, or step 6 has nothing to score with. If a query has
no AlphaFold model, use ProstT5 mode, not ESMFold on CPU. All 24 current queries have
models.

Role 3, mask and transfer. Mask by `cluster_id` from `results/clusters.tsv`. The query
and every member of its cluster comes out of the reference. Same mask on both hit lists
or the comparison means nothing. Keep a `mask_reason` column.

A DUF hit does not count as a recovered annotation. Six of the dark twelve will produce
HMMER hits to families with no function attached. `reports/metrics/pfam_names.tsv` has
the names.

Role 4, evaluation. `scoreable` is yes for known, no for dark. Only scoreable rows go in
`metrics.csv`. `structure_class` is folded or disordered, split at pLDDT 70. Report
results split on it.

Open decision: Q9NWQ9, P64581, P76498 and Q8GW20 are dark but carry experimental GO
terms, so they are partly scoreable. `scoreable` currently says no for all twelve.
Decide before writing the evaluation.

`reports/figures/dark_pool_plddt.png` is a survey of human uncharacterised proteins, not
our dark set. Label it that way.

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
reports/
  metrics/             tables, committed
  figures/             figures, committed
```

In the repo: code, config, scores, figures, tables. Not in it: structures, sequence
databases, search hits, anything large. If a script cannot regenerate it, it does not
belong here.

## Running it

```bash
conda activate dark-proteome
snakemake --use-conda --cores 4
```

Steps 3 to 7 are stubs, so this reports missing input for `metrics.csv` until they are
written. Finished steps run on their own:

```bash
python workflow/scripts/fetch_queries.py --config config/config.yaml
python workflow/scripts/fetch_reference.py --config config/config.yaml
python workflow/scripts/cluster_reference.py --config config/config.yaml
python workflow/scripts/make_tables.py
python workflow/scripts/plot_query_sets.py
```

Flags worth knowing. `fetch_reference.py --taxon 83333` restricts to *E. coli* for a
fast test. `--normalize-only` rewrites FASTA headers without re-downloading.
`cluster_reference.py --convert-only` skips MMseqs2. Everything caches.

## Working on it

- One branch per person. Someone else reviews before it merges to main.
- Parameters go in `config/config.yaml`, not in a rule or a script.
- Your rule file is yours. If you need a different input from upstream, say so before
  you change the interface.
- One off scripts stay out of the repo. Write the method down here instead.
