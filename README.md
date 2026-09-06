# Identifying the Dark Proteome

A structural protein search tool.

BIOT 670i Capstone in Bioinformatics, Fall 2026 — Dr. Wolfgang Rumpf
Tyler Maire, Matt Kubit, Crystal Canales, Roxana Mobini

## What this is

We take a protein of unknown function and predict possible functions by searching for
proteins with a similar **structure** instead of a similar sequence. Sequence-based
search (DIAMOND, HMMER) is the baseline. The question is whether structural search
recovers function that sequence search misses, and with what confidence.

## The outline

| # | Step | Role | Rule file | Status |
|---|------|------|-----------|--------|
| 1 | Get the data. Query sets and the reference we search against. | 1 | `01_data.smk` | **done** |
| 2 | Cluster the reference with MMseqs2 so we know which proteins are close relatives. | 1 | `02_cluster.smk` | **done** |
| 3 | Build the full query set with ground truth labels and the sequence-dark flag. | 1 | `03_queries.smk` | next |
| 4 | Retrieve structures and search. Foldseek for structure, DIAMOND and HMMER for the baseline. | 2 | `04_search.smk` | |
| 5 | Mask. Remove self hits and close homologs so recovery is not trivial. | 3 | `05_mask.smk` | |
| 6 | Transfer GO, EC and Pfam from the surviving top hits, with a confidence score. | 3 | `06_transfer.smk` | |
| 7 | Evaluate. Compare to truth labels, measure uplift over the baseline, check calibration. | 4 | `07_evaluate.smk` | |

**Data rule.** A query protein cannot be in the database we search, and it cannot have
been in the training data of any tool we use to predict its structure.

## You need Linux

MMseqs2, Foldseek, DIAMOND and HMMER have no native Windows build. On Windows, install
WSL2 and work from there:

```powershell
wsl --install
```

Your `D:` drive appears at `/mnt/d`, so the repo is the same working copy from both
sides. Edit in Windows if you prefer, run everything in the Linux shell. Set your git
identity inside WSL as well, it does not inherit from Windows.

Disk access under `/mnt/` is slower than WSL's own filesystem. It does not matter for
compute-bound steps like clustering, but if Foldseek crawls in step 4, copy `resources/`
onto the Linux side.

## Setup

```bash
conda env create -f workflow/envs/environment.yaml
conda activate dark-proteome
which mmseqs foldseek diamond hmmscan
```

All four must resolve inside the environment. `workflow/envs/lock.yaml` records the
exact versions that produced our results, and is what to cite in the methods section.

Versions in use: Foldseek 10.941cd33, DIAMOND 2.2.6, HMMER 3.4, MMseqs2 from conda.

## What step 1 produced

**Reference set.** All of reviewed Swiss-Prot, 575,748 entries, sequences and labels
only, about 422 MB. FASTA headers are rewritten to the bare accession, because UniProt
ships `>sp|P00698|LYSC_CHICK` which would not join against `labels.tsv`. Structures are
deliberately not here, see the note to Role 2 below.

**Two query sets, 24 proteins.** They do different jobs.

*Known*, 12 proteins. Well characterised, spread across enzyme classes, sizes and folds,
every one with experimental GO annotations. These get scored. If the pipeline cannot
recover lysozyme, it is broken.

*Dark*, 12 proteins across 7 clades and 4 kingdoms — human, *E. coli*, *Arabidopsis*,
*Drosophila*, zebrafish, *C. elegans*, and two viruses. Nobody knows what these do.
They have no truth labels, so they are demonstration material, not scored.

How the dark set was chosen, since the script that chose it is not in this repo:
reviewed UniProt entries named "Uncharacterized protein", searched one clade at a time
so the spread is by construction; rejecting any protein carrying a **characterised**
Pfam family, because HMMER would transfer real function from it and the protein would
not be dark; requiring mean pLDDT at or above 70. A Pfam hit to a DUF is allowed —
HMMER matches the family and still learns nothing. 64 candidates were rejected for
carrying a real Pfam family, which says most "uncharacterised" proteins are not
sequence-dark at all.

Six of the twelve carry DUF-only Pfam hits, six carry no Pfam. Report them separately.

## What step 2 produced

575,748 sequences into 77,625 clusters at 30% identity and 80% coverage. 42,871
clusters are singletons, the largest holds 1,663 members. Runtime about 5 minutes on
4 threads.

Clustering knows nothing about annotation status or pLDDT, so the way it separates the
two query sets is independent evidence that they are what we claim:

| Set | Cluster sizes | Effect of masking |
|---|---|---|
| known | 8 to 1073 | GroEL loses 1072 relatives, hemoglobin alpha 800, GAPDH 360 |
| dark | 1 to 10, seven are singletons | masking removes only the query itself for most |

That is the artificial-darkness condition the brief asks for. Masking a known protein
strips its entire family from the reference, so recovery is not trivial. For the seven
dark singletons, DIAMOND searches essentially the whole reference and must still come up
empty for them to count as sequence-dark — step 4 tests that rather than assuming it.

Careful with one number: median cluster size is 1 because most *clusters* are
singletons, but most *sequences* are not. Roughly 533,000 of the 575,748 sit in the
35,000 non-singleton clusters. Do not quote it as "the median protein has no homologs".

## The file contract

These files are the only interface between roles. Do not change a schema without
telling everyone first.

| File | Columns | Written by |
|---|---|---|
| `resources/queries/queries.fasta` | accession as the record ID | step 1 |
| `resources/queries/labels.tsv` | accession, name, organism, tax_id, length, ec, pfam, go_terms, go_evidence | step 1 |
| `resources/queries/queries.tsv` | accession, set, has_model, mean_plddt, n_go_experimental, structure_class, scoreable | step 1 |
| `resources/queries/truth_labels.tsv` | accession, ec, pfam, go_terms, go_evidence — known set only | step 1 |
| `resources/queries/models/*.cif` | one AlphaFold model per query | step 1 |
| `resources/reference/proteome.fasta` | reviewed Swiss-Prot, keyed by bare accession | step 1 |
| `resources/reference/labels.tsv` | same columns as the query labels | step 1 |
| `results/clusters.tsv` | accession, cluster_id | step 2 |
| `reports/metrics/*.tsv`, `*.md` | tables, committed | tables script |
| `reports/figures/*.png` | figures, committed | plot script |

Both label files go through `workflow/scripts/schema.py`, so the columns match whichever
script wrote them. Add new columns there, not in one loader.

The UniProt accession is the join key everywhere. No renaming, no stripping isoform
suffixes.

## Notes for each role

**Role 2, search.** The reference structures are not in `resources/`. Downloading
57,000 AlphaFold models cost 15 GB and we abandoned it; Foldseek ships the Swiss-Prot
structure database prebuilt and already converted to 3Di, so pull that instead:

```bash
foldseek databases Alphafold/Swiss-Prot resources/foldseek_db tmp
```

Two things that are easy to get wrong. TM-score is not in Foldseek's default output —
use `--alignment-type 1` or add `alntmscore` to `--format-output`, or step 6 has nothing
to score with. And where a query has no AlphaFold model, use Foldseek's ProstT5 mode
rather than running ESMFold on CPU. All 24 current queries have models, so this has not
come up yet.

**Role 3, mask and transfer.** Mask by `cluster_id` from `results/clusters.tsv`: a query
and every member of its cluster comes out of the reference, applied identically to the
structural and the sequence hit lists. Keep a `mask_reason` column so removals are
auditable.

A Pfam hit to a DUF must not count as a recovered annotation. Six of the dark twelve
will produce HMMER hits to families that carry no function, and if those score as
successes the sequence baseline wins for the wrong reason.
`reports/metrics/pfam_names.tsv` has the family names.

**Role 4, evaluation.** Two columns in `queries.tsv` govern what you score.

`scoreable` is `yes` for known and `no` for dark. Only scoreable rows belong in
`metrics.csv`.

`structure_class` is `folded` or `disordered`, split at mean pLDDT 70. Report results
split on it. A weak result in the disordered bin is a predicted finding, not a failure.

One open decision: four dark proteins carry experimental GO annotations (Q9NWQ9,
P64581, P76498, Q8GW20) even though none has an assigned molecular function. Those are
partially scoreable and `scoreable` currently says no for all twelve. Worth deciding
before you write the evaluation.

`reports/figures/dark_pool_plddt.png` is a survey of human uncharacterised proteins,
**not** a description of our dark set, which is folded by construction. Label it that
way if you use it.

## Layout

```
config/config.yaml     every parameter lives here, nothing hard-coded in a rule
workflow/
  Snakefile            wires the seven steps together
  rules/               one .smk per step, each owned by one role
  scripts/             python called by the rules
  envs/                environment.yaml and lock.yaml
resources/             downloaded data — not in git
results/               intermediates — not in git
reports/
  metrics/             tables, committed
  figures/             figures, committed
```

## What is and is not in this repo

**In:** code, config, scores, figures, tables.

**Not in:** protein structures, sequence databases, search hits, anything large.
`resources/` and `results/` are gitignored and rebuilt by the workflow. If a file
cannot be regenerated by a script, it does not belong here.

## Running it

```bash
conda activate dark-proteome
snakemake --use-conda --cores 4
```

Steps 3 to 7 are still stubs, so `snakemake` will report missing input for
`reports/metrics/metrics.csv` until they are written. The finished steps run on their
own:

```bash
python workflow/scripts/fetch_queries.py --config config/config.yaml
python workflow/scripts/fetch_reference.py --config config/config.yaml
python workflow/scripts/cluster_reference.py --config config/config.yaml
python workflow/scripts/make_tables.py
python workflow/scripts/plot_query_sets.py
```

Useful flags. `fetch_reference.py --taxon 83333` restricts to *E. coli* for a fast test
run, and `--normalize-only` rewrites FASTA headers without re-downloading.
`cluster_reference.py --convert-only` redoes the TSV conversion without rerunning
MMseqs2. Both fetchers cache, so rerunning is cheap.

## Working on it

- One branch per person, pull request reviewed by someone else before it merges to main.
- Change parameters in `config/config.yaml`, not in a rule or a script.
- Your rule file is yours. If you need a different input from an upstream step, say so
  before you change the interface, not after.
- One-off research scripts stay out of the repo. Write the method down here instead.
