```
                   ██████╗  █████╗ ██████╗ ██╗  ██╗
                   ██╔══██╗██╔══██╗██╔══██╗██║ ██╔╝
                   ██║  ██║███████║██████╔╝█████╔╝
                   ██║  ██║██╔══██║██╔══██╗██╔═██╗
                   ██████╔╝██║  ██║██║  ██║██║  ██╗
                   ╚═════╝ ╚═╝  ╚═╝╚═╝  ╚═╝╚═╝  ╚═╝
██████╗ ██████╗  ██████╗ ████████╗███████╗ ██████╗ ███╗   ███╗███████╗
██╔══██╗██╔══██╗██╔═══██╗╚══██╔══╝██╔════╝██╔═══██╗████╗ ████║██╔════╝
██████╔╝██████╔╝██║   ██║   ██║   █████╗  ██║   ██║██╔████╔██║█████╗
██╔═══╝ ██╔══██╗██║   ██║   ██║   ██╔══╝  ██║   ██║██║╚██╔╝██║██╔══╝
██║     ██║  ██║╚██████╔╝   ██║   ███████╗╚██████╔╝██║ ╚═╝ ██║███████╗
╚═╝     ╚═╝  ╚═╝ ╚═════╝    ╚═╝   ╚══════╝ ╚═════╝ ╚═╝     ╚═╝╚══════╝

               Uncovering the hidden world of proteins
```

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
| 3 | Build the query set with truth labels and the sequence dark flag. | 1 | `03_queries.smk` | done |
| 4 | Retrieve structures and search. Foldseek, DIAMOND, HMMER. | 2 | `04_search.smk` | next |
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

## Query set

Step 3 joined the queries to their clusters, screened them with DIAMOND, assigned the
dev and test split, and froze everything. Hashes in `reports/metrics/manifest.tsv`.
Do not rebuild the query set without telling everyone, it changes every result.

The screen searched the full reference and then dropped every hit sharing the query's
cluster. Same removal step 5 applies, done early so we know what we are working with.

Two results that change how the sets get used.

Masking does not make the known set dark. All 12 still have hits, several very strong.
p53 at 1e-235, EGFR at 0.0, GroEL at 1e-118. Removing homologs above 30% identity
leaves plenty below it and DIAMOND finds them. So the known set is a positive control,
not an artificially dark set. Sequence works on them, structure should too, and if it
does not the pipeline is broken.

The dark set splits 8 and 4. Eight have nothing at all after masking:

    Q9NWQ9  Q8IYJ2  P64581  P76498  Q8GW20  Q9VVR0  Q502G5  Q65196

These are the ones where a structural hit is new information. The other four, C0HK94,
O16887, P34452 and Q5UQH4, do have surviving hits, Q5UQH4 at 5e-28. They were singletons
in clustering, so MMseqs2 at 30% identity missed homologs DIAMOND finds. Keep them, they
give a gradient rather than a binary, but do not count them as dark.

One caveat. `sequence_dark` means no surviving hit. It does not mean sequence search
failed to recover function. A hit to another uncharacterized protein transfers nothing,
so a protein can have a hit and still be functionally dark. Not currently recorded.

## File contract

Only interface between roles. Do not change a schema without telling everyone.

| File | Columns | From |
|---|---|---|
| `resources/queries/queries.fasta` | accession is the record id | step 1 |
| `resources/queries/labels.tsv` | accession, name, organism, tax_id, length, ec, pfam, go_terms, go_evidence | step 1 |
| `resources/queries/queries.tsv` | accession, set, split, has_model, mean_plddt, n_go_experimental, structure_class, scoreable, cluster_id, cluster_size, n_hits_raw, n_hits_masked, best_evalue_masked, best_pident_masked, best_hit_masked, sequence_dark | steps 1 and 3 |
| `resources/queries/truth_labels.tsv` | accession, ec, pfam, go_terms, go_evidence. Known set only | step 1 |
| `resources/queries/models/*.cif` | one AlphaFold model per query | step 1 |
| `resources/reference/proteome.fasta` | Swiss-Prot, bare accession headers | step 1 |
| `resources/reference/labels.tsv` | same columns as the query labels | step 1 |
| `results/clusters.tsv` | accession, cluster_id | step 2 |
| `results/reference.dmnd` | DIAMOND database of the reference | step 3 |
| `results/dark_screen.m8` | qseqid, sseqid, pident, length, evalue, bitscore | step 3 |
| `reports/metrics/manifest.tsv` | file, md5. The freeze | step 3 |
| `reports/metrics/` | tables, committed | tables script |
| `reports/figures/` | figures, committed | plot script |

Both label files go through `workflow/scripts/schema.py`. Add columns there, not in one
loader.

Accession is the join key everywhere. No renaming, no stripping isoform suffixes.

## Role notes

Role 2, search. You own step 4. Produce two hit tables, one structural and one
sequence, over the same 24 queries.

Inputs:

- `resources/queries/queries.fasta`, 24 sequences, accession is the record id
- `resources/queries/models/*.cif`, one AlphaFold model each, all 24 have one
- `resources/queries/queries.tsv`, which query is in which set
- `resources/reference/proteome.fasta`, 575,748 Swiss-Prot sequences
- `results/reference.dmnd`, DIAMOND database already built in step 3, reuse it

Outputs, both keyed by accession:

- `results/foldseek_hits.m8` with query, target, evalue, bits, alntmscore
- `results/seq_hits.m8` with query, target, evalue, bits, method (diamond or hmmer)

Reference structures are not in `resources/`. Downloading 57,000 AlphaFold models cost
15 GB so we dropped it. Foldseek ships Swiss-Prot prebuilt and already in 3Di:

```bash
foldseek databases Alphafold/Swiss-Prot resources/foldseek_db tmp
```

Check the size before you commit to it. If it is large, `/mnt/` is slow, copy it onto
the Linux side.

Things that will bite you:

- TM-score is not in Foldseek's default output. Use `--alignment-type 1` or add
  `alntmscore` to `--format-output`, or step 6 has nothing to score with.
- `-k` or `--max-seqs` must clear the largest cluster, 1,663. GroEL's family alone is
  1,073, and if masking eats every hit the protein looks dark for a mechanical reason.
  Step 3 used largest cluster plus 500.
- Do not mask anything. Step 5 owns masking. Search the full reference and hand over
  everything.
- Targets must come out as bare accessions so they join against `labels.tsv` and
  `clusters.tsv`. The reference FASTA is already normalised. Check the Foldseek database
  is too, it may carry AFDB style ids like `AF-P00698-F1`.
- If a query has no AlphaFold model use ProstT5 mode, not ESMFold on CPU. All 24
  current queries have models, so this has not come up.

The DIAMOND settings step 3 used are in `config.yaml` under `search.diamond`. Use the
same ones so the screen and the baseline agree.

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

Steps 4 to 7 are stubs, so this reports missing input for `metrics.csv` until they are
written. Finished steps run on their own:

```bash
python workflow/scripts/fetch_queries.py --config config/config.yaml
python workflow/scripts/fetch_reference.py --config config/config.yaml
python workflow/scripts/cluster_reference.py --config config/config.yaml
python workflow/scripts/build_queries.py --config config/config.yaml
python workflow/scripts/make_tables.py
python workflow/scripts/plot_query_sets.py
```

Flags worth knowing. `fetch_reference.py --taxon 83333` restricts to *E. coli* for a
fast test. `--normalize-only` rewrites FASTA headers without re-downloading.
`cluster_reference.py --convert-only` skips MMseqs2.
`build_queries.py --screen-only` reuses an existing `dark_screen.m8`. Everything caches.

## Working on it

- One branch per person. Someone else reviews before it merges to main.
- Parameters go in `config/config.yaml`, not in a rule or a script.
- Your rule file is yours. If you need a different input from upstream, say so before
  you change the interface.
- One off scripts stay out of the repo. Write the method down here instead.
