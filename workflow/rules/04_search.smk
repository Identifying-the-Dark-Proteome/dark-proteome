##### Step 4 - Structures and search #####

### Owner: Role 2 ###

### Inputs ###

# resources/queries/queries.tsv        the frozen query set
# resources/queries/queries.fasta      query sequences for the baseline
# resources/queries/models/*.cif       query structures for foldseek, a param, see notes
# resources/reference/proteome.fasta   reference sequences for phmmer
# results/reference.dmnd               diamond db, built in step 3, reuse it
# results/clusters.tsv                 sizes the max_seqs floor, picks the targets kept
# resources/foldseek_db                large download, not a rule, see below

### Outputs ###

# results/foldseek_hits.m8   query  target  evalue  bits  alntmscore
# results/seq_hits.m8        query  target  evalue  bits  method

### Notes ###

# foldseek for structure, diamond and phmmer for the sequence baseline
# foldseek runs 3di+aa, alignment_type 2, so evalue is a real e value
# alignment_type 1 is tmalign, it writes TM-score into the evalue column, the script refuses it
# alntmscore is asked for by name in the format string, so TM-score comes out anyway
# targets come back as bare accessions so step 5 can mask by cluster
# isoform models and accessions missing from clusters.tsv are dropped, step 5 cannot mask them
# a query in the database with no foldseek rows at all is searched again, repeat masking off
# we do not mask, step 5 owns that, every hit on a reference protein is handed over
# no rule declares the models directory, fetch_queries writes it as a side effect, so the
#   path is a param and the model files are globbed as inputs when they exist. a fresh
#   clone globs nothing and still waits on queries.fasta
# the script and the search settings are inputs and params so a change to either reruns
# the foldseek database is a prerequisite, build it once:
#   foldseek databases Alphafold/Swiss-Prot resources/foldseek_db tmp
# if a query has no alphafold model it needs foldseek prostt5, all 24 have one

from glob import glob


rule search:
    input:
        queries="resources/queries/queries.tsv",
        fasta="resources/queries/queries.fasta",
        reference="resources/reference/proteome.fasta",
        dmnd="results/reference.dmnd",
        clusters="results/clusters.tsv",
        script="workflow/scripts/search.py",
        models=lambda wildcards: sorted(glob("resources/queries/models/*.cif")),
    output:
        foldseek="results/foldseek_hits.m8",
        seq="results/seq_hits.m8",
    params:
        models="resources/queries/models",
        search=config["search"],
    threads: config.get("threads", 4)
    conda:
        "../envs/environment.yaml"
    shell:
        "python workflow/scripts/search.py "
        "--config config/config.yaml "
        "--queries {input.queries} "
        "--queries-fasta {input.fasta} "
        "--reference {input.reference} "
        "--dmnd {input.dmnd} "
        "--clusters {input.clusters} "
        "--models {params.models} "
        "--outdir results"
