##### Step 4 - Structures and search #####

### Owner: Role 2 ###

### Inputs ###

# resources/queries/queries.tsv        the frozen query set
# resources/queries/queries.fasta      query sequences for the baseline
# resources/queries/models/*.cif       query structures for foldseek
# resources/reference/proteome.fasta   reference sequences for phmmer
# results/reference.dmnd               diamond db, built in step 3, reuse it
# results/clusters.tsv                 sizes the max_seqs floor
# resources/foldseek_db                large download, not a rule, see below

### Outputs ###

# results/foldseek_hits.m8   query  target  evalue  bits  alntmscore
# results/seq_hits.m8        query  target  evalue  bits  method

### Notes ###

# foldseek for structure, diamond and phmmer for the sequence baseline
# TM-score is not in the default foldseek output, alignment_type 1 gives it
# targets come back as bare accessions so step 5 can mask by cluster
# we do not mask, step 5 owns that, every hit is handed over
# the foldseek database is a prerequisite, build it once:
#   foldseek databases Alphafold/Swiss-Prot resources/foldseek_db tmp
# if a query has no alphafold model it needs foldseek prostt5, all 24 have one


rule search:
    input:
        queries="resources/queries/queries.tsv",
        fasta="resources/queries/queries.fasta",
        reference="resources/reference/proteome.fasta",
        dmnd="results/reference.dmnd",
        clusters="results/clusters.tsv",
        models="resources/queries/models",
    output:
        foldseek="results/foldseek_hits.m8",
        seq="results/seq_hits.m8",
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
        "--models {input.models} "
        "--outdir results"
