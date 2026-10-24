##### Step 1 - Get the data #####

### Owner: Role 1 ###

### Outputs ###

# resources/queries/queries.fasta       known + dark query sequences
# resources/queries/labels.tsv          everything uniprot knows about them
# resources/queries/queries.tsv         which set each one is in, plddt, scoreable
# resources/queries/truth_labels.tsv    known set only, held back for step 7
# resources/queries/models/*.cif        alphafold model per query
# resources/reference/proteome.fasta    reviewed swiss-prot
# resources/reference/labels.tsv        same columns as the query labels

### Notes ###

# download only, we never run alphafold
# two query sets on purpose, known gets scored, dark goes in the demo
# dark proteins have no truth labels, step 7 reads queries.tsv scoreable column
# reference structures are NOT downloaded here, foldseek ships a prebuilt
# swiss-prot database and step 4 pulls that, see 04_search.smk
# both loaders write through schema.py so the columns match
# models dir is not a snakemake output, directory outputs get wiped before a
# rule runs and that would throw away the download cache


rule fetch_queries:
    input:
        bench=config["benchmark"]["accessions"],
    output:
        fasta="resources/queries/queries.fasta",
        labels="resources/queries/labels.tsv",
        queries="resources/queries/queries.tsv",
        truth="resources/queries/truth_labels.tsv",
    conda:
        "../envs/environment.yaml"
    shell:
        "python workflow/scripts/fetch_queries.py "
        "--config config/config.yaml "
        "--outdir resources/queries"


rule fetch_reference:
    output:
        fasta="resources/reference/proteome.fasta",
        labels="resources/reference/labels.tsv",
    conda:
        "../envs/environment.yaml"
    shell:
        "python workflow/scripts/fetch_reference.py "
        "--config config/config.yaml "
        "--outdir resources/reference"
