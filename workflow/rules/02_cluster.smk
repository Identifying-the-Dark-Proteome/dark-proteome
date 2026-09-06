##### Step 2 - Cluster the reference #####

### Owner: Role 1 ###

### Inputs ###

# resources/reference/proteome.fasta

### Outputs ###

# results/clusters.tsv          accession, cluster_id

### Notes ###

# mmseqs easy-cluster, thresholds live in config under cluster
# needs mmseqs on PATH, no native windows build, use WSL2
# the fasta must be keyed by bare accession, step 1 normalises the headers
# a query and everything sharing its cluster_id comes out of the reference
# in step 5, that is what makes the benchmark leakage safe


rule cluster_reference:
    input:
        fasta="resources/reference/proteome.fasta",
        queries="resources/queries/queries.tsv",
    output:
        clusters="results/clusters.tsv",
    threads: config.get("threads", 4)
    conda:
        "../envs/environment.yaml"
    shell:
        "python workflow/scripts/cluster_reference.py "
        "--config config/config.yaml "
        "--reference {input.fasta} "
        "--queries {input.queries} "
        "--outdir results"
