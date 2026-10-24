##### Step 3 - Build the query set #####

### Owner: Role 1 ###

### Inputs ###

# resources/queries/queries.tsv
# resources/queries/queries.fasta
# resources/reference/proteome.fasta
# results/clusters.tsv

### Outputs ###

# resources/queries/queries.tsv     rewritten with cluster, split and dark columns
# results/reference.dmnd            diamond database, role 2 reuses this in step 4
# results/dark_screen.m8            the raw screen hits
# reports/metrics/manifest.tsv      md5 of this run's frozen files

### Notes ###

# sequence dark needs a sequence search, and step 4 has not run yet
# so we search the full reference and drop hits sharing the query's cluster
# same answer as masking, without waiting for step 5
# -k must exceed the biggest cluster or a large family masks out every hit
# the split is seeded, config queries.seed and queries.dev_fraction
# reports/metrics/freeze.tsv is the committed freeze, the rule fails if a run differs
# a deliberate change: build_queries.py --refreeze, commit freeze.tsv, tell the group


rule build_queries:
    input:
        queries="resources/queries/queries.tsv",
        fasta="resources/queries/queries.fasta",
        reference="resources/reference/proteome.fasta",
        clusters="results/clusters.tsv",
    output:
        manifest="reports/metrics/manifest.tsv",
        db="results/reference.dmnd",
        screen="results/dark_screen.m8",
    threads: config.get("threads", 4)
    conda:
        "../envs/environment.yaml"
    shell:
        "python workflow/scripts/build_queries.py "
        "--config config/config.yaml "
        "--queries {input.queries} "
        "--fasta {input.fasta} "
        "--reference {input.reference} "
        "--clusters {input.clusters} "
        "--outdir results "
        "--metrics reports/metrics"
