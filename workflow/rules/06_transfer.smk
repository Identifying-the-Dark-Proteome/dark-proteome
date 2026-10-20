##### Step 6 - Transfer labels #####

### Owner: Role 3 ###

### Inputs ###

# results/hits_masked.parquet
# resources/labels.tsv

### Outputs ###

# results/predictions.parquet

### Notes ###

# carry GO, EC and Pfam from the top surviving hits
# score from TM-score or e-value plus how much the top hits agree
# number of hits that vote is in config
# tune on the dev split only

rule transfer:
    input:
        hits="results/hits_masked.parquet",
        labels="resources/reference/labels.tsv",
    output:
        predictions="results/predictions.parquet",
    threads: config.get("threads", 4)
    conda:
        "../envs/environment.yaml"
    shell:
        "python workflow/scripts/transfer.py "
        "--config config/config.yaml "
        "--hits {input.hits} "
        "--labels {input.labels} "
        "--outdir results"
