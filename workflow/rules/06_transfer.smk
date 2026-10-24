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
        sequence="results/seq_hits.m8",
        script="workflow/scripts/transfer.py",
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
        "--sequence {input.sequence} "
        "--outdir results"


rule calibrate:
    input:
        predictions="results/predictions.parquet",
        truth="resources/queries/truth_labels.tsv",
        queries="resources/queries/queries.tsv",
        script="workflow/scripts/calibrate.py",
    output:
        calibrated="results/predictions_calibrated.parquet",
    conda:
        "../envs/environment.yaml"
    shell:
        "python workflow/scripts/calibrate.py "
        "--config config/config.yaml "
        "--predictions {input.predictions} "
        "--out {output.calibrated}"
