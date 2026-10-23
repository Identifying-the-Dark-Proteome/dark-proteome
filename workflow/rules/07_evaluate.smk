##### Step 7 - Evaluate #####

### Owner: Role 4 ###

rule evaluate_metrics:
    input:
        predictions="results/predictions.parquet",
        truth="resources/queries/truth_labels.tsv",
        queries="resources/queries/queries.tsv",
        script="workflow/scripts/evaluate.py"
    output:
        metrics="reports/metrics/metrics.csv"
    conda:
        "../envs/environment.yaml"
    shell:
        "python workflow/scripts/evaluate.py"


rule plot_evaluation:
    input:
        predictions="results/predictions.parquet",
        truth="resources/queries/truth_labels.tsv",
        queries="resources/queries/queries.tsv",
        script="workflow/scripts/plot_evaluation.py"
    output:
        uplift="reports/figures/uplift.png",
        calibration="reports/figures/calibration.png"
    conda:
        "../envs/environment.yaml"
    shell:
        "python workflow/scripts/plot_evaluation.py"


rule shuffle_reference_labels:
    input:
        labels="resources/reference/labels.tsv",
        script="workflow/scripts/shuffle_labels.py"
    output:
        shuffled="results/shuffled_control/labels_shuffled.tsv"
    conda:
        "../envs/environment.yaml"
    shell:
        "python workflow/scripts/shuffle_labels.py "
        "--input {input.labels} "
        "--output {output.shuffled} "
        "--seed 670"


rule transfer_shuffled:
    input:
        hits="results/hits_masked.parquet",
        labels="results/shuffled_control/labels_shuffled.tsv",
        script="workflow/scripts/transfer.py",
        config="config/config.yaml"
    output:
        predictions="results/shuffled_control/predictions.parquet"
    conda:
        "../envs/environment.yaml"
    shell:
        "python workflow/scripts/transfer.py "
        "--config config/config.yaml "
        "--hits {input.hits} "
        "--labels {input.labels} "
        "--outdir results/shuffled_control"


rule evaluate_shuffled:
    input:
        real="results/predictions.parquet",
        shuffled="results/shuffled_control/predictions.parquet",
        truth="resources/queries/truth_labels.tsv",
        queries="resources/queries/queries.tsv",
        script="workflow/scripts/evaluate_shuffled.py"
    output:
        comparison="reports/metrics/shuffled_control.csv"
    conda:
        "../envs/environment.yaml"
    shell:
        "python workflow/scripts/evaluate_shuffled.py"
