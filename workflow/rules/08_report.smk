##### Step 8 - Prediction report #####

### Owner: Role 4 ###

### Outputs ###

# reports/predictions/report.tsv     every query, the call and, where there is truth, the verdict
# reports/predictions/known.md       the 12 known controls, call against truth
# reports/predictions/dark_set.md    the 12 uncharacterised proteins, calls only

### Notes ###

# the blind run is not a rule, it reruns the searches on stripped inputs
#   python workflow/scripts/blind_run.py --config config/config.yaml


rule report:
    input:
        predictions="results/predictions_calibrated.parquet",
        hits="results/hits_masked.parquet",
        truth="resources/queries/truth_labels.tsv",
        queries="resources/queries/queries.tsv",
        labels="resources/queries/labels.tsv",
        script="workflow/scripts/report.py",
    output:
        report="reports/predictions/report.tsv",
        known="reports/predictions/known.md",
        dark="reports/predictions/dark_set.md",
    conda:
        "../envs/environment.yaml"
    shell:
        "python workflow/scripts/report.py --config config/config.yaml"
