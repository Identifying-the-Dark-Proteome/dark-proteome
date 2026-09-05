##### Step 7 - Evaluate #####

### Owner: Role 4 ###

### Inputs ###

# results/predictions.parquet
# results/truth_labels.tsv
# results/queries.tsv

### Outputs ###

# reports/metrics/metrics.csv
# reports/figures/uplift.png
# reports/figures/calibration.png

### Notes ###

# headline number is uplift over the sequence baseline on the dark subset
# not raw accuracy
# run the shuffled label control here
# transfer from random reference proteins, the metrics should collapse
# if they do not, something upstream is leaking
