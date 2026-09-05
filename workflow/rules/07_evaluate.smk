# Step 7 — Evaluate.                                            Owner: Role 4
#
# In:  results/predictions.parquet, results/truth_labels.tsv, results/queries.tsv
# Out: reports/metrics/metrics.csv        one row per method, subset and metric
#      reports/figures/uplift.png
#      reports/figures/calibration.png
#
# The headline number is uplift over the sequence baseline on the sequence-dark
# subset, not raw accuracy. Run the shuffled-label control here too: transfer from
# random reference proteins and confirm the metrics collapse. If they do not,
# something upstream is leaking.
