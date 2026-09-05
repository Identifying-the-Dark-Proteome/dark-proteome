# Step 6 — Transfer labels.                                     Owner: Role 3
#
# Carries GO, EC and Pfam labels from the surviving top hits onto the query, with a
# confidence score built from TM-score / e-value and how much the top hits agree.
#
# In:  results/hits_masked.parquet, resources/labels.tsv
# Out: results/predictions.parquet   query, label, label_type, score, method
#
# Thresholds and top_hits come from config. Tune on the dev split only.
