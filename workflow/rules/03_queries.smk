# Step 3 — Build the query set.                                 Owner: Role 1
#
# Picks the queries, holds their true labels aside, and marks which ones count as
# sequence dark. Once these files exist they are frozen — regenerating them mid
# semester silently changes every downstream number.
#
# In:  resources/labels.tsv, results/clusters.tsv
# Out: results/queries.tsv         accession, split (dev|test), is_sequence_dark
#      results/truth_labels.tsv    accession + held-out labels
#      reports/metrics/manifest.tsv   md5 of the frozen files — this one IS committed
