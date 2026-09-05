# Step 5 — Mask self hits and close homologs.                   Owner: Role 3
#
# Drops the query and everything in its cluster from the hit lists, so recovery is
# not trivial. Applied identically to both hit files — if the two pipelines see
# different references the comparison is worthless.
#
# In:  results/foldseek_hits.m8, results/seq_hits.m8, results/clusters.tsv
# Out: results/hits_masked.parquet   surviving hits + a mask_reason column
#
# Keep mask_reason. Being able to show why a hit was removed is what makes the
# benchmark defensible.
