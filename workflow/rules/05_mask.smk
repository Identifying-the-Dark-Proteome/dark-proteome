##### Step 5 - Mask self hits and close homologs #####

### Owner: Role 3 ###

### Inputs ###

# results/foldseek_hits.m8
# results/seq_hits.m8
# results/clusters.tsv

### Outputs ###

# results/hits_masked.parquet

### Notes ###

# drop the query and everything in its cluster
# same mask on both hit files or the comparison means nothing
# keep a mask_reason column so we can show why a hit was dropped
