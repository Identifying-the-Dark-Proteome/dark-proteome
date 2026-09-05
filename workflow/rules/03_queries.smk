##### Step 3 - Build the query set #####

### Owner: Role 1 ###

### Inputs ###

# resources/labels.tsv
# results/clusters.tsv

### Outputs ###

# results/queries.tsv
# results/truth_labels.tsv
# reports/metrics/manifest.tsv

### Notes ###

# queries.tsv has the dev/test split and the sequence dark flag
# truth labels are held back, nothing upstream of step 7 reads them
# manifest.tsv is the md5 of the frozen files, this one is committed
# once these exist they are frozen, rebuilding them changes every result
