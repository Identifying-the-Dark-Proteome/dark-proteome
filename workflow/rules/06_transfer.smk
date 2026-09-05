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
