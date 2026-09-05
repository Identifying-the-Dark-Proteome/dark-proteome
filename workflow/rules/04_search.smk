##### Step 4 - Structures and search #####

### Owner: Role 2 ###

### Inputs ###

# results/queries.tsv
# resources/models/
# resources/proteome.fasta

### Outputs ###

# results/foldseek_hits.m8
# results/seq_hits.m8

### Notes ###

# foldseek for structure, diamond and hmmer for the baseline
# TM-score is not in the default foldseek output
# use --alignment-type 1 or add alntmscore to --format-output
# if a query has no alphafold model use foldseek prostt5, not esmfold
