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

rule apply_mask:
    input:
        foldseek="results/foldseek_hits.m8",
        sequence="results/seq_hits.m8",
        clusters="results/clusters.tsv",
    output:
        masked="results/hits_masked.parquet",
    threads: config.get("threads", 4)
    conda:
        "../envs/environment.yaml"
    shell:
        "python workflow/scripts/apply_mask.py "
        "--config config/config.yaml "
        "--foldseek {input.foldseek} "
        "--sequence {input.sequence} "
        "--clusters {input.clusters} "
        "--outdir results"
