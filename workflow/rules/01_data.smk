##### Step 1 - Get the data #####

### Owner: Role 1 ###

### Outputs ###

# resources/proteome.fasta
# resources/labels.tsv
# resources/models_meta.tsv
# resources/models/*.cif

### Notes ###

# download only, we never run alphafold
# labels.tsv keeps the GO evidence codes so we can split experimental from IEA
# accessions come from config, right now that is the twelve protein dev set
# models/ is deliberately not an output, snakemake wipes directory outputs
# before a rule runs and that would throw away the download cache
# models_meta.tsv is the tracked record of what actually came down


rule fetch_data:
    output:
        fasta="resources/proteome.fasta",
        labels="resources/labels.tsv",
        meta="resources/models_meta.tsv",
    params:
        accs=" ".join(config["dev_set"]),
    conda:
        "../envs/environment.yaml"
    shell:
        "python workflow/scripts/fetch_data.py "
        "--accessions {params.accs} "
        "--outdir resources"
