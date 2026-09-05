# Step 2 — Cluster similar proteins.                            Owner: Role 1
#
# Groups the reference by sequence similarity so step 5 knows what counts as a
# close relative of a query.
#
# In:  resources/proteome.fasta
# Out: results/clusters.tsv        accession, cluster_id
#
# Thresholds come from config: cluster.min_seq_id, cluster.coverage

# rule cluster_reference:
#     input:
#         "resources/proteome.fasta",
#     output:
#         "results/clusters.tsv",
#     params:
#         min_seq_id=config["cluster"]["min_seq_id"],
#         coverage=config["cluster"]["coverage"],
#     threads: config["threads"]
#     conda:
#         "../envs/environment.yaml"
#     shell:
#         "mmseqs easy-cluster {input} results/mmseqs tmp "
#         "--min-seq-id {params.min_seq_id} -c {params.coverage} --threads {threads}"
