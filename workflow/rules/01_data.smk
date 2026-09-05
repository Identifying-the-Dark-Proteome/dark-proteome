# Step 1 — Get the data.                                        Owner: Role 1
#
# Produces (all under resources/, none of it committed):
#   proteome.fasta          UniProt accession as the record ID
#   labels.tsv              accession, go_terms, go_evidence, ec, pfam
#   models/{acc}.cif        one AlphaFold model per accession
#   models_meta.tsv         accession, mean_plddt, length
#
# Downloads only. We never run AlphaFold.

# rule fetch_swissprot:
#     output:
#         fasta="resources/proteome.fasta",
#         labels="resources/labels.tsv",
#     params:
#         release=config["reference"]["uniprot_release"],
#         taxon=config["reference"]["taxon"],
#     conda:
#         "../envs/environment.yaml"
#     script:
#         "../scripts/fetch_swissprot.py"
