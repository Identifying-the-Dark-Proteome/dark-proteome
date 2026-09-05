# Step 4 — Get structures and search.                           Owner: Role 2
#
# Runs the structural search and the sequence baseline over the same queries.
#
# In:  results/queries.tsv, resources/models/, resources/proteome.fasta
# Out: results/foldseek_hits.m8   query, target, evalue, bits, alntmscore
#      results/seq_hits.m8        query, target, evalue, bits, method
#
# Two things that are easy to get wrong:
#   - TM-score is not in Foldseek's default output. Use --alignment-type 1 or add
#     alntmscore to --format-output, or step 6 has nothing to score with.
#   - Structure retrieval is a download. Where AlphaFold has no model, use Foldseek's
#     ProstT5 mode rather than running ESMFold on CPU.
