##### Step 6 - Transfer labels #####

### What this does ###

# Transfers labels (EC, pfam, and GO terms) for the top surviving hits and attaches
# a confidence score. Annotation labels were gathered in Step 1.

### Usage ###

# workflow/scripts/transfer.py --config config/config.yaml

### Output ###

# results/predictions.parquet

### Notes ###

# Top sequence hits defined by lowest e-value, and top struture hits defined by largest alntmscore (tm-score)
# Confidence score using bit score for sequence searches and alntmscore for structure searches
# E-value from foldseek using tmalign is tm-score not acutally e-value (explains high e-values for sequence search)

import argparse
import pandas as pd

import yaml

### Helpers ###

def get_hits(file_name):
	hits = pd.read_parquet(file_name)
	return hits.groupby("query")


def get_labels(file_name):
	raw_labels = pd.read_csv(file_name, sep="\t", index_col="accession", usecols=["accession", "ec", "pfam", "go_terms"])
	labels = raw_labels.assign(
		ec=raw_labels["ec"].astype("string").str.split(";"),
		pfam=raw_labels["pfam"].astype("string").str.split(";"),
		go_terms=raw_labels["go_terms"].astype("string").str.split(";"))
	return labels


def get_all_labels(top_hits, score_by):
	all_labels = []
	for type in ["ec", "pfam", "go_terms"]:
		labels_of_type = top_hits[[score_by, type]].explode(type)
		labels_of_type["type"] = type
		labels_of_type.rename(columns={type: "prediction", score_by: "raw_score"}, inplace=True)
		labels_of_type.dropna(inplace=True)
		all_labels.append(labels_of_type)
	return pd.concat(all_labels)


# Confidence score = sum of bit or tm score for all hits with label / sum of all bit or tm scores for query
def score_labels(labels, sum_scores):
	grouped_labels = labels.groupby(["prediction", "type"], as_index=False)
	sums = grouped_labels.sum()
	scores = sums.assign(score=sums["raw_score"] / sum_scores)
	scores.drop("raw_score", axis=1, inplace=True)
	return scores


def main():
	ap = argparse.ArgumentParser(description="")
	ap.add_argument("--config", required=True)
	ap.add_argument("--hits", default="results/hits_masked.parquet")
	ap.add_argument("--labels", default="resources/reference/labels.tsv")
	ap.add_argument("--outdir", default="results")
	args = ap.parse_args()
	
	with open(args.config) as fh:
		cfg = yaml.safe_load(fh)
	num_top_hits = cfg["transfer"]["top_hits"]

	labels = get_labels(args.labels)
	all_hits = get_hits(args.hits)

	predictions_list = []
	for query, group in all_hits:
		hits_by_method = group.groupby("method")
		print(f"Query: {query}")
		label_scores_list = []
		for method, method_hits in hits_by_method:
			# find top hits
			if method == "foldseek":
				score_by = "alntmscore"
				top_hits = method_hits.nlargest(num_top_hits, score_by)
			else:
				score_by = "bits"
				top_hits = method_hits.nsmallest(num_top_hits, "evalue")

			# find labels from hits
			labeled_top_hits = pd.merge(top_hits, labels, left_on="target", right_index=True)
			all_labels = get_all_labels(labeled_top_hits, score_by)

			# score labels
			sum_scores = labeled_top_hits[score_by].sum()
			label_scores = score_labels(all_labels, sum_scores)
			label_scores["method"] = method

			label_scores_list.append(label_scores)

			print(f"{len(label_scores)} annotation labels transfered by {method}")


		query_predictions = pd.concat(label_scores_list)
		query_predictions.insert(0, "query", query)
		predictions_list.append(query_predictions)

	predictions = pd.concat(predictions_list)
	pd.DataFrame(predictions).to_parquet(args.outdir + "/predictions.parquet")

if __name__ == "__main__":
    main()
