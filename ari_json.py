from sklearn.metrics import adjusted_rand_score
import json

json_fname = input()

with open(json_fname) as f:
    result = json.load(f)

true_labels = list(map(int, result['instance']['dataset']['meta']['cluster_id'].split()))
pred_labels = [-1] * len(true_labels)
for cluster_idx, cluster in enumerate(result['clusters']):
    for pt_idx in cluster:
        pred_labels[pt_idx] = cluster_idx

ari = adjusted_rand_score(true_labels, pred_labels)
print(f"ARI: {ari}")
