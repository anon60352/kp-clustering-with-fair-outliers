from sklearn.metrics import adjusted_rand_score

fname = input()

with open(fname) as f:
    true_labels = list(map(int, f.readline().split()))
    pred_labels = list(map(int, f.readline().split()))

assert(len(true_labels) == len(pred_labels))

ari = adjusted_rand_score(true_labels, pred_labels)
print(f"ARI: {ari}")