"""Is the ceftazidime gain real? Paired test of per-variant errors, hand vs median."""
import pathlib, sys
import numpy as np
from scipy import stats
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import LeaveOneOut
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

ROOT = pathlib.Path(__file__).resolve().parents[1]
src = (ROOT / "scripts" / "model.py").read_text().split("def main()")[0]
ns: dict = {"__file__": str(ROOT / "scripts" / "model.py")}
exec(compile(src, "model_shared", "exec"), ns)

DRUG = sys.argv[1] if len(sys.argv) > 1 else "ceftazidime"
KIND = sys.argv[2] if len(sys.argv) > 2 else "hand"
y_by_allele = ns["targets"](DRUG, "cloned")
variants = ns["variant_table"]()
alleles = sorted(a for a in y_by_allele if a in variants)
y = np.array([y_by_allele[a] for a in alleles])
if KIND == "hand":
    keys = sorted(ns["featurise"](variants[alleles[0]]))
    X = np.array([[ns["featurise"](variants[a])[k] for k in keys] for a in alleles])
else:
    from sklearn.decomposition import PCA
    store = np.load(ROOT / "out" / "embeddings.npz", allow_pickle=True)
    index = {n: i for i, n in enumerate(list(store["names"]))}
    alleles = [a for a in alleles if a in index]
    y = np.array([y_by_allele[a] for a in alleles])
    X = np.array([store[KIND][index[a]] for a in alleles])

pred_model, pred_median = np.zeros(len(y)), np.zeros(len(y))
for train, test in LeaveOneOut().split(X):
    steps = [StandardScaler()]
    if KIND != "hand":
        from sklearn.decomposition import PCA
        steps.append(PCA(n_components=10, random_state=0))
    model = make_pipeline(*steps, RidgeCV(alphas=np.logspace(-2, 4, 25)))
    model.fit(X[train], y[train])
    pred_model[test] = model.predict(X[test])
    pred_median[test] = np.median(y[train])

e_model, e_median = np.abs(pred_model - y), np.abs(pred_median - y)
better = int((e_model < e_median).sum())
worse = int((e_model > e_median).sum())
w = stats.wilcoxon(e_model, e_median)
boot = [np.mean(np.random.choice(e_median - e_model, len(y), replace=True))
        for _ in range(10000)]
low, high = np.percentile(boot, [2.5, 97.5])
print(f"{DRUG}, {KIND} features, {len(y)} variants")
print(f"  MAE model {e_model.mean():.2f}  median {e_median.mean():.2f}")
print(f"  model closer on {better} variants, worse on {worse}")
print(f"  gain {np.mean(e_median - e_model):.2f} log2 [{low:.2f}, {high:.2f}] (bootstrap 95%)")
print(f"  Wilcoxon p = {w.pvalue:.4f}")
