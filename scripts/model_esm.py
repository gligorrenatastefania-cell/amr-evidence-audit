"""The same test, with protein-language-model features instead of hand-built ones.

Three feature sets are compared on exactly the same variants and the same
leave-one-out split, against the same two baselines, so the only thing that
changes is how the variant is described:

  hand     the loops and positions someone drew by hand
  esm      the mean language-model representation of the whole chain
  delta    that representation minus KPC-2's, which describes the change
           rather than the protein
"""

from __future__ import annotations

import collections
import csv
import pathlib
import re
import statistics
import sys

import numpy as np
from sklearn.decomposition import PCA
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import LeaveOneOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = pathlib.Path(__file__).resolve().parents[1]
src = (ROOT / "scripts" / "model.py").read_text().split("def main()")[0]
ns: dict = {"__file__": str(ROOT / "scripts" / "model.py")}
exec(compile(src, "model_shared", "exec"), ns)

DRUG = sys.argv[1] if len(sys.argv) > 1 else "meropenem"
BACKGROUND = sys.argv[2] if len(sys.argv) > 2 else "cloned"


def main() -> None:
    y_by_allele = ns["targets"](DRUG, BACKGROUND)
    variants = ns["variant_table"]()
    store = np.load(ROOT / "out" / "embeddings.npz", allow_pickle=True)
    names = list(store["names"])
    index = {name: i for i, name in enumerate(names)}

    alleles = sorted(a for a in y_by_allele if a in variants and a in index)
    y = np.array([y_by_allele[a] for a in alleles])
    print(f"{DRUG}, {BACKGROUND} background: {len(alleles)} variants, "
          f"target {np.median(y):.1f} [{y.min():.1f}, {y.max():.1f}] log2 mg/L")
    if len(alleles) < 15:
        print("too few to compare"); return

    hand_names = sorted(ns["featurise"](variants[alleles[0]]))
    features = {
        "hand": np.array([[ns["featurise"](variants[a])[k] for k in hand_names] for a in alleles]),
        "esm": np.array([store["mean"][index[a]] for a in alleles]),
        "delta": np.array([store["delta"][index[a]] for a in alleles]),
    }

    def run(X: np.ndarray, components: int | None) -> np.ndarray:
        prediction = np.zeros(len(y))
        for train, test in LeaveOneOut().split(X):
            steps = [StandardScaler()]
            if components:
                steps.append(PCA(n_components=min(components, len(train) - 1, X.shape[1])))
            steps.append(RidgeCV(alphas=np.logspace(-2, 4, 25)))
            model = make_pipeline(*steps).fit(X[train], y[train])
            prediction[test] = model.predict(X[test])
        return prediction

    constant = np.zeros(len(y))
    for train, test in LeaveOneOut().split(y):
        constant[test] = np.median(y[train])

    print(f"\nleave-one-out, log2 mg/L ({len(alleles)} variants)")
    print(f"{'features':<22}{'MAE':>7}{'within 1 dilution':>20}")
    rows = [("median baseline", constant)]
    rows.append(("hand-built", run(features["hand"], None)))
    for name in ("esm", "delta"):
        for components in (5, 10, 20):
            rows.append((f"{name}, {components} components", run(features[name], components)))
    for label, prediction in rows:
        mae = float(np.mean(np.abs(prediction - y)))
        hit = 100 * float(np.mean(np.abs(prediction - y) <= 1))
        print(f"{label:<22}{mae:>7.2f}{hit:>19.0f}%")


if __name__ == "__main__":
    main()
