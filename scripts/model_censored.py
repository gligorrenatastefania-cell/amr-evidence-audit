"""Predict the MIC a KPC variant confers, treating censored values as censored.

Three things separate this from the earlier model script: a measurement that is
a bound is kept as a bound, both when fitting and when scoring; the host
species is held fixed rather than pooled; and the uncertainty is resampled over
PAPERS, because a handful of papers supply a quarter of the corpus and
resampling variants pretends they are independent.
"""

from __future__ import annotations

import argparse
import collections
import csv
import math
import pathlib
import statistics
import sys

import numpy as np
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from kpcvar.intervals import combine, interval_error, is_censored, parse_interval

shared = (ROOT / "scripts" / "model.py").read_text().split("def main()")[0]
ns: dict = {"__file__": str(ROOT / "scripts" / "model.py")}
exec(compile(shared, "model_shared", "exec"), ns)


def load(drug: str, background: str, host: str):
    """Per variant: the interval its measurements support, and its papers."""
    per_allele = collections.defaultdict(list)
    papers = collections.defaultdict(collections.Counter)
    for row in csv.DictReader(open(ROOT / "out" / "mic_candidates.csv")):
        if row["drug"] != drug or row["background"] != background:
            continue
        if host != "any" and row["host"] != host:
            continue
        if row.get("derivative") == "yes":
            # A laboratory mutant of the variant is not the variant.
            continue
        interval = parse_interval(row["value"])
        if interval is None:
            continue
        per_allele[row["allele"]].append(interval)
        papers[row["allele"]][row["pmcid"]] += 1
    targets, sources = {}, {}
    for allele, intervals in per_allele.items():
        merged = combine(intervals)
        if merged is not None:
            targets[allele] = merged
            sources[allele] = papers[allele].most_common(1)[0][0]
    return targets, sources


def fit_censored(X: np.ndarray, intervals: list[tuple[float, float]],
                 components: int | None, rounds: int = 25):
    """Ridge regression fitted by EM, so a bound constrains without inventing.

    A censored target is replaced at each round by its expectation under the
    current fit, truncated to the interval the measurement asserts. An exact
    target is left alone.
    """
    steps = [StandardScaler()]
    if components:
        steps.append(PCA(n_components=components, random_state=0))
    model = make_pipeline(*steps, Ridge(alpha=10.0))

    filled = np.array([
        low if math.isinf(high) else high if math.isinf(low) else (low + high) / 2
        for low, high in intervals])
    # An open end starts one dilution beyond the bound: the panel stopped there,
    # so the true value is at least a step away more often than not.
    for i, (low, high) in enumerate(intervals):
        if math.isinf(high):
            filled[i] = low + 1.0
        elif math.isinf(low):
            filled[i] = high - 1.0

    sigma = 1.0
    for _ in range(rounds):
        model.fit(X, filled)
        mu = model.predict(X)
        residual = [filled[i] - mu[i] for i, iv in enumerate(intervals)
                    if not is_censored(iv)]
        sigma = max(float(np.std(residual)) if len(residual) > 2 else 1.0, 0.25)
        for i, (low, high) in enumerate(intervals):
            if not is_censored((low, high)):
                continue
            a = (low - mu[i]) / sigma if not math.isinf(low) else -np.inf
            b = (high - mu[i]) / sigma if not math.isinf(high) else np.inf
            filled[i] = mu[i] + sigma * stats.truncnorm.mean(a, b)
    return model


def censored_median(intervals: list[tuple[float, float]]) -> float:
    """The baseline: one number for every variant, ignoring the sequence."""
    points = [low if math.isinf(high) else high if math.isinf(low) else (low + high) / 2
              for low, high in intervals]
    return float(statistics.median(points))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("drug")
    ap.add_argument("--background", default="cloned")
    ap.add_argument("--host", default="E. coli")
    ap.add_argument("--features", default="mean", choices=["hand", "mean", "delta"])
    ap.add_argument("--components", type=int, default=10)
    args = ap.parse_args()

    targets, sources = load(args.drug, args.background, args.host)
    variants = ns["variant_table"]()
    store = np.load(ROOT / "out" / "embeddings.npz", allow_pickle=True)
    index = {name: i for i, name in enumerate(list(store["names"]))}

    alleles = sorted(a for a in targets if a in variants and a in index)
    if len(alleles) < 15:
        print(f"{args.drug}: only {len(alleles)} variants, too few"); return
    intervals = [targets[a] for a in alleles]
    censored = sum(1 for i in intervals if is_censored(i))

    if args.features == "hand":
        keys = sorted(ns["featurise"](variants[alleles[0]]))
        X = np.array([[ns["featurise"](variants[a])[k] for k in keys] for a in alleles])
        components = None
    else:
        X = np.array([store[args.features][index[a]] for a in alleles])
        components = args.components

    print(f"{args.drug}, {args.background} in {args.host}: {len(alleles)} variants, "
          f"{censored} of them censored ({100 * censored / len(alleles):.0f}%), "
          f"{len(set(sources[a] for a in alleles))} papers")

    model_error, base_error = np.zeros(len(alleles)), np.zeros(len(alleles))
    for i in range(len(alleles)):
        train = [j for j in range(len(alleles)) if j != i]
        fitted = fit_censored(X[train], [intervals[j] for j in train], components)
        model_error[i] = interval_error(float(fitted.predict(X[i:i + 1])[0]), intervals[i])
        base_error[i] = interval_error(
            censored_median([intervals[j] for j in train]), intervals[i])

    # Resample papers, not variants: the corpus is clustered by source.
    groups = collections.defaultdict(list)
    for i, allele in enumerate(alleles):
        groups[sources[allele]].append(i)
    names = list(groups)
    rng = np.random.default_rng(0)
    draws = []
    for _ in range(5000):
        picked = [i for name in rng.choice(names, len(names), replace=True)
                  for i in groups[name]]
        draws.append(base_error[picked].mean() - model_error[picked].mean())
    low, high = np.percentile(draws, [2.5, 97.5])

    print(f"  interval MAE: model {model_error.mean():.2f}  baseline {base_error.mean():.2f}")
    print(f"  exactly right (inside the interval): model "
          f"{100 * (model_error == 0).mean():.0f}%  baseline {100 * (base_error == 0).mean():.0f}%")
    print(f"  gain {base_error.mean() - model_error.mean():+.2f} log2 "
          f"[{low:+.2f}, {high:+.2f}] (95%, resampling papers)")
    exact = [i for i, iv in enumerate(intervals) if not is_censored(iv)]
    if len(exact) > 10:
        print(f"  on the {len(exact)} exact measurements only: model "
              f"{model_error[exact].mean():.2f}  baseline {base_error[exact].mean():.2f}")


if __name__ == "__main__":
    main()
