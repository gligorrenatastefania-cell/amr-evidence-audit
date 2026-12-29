"""Does a variant keep its carbapenemase activity? First honest test.

Target: the meropenem MIC conferred by the variant, measured in a cloned
background, where the enzyme is the only thing that differs. Censored values
(">64", "<=0.5") are kept at the bound, which is conservative for a ranking.

Features: the substitutions and insertions the variant carries, as positions
and as the structural element they fall in. No allele number, because a higher
number only means a later submission and would leak the answer.

Compared against two baselines a laboratory could apply with no model at all:
the median of the training variants, and a count of known hotspot positions.
"""

from __future__ import annotations

import collections
import csv
import pathlib
import re
import statistics

import numpy as np
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import LeaveOneOut

ROOT = pathlib.Path(__file__).resolve().parents[1]

OMEGA = range(162, 180)
LOOP240 = range(238, 245)
LOOP270 = range(255, 278)
SHS_LOOP = range(128, 136)        # the 130s, SDN loop


def parse_mic(raw: str) -> float | None:
    """A value such as '>128/4' or '0.125' as log2 mg/L of the first component."""
    text = raw.replace(" ", "").replace(",", ".")
    text = re.sub(r"(mg/L|µg/ml|μg/ml|mg/l)$", "", text, flags=re.I)
    text = text.split("/")[0].lstrip("><≥≤=")
    try:
        value = float(text)
    except ValueError:
        return None
    if value <= 0:
        return None
    return float(np.log2(value))


def targets(drug: str, background: str) -> dict[str, float]:
    rows = [r for r in csv.DictReader(open(ROOT / "out" / "mic_candidates.csv"))
            if r["drug"] == drug and r["background"] == background]
    per_allele: dict[str, list[float]] = collections.defaultdict(list)
    for row in rows:
        value = parse_mic(row["value"])
        if value is not None:
            per_allele[row["allele"]].append(value)
    # Several papers report the same variant; take the median of what they report.
    return {allele: statistics.median(values) for allele, values in per_allele.items()}


def variant_table() -> dict[str, dict]:
    return {r["allele"]: r for r in csv.DictReader(open(ROOT / "out" / "kpc_aligned.csv"))}


def featurise(row: dict) -> dict[str, float]:
    subs = [int(re.search(r"\d+", s).group()) for s in row["subs"].split(";") if s]
    ins = [int(p) for p in row["ins_after"].split(";") if p]
    dels = [int(re.search(r"\d+", d).group()) for d in row["dels"].split(";") if d]
    changed = subs + ins + dels
    feats = {
        "n_subs": len(subs),
        "n_ins": len(ins),
        "n_dels": len(dels),
        "omega": sum(1 for p in changed if p in OMEGA),
        "loop240": sum(1 for p in changed if p in LOOP240),
        "loop270": sum(1 for p in changed if p in LOOP270),
        "sdn_loop": sum(1 for p in changed if p in SHS_LOOP),
        "ins_in_270": sum(1 for p in ins if p in LOOP270),
        "ins_in_omega": sum(1 for p in ins if p in OMEGA),
        "del_in_240": sum(1 for p in dels if p in LOOP240),
    }
    for position in (178, 272, 242, 168, 171):     # the positions that recur most
        feats[f"pos{position}"] = 1.0 if position in changed else 0.0
    return feats


def main() -> None:
    drug, background = "meropenem", "cloned"
    y_by_allele = targets(drug, background)
    variants = variant_table()
    alleles = sorted(a for a in y_by_allele if a in variants)
    print(f"{drug} in a {background} background: {len(alleles)} variants with a value")
    if len(alleles) < 10:
        print("too few to model"); return

    names = sorted(featurise(variants[alleles[0]]))
    X = np.array([[featurise(variants[a])[k] for k in names] for a in alleles])
    y = np.array([y_by_allele[a] for a in alleles])
    print(f"target spread: median {np.median(y):.1f}, min {y.min():.1f}, max {y.max():.1f} (log2 mg/L)")

    predictions = np.zeros(len(y))
    hotspot = np.zeros(len(y))
    constant = np.zeros(len(y))
    for train, test in LeaveOneOut().split(X):
        model = RidgeCV(alphas=np.logspace(-2, 3, 20)).fit(X[train], y[train])
        predictions[test] = model.predict(X[test])
        constant[test] = np.median(y[train])
        # The hotspot baseline: one step per element touched, scaled on the
        # training variants so that it is a fair competitor and not a constant.
        count_train = X[train][:, names.index("omega")] + X[train][:, names.index("loop270")]
        count_test = X[test][:, names.index("omega")] + X[test][:, names.index("loop270")]
        slope = np.polyfit(count_train, y[train], 1)
        hotspot[test] = np.polyval(slope, count_test)

    def mae(pred): return float(np.mean(np.abs(pred - y)))
    def within(pred, k=1.0): return float(np.mean(np.abs(pred - y) <= k))

    print("\nleave-one-out, log2 mg/L")
    print(f"{'model':<16}{'MAE':>8}{'within 1 dilution':>20}")
    for label, pred in (("median", constant), ("hotspot count", hotspot), ("ridge", predictions)):
        print(f"{label:<16}{mae(pred):>8.2f}{100*within(pred):>19.0f}%")

    order = np.argsort(-predictions)
    print("\nranked by predicted meropenem MIC (highest first), top 10:")
    for i in order[:10]:
        print(f"  {alleles[i]:<9} predicted {predictions[i]:>5.1f}  measured {y[i]:>5.1f}")


if __name__ == "__main__":
    main()
