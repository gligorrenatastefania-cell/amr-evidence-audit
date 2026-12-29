"""Automatic checks over EVERY extracted value, not only the hand-audited sample.

Hand auditing can cover a percent or two of a corpus this size. These checks
cover all of it, and each one encodes a mistake that an earlier version of the
extractor actually made.
"""

from __future__ import annotations

import collections
import csv
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from kpcvar.intervals import parse_interval

# A column header naming an inhibitor must not be filed under a single agent.
INHIBITOR = re.compile(
    r"(^|[^a-z])(avibactam|avi|taniborbactam|tan|vaborbactam|vab|vbr|relebactam|rel|"
    r"tazobactam|tazo|zidebactam|c/a|f/t|i/r|m/v)([^a-z]|$)", re.I)
SINGLE = {"ceftazidime", "cefepime", "meropenem", "imipenem", "ertapenem",
          "aztreonam", "cefiderocol"}
# Plausible range per drug, in mg/L, from the published breakpoint tables and
# the highest concentrations panels report.
RANGE = {"meropenem": (0.002, 1024), "imipenem": (0.002, 1024),
         "ertapenem": (0.002, 512), "ceftazidime": (0.015, 2048),
         "ceftazidime-avibactam": (0.015, 1024), "cefepime": (0.015, 2048),
         "cefiderocol": (0.002, 512), "aztreonam": (0.015, 2048)}


def main() -> None:
    rows = list(csv.DictReader(open(ROOT / "out" / "mic_candidates.csv")))
    flags: dict[str, list[dict]] = collections.defaultdict(list)
    seen = collections.Counter()

    for row in rows:
        interval = parse_interval(row["value"])
        if interval is None:
            flags["unparseable value"].append(row)
            continue
        if row["source"] == "table":
            if not row["column"].strip():
                flags["no column header recorded"].append(row)
            elif row["drug"] in SINGLE and INHIBITOR.search(row["column"]):
                flags["single agent under an inhibitor column"].append(row)
        low, high = RANGE.get(row["drug"], (0.001, 4096))
        import math
        value = 2 ** (interval[0] if interval[1] == math.inf else interval[1]
                      if interval[0] == -math.inf else interval[0])
        if not low <= value <= high:
            flags["outside the plausible range for the drug"].append(row)
        seen[(row["allele"], row["drug"], row["value"], row["pmcid"])] += 1

    repeated = {k: c for k, c in seen.items() if c > 1}

    print(f"{len(rows)} values checked\n")
    for name in sorted(flags):
        hits = flags[name]
        print(f"  {name}: {len(hits)} ({100 * len(hits) / len(rows):.2f}%)")
        for row in hits[:4]:
            print(f"      {row['allele']} {row['drug']} = {row['value']} "
                  f"col='{row['column'][:34]}' {row['pmcid']}")
    print(f"\n  same value repeated within one paper: {len(repeated)} combinations "
          f"({sum(repeated.values()) - len(repeated)} redundant rows)")
    print("  (a variant measured in two panels of the same paper is legitimate; "
          "this is reported so it is not mistaken for independent evidence)")

    papers = collections.Counter(r["pmcid"] for r in rows)
    top = papers.most_common(3)
    print(f"\n  {len(papers)} papers; the three largest supply "
          f"{100 * sum(c for _, c in top) / len(rows):.1f}% of all values "
          f"({', '.join(f'{p} {c}' for p, c in top)})")
    hosts = collections.Counter(r["host"] for r in rows)
    print(f"  host stated for {100 * (1 - hosts['unstated'] / len(rows)):.1f}% of values; "
          f"{hosts['unstated']} say nothing about the host")
    censored = sum(1 for r in rows if any(s in r["value"] for s in "><≥≤"))
    print(f"  {censored} values ({100 * censored / len(rows):.1f}%) are bounds, "
          f"not point measurements")


if __name__ == "__main__":
    main()
