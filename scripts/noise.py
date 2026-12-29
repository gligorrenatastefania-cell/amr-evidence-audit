"""How much do papers disagree with each other, for the same variant in the same host?"""
import collections
import csv
import math
import pathlib
import statistics as st
rows = list(csv.DictReader(open(pathlib.Path(__file__).resolve().parents[1] / "out" / "mic_candidates.csv")))
def num(v):
    v = v.replace(" ", "").replace(",", ".").lstrip("><≥≤=").split("/")[0]
    try: return math.log2(float(v))
    except ValueError: return None
DRUGS = ["meropenem", "ceftazidime-avibactam", "ceftazidime", "cefiderocol",
         "cefepime", "imipenem", "meropenem-vaborbactam", "imipenem-relebactam",
         "cefepime-taniborbactam", "aztreonam"]
print("Between-paper disagreement vs between-variant spread, E. coli cloned, log2 mg/L\n")
for drug in DRUGS:
    sel = [r for r in rows if r["drug"] == drug and r["background"] == "cloned"
           and r["host"] == "E. coli" and num(r["value"]) is not None]
    per = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in sel: per[r["allele"]][r["pmcid"]].append(num(r["value"]))
    spreads = []
    for allele, papers in per.items():
        meds = [st.median(v) for v in papers.values()]
        if len(meds) > 1: spreads.append(max(meds) - min(meds))
    allele_med = [st.median([x for v in p.values() for x in v]) for p in per.values()]
    print(f"{drug:<22} alleles {len(per):>3}  multi-paper {len(spreads):>3}  "
          f"median between-paper spread {st.median(spreads) if spreads else float('nan'):.1f}  "
          f"SD across alleles {st.pstdev(allele_med):.1f}")
