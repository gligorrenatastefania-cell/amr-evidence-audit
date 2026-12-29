"""Does the known-hotspot rule already separate the avibactam escapers?"""
import csv, pathlib, re, collections
ROOT = pathlib.Path(__file__).resolve().parents[1]
subs = {r["allele"].replace("bla", ""): r
        for r in csv.DictReader(open(ROOT / "out" / "allele_substitutions.csv"))
        if r["family"] == "blaKPC"}
labels = {r["allele"]: int(r["label"])
          for r in csv.DictReader(open(ROOT / "labels" / "kpc_cza.csv")) if r["allele"]}

# Sequence positions in the 293-aa KPC-2 protein. The literature numbers these
# in Ambler coordinates, one higher here, so each window is given a residue of
# slack on both sides.
OMEGA = range(163, 182)      # the Omega loop, where D179Y sits
LOOP240 = range(238, 246)    # the 240s, T243 and the GT deletion of KPC-14
LOOP270 = range(265, 280)    # the 270 loop, where the insertions land

def flags(row):
    positions = [int(re.search(r"\d+", s).group()) for s in row["subs"].split(";") if s]
    return {
        "omega": any(p in OMEGA for p in positions),
        "loop240": any(p in LOOP240 for p in positions),
        "loop270": any(p in LOOP270 for p in positions),
        "length_change": bool(row["indel"]),
    }

groups = collections.defaultdict(list)
for allele, row in subs.items():
    group = {1: "escaper", 0: "susceptible"}.get(labels.get(allele), "unlabelled")
    groups[group].append((allele, flags(row)))

print(f"{len(groups['escaper'])} escapers, {len(groups['susceptible'])} susceptible, "
      f"{len(groups['unlabelled'])} unlabelled alleles\n")
keys = ["omega", "loop240", "loop270", "length_change"]
print(f"{'rule':<16}" + "".join(f"{g:>14}" for g in ("escaper", "unlabelled")))
for key in keys + ["any"]:
    line = f"{key:<16}"
    for group in ("escaper", "unlabelled"):
        items = groups[group]
        hit = sum(1 for _, f in items if (any(f.values()) if key == "any" else f[key]))
        line += f"{hit:>7} ({100*hit/len(items):4.0f}%)"
    print(line)

# What the rule would do as a screening test, if every unlabelled allele were
# truly susceptible (the pessimistic reading) .
tp = sum(1 for _, f in groups["escaper"] if any(f.values()))
fp = sum(1 for _, f in groups["unlabelled"] if any(f.values()))
print(f"\nrule 'any hotspot': sensitivity {tp}/{len(groups['escaper'])} = "
      f"{100*tp/len(groups['escaper']):.0f}%, flags {fp}/{len(groups['unlabelled'])} "
      f"= {100*fp/len(groups['unlabelled']):.0f}% of the unlabelled alleles")
missed = [a for a, f in groups["escaper"] if not any(f.values())]
print("escapers the rule misses:", ", ".join(sorted(missed)) or "none")
print("susceptible references flagged:",
      ", ".join(a for a, f in groups["susceptible"] if any(f.values())) or "none")
