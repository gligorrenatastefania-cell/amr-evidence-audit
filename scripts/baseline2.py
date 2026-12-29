"""The hotspot rule, on properly aligned variants."""
import csv, pathlib, re, collections
ROOT = pathlib.Path(__file__).resolve().parents[1]
rows = {r["allele"]: r for r in csv.DictReader(open(ROOT / "out" / "kpc_aligned.csv"))}
labels = {r["allele"]: int(r["label"])
          for r in csv.DictReader(open(ROOT / "labels" / "kpc_cza.csv")) if r["allele"]}

OMEGA = range(162, 180)     # Omega loop (Ambler 164-182): D179Y and neighbours
LOOP240 = range(238, 245)   # the 240s: T243, the GT deletion of KPC-14
LOOP270 = range(255, 278)   # the 270 loop, where the duplications land

def positions(row):
    return [int(re.search(r"\d+", s).group()) for s in row["subs"].split(";") if s]

def insertions(row):
    return [int(p) for p in row["ins_after"].split(";") if p]

def flags(row):
    sub = positions(row); ins = insertions(row)
    return {
        "omega_sub": any(p in OMEGA for p in sub),
        "240_sub": any(p in LOOP240 for p in sub),
        "270_sub": any(p in LOOP270 for p in sub),
        "insertion": bool(ins),
        "deletion": bool(row["dels"]),
    }

groups = collections.defaultdict(list)
identical = []
for allele, row in rows.items():
    if row["n_subs"] == "0" and not row["ins_after"] and not row["dels"]:
        identical.append(allele)          # same protein as KPC-2
        continue
    group = {1: "escaper", 0: "susceptible"}.get(labels.get(allele), "unlabelled")
    groups[group].append((allele, flags(row)))

print(f"{len(identical)} alleles encode the KPC-2 protein exactly "
      f"(silent nucleotide variants) - of them, labelled escapers: "
      f"{[a for a in identical if labels.get(a) == 1] or 'none'}")
print(f"{len(groups['escaper'])} escapers, {len(groups['susceptible'])} susceptible, "
      f"{len(groups['unlabelled'])} unlabelled\n")

print(f"{'rule':<14}{'escaper':>16}{'unlabelled':>16}")
for key in ["omega_sub", "240_sub", "270_sub", "insertion", "deletion", "any"]:
    line = f"{key:<14}"
    for group in ("escaper", "unlabelled"):
        items = groups[group]
        hit = sum(1 for _, f in items if (any(f.values()) if key == "any" else f[key]))
        line += f"{hit:>8} ({100*hit/len(items):4.0f}%)"
    print(line)

tp = sum(1 for _, f in groups["escaper"] if any(f.values()))
fp = sum(1 for _, f in groups["unlabelled"] if any(f.values()))
print(f"\n'any hotspot': catches {tp}/{len(groups['escaper'])} escapers "
      f"({100*tp/len(groups['escaper']):.0f}%) and flags {fp}/{len(groups['unlabelled'])} "
      f"unlabelled alleles ({100*fp/len(groups['unlabelled']):.0f}%)")
print("missed escapers:", ", ".join(a for a, f in groups["escaper"] if not any(f.values())) or "none")
print("flagged susceptible references:",
      ", ".join(a for a, f in groups["susceptible"] if any(f.values())) or "none")
