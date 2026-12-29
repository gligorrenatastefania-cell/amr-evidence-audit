"""Describe every catalogued KPC/NDM/VIM/IMP allele as substitutions from its reference."""
import json, pathlib, collections, re
ROOT = pathlib.Path(__file__).resolve().parents[1]
meta = json.load(open(ROOT / "data" / "alleles_meta.json"))

def read_fasta(path):
    seqs, acc, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if acc: seqs[acc] = "".join(buf)
            acc = line[1:].split()[0]; buf = []
        else: buf.append(line.strip())
    if acc: seqs[acc] = "".join(buf)
    return seqs

seqs = read_fasta(ROOT / "data" / "alleles.faa")
by_allele = {}
for acc, m in meta.items():
    if acc in seqs: by_allele[m["allele"]] = (seqs[acc], m)
print(f"{len(by_allele)} alleles with sequence")

REF = {"blaKPC": "blaKPC-2", "blaNDM": "blaNDM-1", "blaVIM": "blaVIM-1", "blaIMP": "blaIMP-1"}

def diff(ref, alt):
    """Substitutions when lengths match; otherwise report an indel."""
    if len(ref) == len(alt):
        return [f"{r}{i+1}{a}" for i, (r, a) in enumerate(zip(ref, alt)) if r != a], None
    return [], f"length {len(alt)} vs {len(ref)}"

rows = []
for family, refname in REF.items():
    if refname not in by_allele:
        print("missing reference", refname); continue
    ref = by_allele[refname][0]
    fam = {a: v for a, v in by_allele.items() if v[1]["family"] == family}
    lens = collections.Counter(len(v[0]) for v in fam.values())
    subs_counter = collections.Counter()
    indels = 0
    for allele, (seq, m) in sorted(fam.items()):
        subs, note = diff(ref, seq)
        if note: indels += 1
        for s in subs: subs_counter[int(re.search(r"\d+", s).group())] += 1
        rows.append({"allele": allele, "family": family, "n_subs": len(subs),
                     "subs": ";".join(subs), "indel": note or "",
                     "pubmed": bool(m["pubmed"])})
    print(f"\n{family}: {len(fam)} alleles, reference {refname} ({len(ref)} aa), "
          f"{indels} with a length change; lengths {dict(lens)}")
    print("  most-mutated positions:", subs_counter.most_common(8))

import csv
with open(ROOT / "out" / "allele_substitutions.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(f"\nwrote {len(rows)} rows; "
      f"{sum(1 for r in rows if not r['pubmed'])} alleles have no publication")
