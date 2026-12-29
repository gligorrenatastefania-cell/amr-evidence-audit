"""Align every KPC allele to KPC-2 and record substitutions and true indels.

Comparing lengths is not enough: several catalogued proteins start at a
different methionine, which looks like an indel but is annotation, not biology.
A global alignment separates the two.
"""
import csv, json, pathlib, re
from Bio import Align
ROOT = pathlib.Path(__file__).resolve().parents[1]

def read_fasta(path):
    seqs, acc, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if acc: seqs[acc] = "".join(buf)
            acc = line[1:].split()[0]; buf = []
        else: buf.append(line.strip())
    if acc: seqs[acc] = "".join(buf)
    return seqs

meta = json.load(open(ROOT / "data" / "alleles_meta.json"))
seqs = read_fasta(ROOT / "data" / "alleles.faa")
alleles = {m["allele"].replace("bla", ""): seqs[a]
           for a, m in meta.items() if a in seqs and m["family"] == "blaKPC"}
ref = alleles["KPC-2"]

aligner = Align.PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1,
                                substitution_matrix=Align.substitution_matrices.load("BLOSUM62"))
# A protein that simply starts at another methionine must not be charged for it.
aligner.end_gap_score = 0.0

def describe(alt):
    alignment = aligner.align(ref, alt)[0]
    a, b = alignment[0], alignment[1]
    subs, ins, dels, ref_pos = [], [], [], 0
    for x, y in zip(a, b):
        if x != "-":
            ref_pos += 1
        if x == "-":
            ins.append(ref_pos)                 # inserted after this reference residue
        elif y == "-":
            dels.append(f"{x}{ref_pos}del")
        elif x != y:
            subs.append(f"{x}{ref_pos}{y}")
    return subs, ins, dels

rows = []
for allele, seq in sorted(alleles.items()):
    subs, ins, dels = describe(seq)
    rows.append({
        "allele": allele,
        "n_subs": len(subs), "subs": ";".join(subs),
        "n_ins": len(ins), "ins_after": ";".join(map(str, sorted(set(ins)))),
        "dels": ";".join(dels),
        "pubmed": int(bool(next(m["pubmed"] for m in meta.values()
                                if m["allele"].replace("bla", "") == allele))),
    })
with open(ROOT / "out" / "kpc_aligned.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

import collections
print(f"{len(rows)} KPC alleles aligned to KPC-2 ({len(ref)} aa)")
print("substitution count:", dict(sorted(collections.Counter(r['n_subs'] for r in rows).items())))
print("alleles with an insertion:", sum(1 for r in rows if r["n_ins"]),
      "| with a deletion:", sum(1 for r in rows if r["dels"]))
pos = collections.Counter()
for r in rows:
    for s in r["subs"].split(";"):
        if s: pos[int(re.search(r"\d+", s).group())] += 1
print("most-substituted positions:", pos.most_common(10))
insp = collections.Counter()
for r in rows:
    for p in r["ins_after"].split(";"):
        if p: insp[int(p)] += 1
print("insertion points:", insp.most_common(10))
