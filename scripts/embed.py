"""Embed every KPC allele with a protein language model.

The hand-built features say only which loop a mutation falls in. A protein
language model reads the whole chain, so a substitution is described by the
context it sits in rather than by a window someone drew by hand. Two
representations are stored per allele: the mean over residues, and the
difference from KPC-2 at the mutated positions, which is the one that carries
what changed rather than what the protein is.
"""

from __future__ import annotations

import json
import pathlib

import numpy as np
import torch
from transformers import AutoModel, AutoTokenizer

ROOT = pathlib.Path(__file__).resolve().parents[1]
MODEL = "facebook/esm2_t12_35M_UR50D"
OUT = ROOT / "out" / "embeddings.npz"


def read_fasta(path: pathlib.Path) -> dict[str, str]:
    seqs, acc, buf = {}, None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if acc:
                seqs[acc] = "".join(buf)
            acc, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if acc:
        seqs[acc] = "".join(buf)
    return seqs


def main() -> None:
    meta = json.loads((ROOT / "data" / "alleles_meta.json").read_text())
    seqs = read_fasta(ROOT / "data" / "alleles.faa")
    alleles = {m["allele"].replace("bla", ""): seqs[a]
               for a, m in meta.items() if a in seqs and m["family"] == "blaKPC"}
    print(f"{len(alleles)} KPC alleles to embed with {MODEL}")

    tokenizer = AutoTokenizer.from_pretrained(MODEL)
    model = AutoModel.from_pretrained(MODEL).eval()
    torch.set_num_threads(4)

    names, means = [], []
    with torch.no_grad():
        for i, (allele, seq) in enumerate(sorted(alleles.items())):
            tokens = tokenizer(seq, return_tensors="pt")
            hidden = model(**tokens).last_hidden_state[0, 1:-1]   # drop BOS/EOS
            names.append(allele)
            means.append(hidden.mean(0).numpy())
            if (i + 1) % 50 == 0:
                print(f"  {i+1}/{len(alleles)}", flush=True)

    matrix = np.vstack(means)
    reference = matrix[names.index("KPC-2")]
    np.savez(OUT, names=np.array(names), mean=matrix, delta=matrix - reference)
    print(f"wrote {OUT.name}: {matrix.shape[0]} alleles x {matrix.shape[1]} dimensions")


if __name__ == "__main__":
    main()
