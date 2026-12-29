"""Write the audit sample to a file a reviewer can check against the papers.

For every sampled value it prints the allele, the drug, the value, the column
header the extractor actually used, and a link to the paper, so that the
mapping can be checked without any of the downloaded files.
"""
import csv, pathlib, random, re, sys, xml.etree.ElementTree as ET

ROOT = pathlib.Path(__file__).resolve().parents[1]
N = int(sys.argv[1]) if len(sys.argv) > 1 else 55
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 11
ALLELE = re.compile(r"KPC-\d+", re.I)


def text_of(node) -> str:
    return re.sub(r"\s+", " ", "".join(node.itertext())).strip()


def row_of(pmcid: str, allele: str, value: str) -> str:
    """Find the table row the value sits in, to show it beside the value."""
    path = ROOT / "out" / "fulltext" / f"{pmcid}.xml"
    if not path.exists():
        return ""
    root = ET.fromstring(path.read_bytes())
    for table in root.iter("table"):
        for tr in table.iter("tr"):
            cells = [text_of(c) for c in tr.iter() if c.tag in ("td", "th")]
            if any(c.strip() == value for c in cells) and \
               any(allele.upper() == (ALLELE.search(c).group().upper()
                                      if ALLELE.search(c) else "") for c in cells):
                return " | ".join(cells[:12])
    return ""


def main() -> None:
    rows = list(csv.DictReader(open(ROOT / "out" / "mic_candidates.csv")))
    random.seed(SEED)
    out = ROOT / "results" / "audit_sample.txt"
    with out.open("w") as handle:
        handle.write(f"Audit sample: {N} values drawn at random (seed {SEED}) from "
                     f"{len(rows)} extracted values.\n"
                     "Check that the column header names the drug in the drug column,\n"
                     "and that the value appears in that row of that table in the paper.\n\n")
        for r in random.sample(rows, N):
            handle.write(f"{r['allele']}  {r['drug']} = {r['value']}  "
                         f"({r['host']}, {r['background']}, from {r['source']})\n")
            handle.write(f"    paper   https://pmc.ncbi.nlm.nih.gov/articles/{r['pmcid']}/\n")
            if r["source"] == "table":
                handle.write(f"    column  {r['column']}\n")
                row = row_of(r["pmcid"], r["allele"], r["value"])
                if row:
                    handle.write(f"    row     {row}\n")
                handle.write(f"    table   {r['context'][:150]}\n")
            else:
                handle.write(f"    sentence {r['context'][:300]}\n")
            handle.write("\n")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
