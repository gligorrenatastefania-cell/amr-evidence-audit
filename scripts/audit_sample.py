"""Print a random sample of extracted values with the row and header they came from."""
import csv, pathlib, random, re, sys, xml.etree.ElementTree as ET
ROOT = pathlib.Path(__file__).resolve().parents[1]
N = int(sys.argv[1]) if len(sys.argv) > 1 else 50
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 11
ALLELE = re.compile(r"KPC-\d+", re.I)

def tx(node): return re.sub(r"\s+", " ", "".join(node.itertext())).strip()

rows = list(csv.DictReader(open(ROOT / "out" / "mic_candidates.csv")))
random.seed(SEED)
sample = random.sample(rows, N)
by_paper = {}
for r in sample:
    by_paper.setdefault(r["pmcid"], []).append(r)

for pmcid, items in by_paper.items():
    path = ROOT / "out" / "fulltext" / f"{pmcid}.xml"
    root = ET.fromstring(path.read_bytes()) if path.exists() else None
    for r in items:
        print(f"### {r['allele']} | {r['drug']} = {r['value']} | {r['host']}/{r['background']} "
              f"| {r['source']} | {pmcid}")
        if r["source"] == "text":
            print(f"    TEXT: {r['context'][:280]}")
            continue
        if root is None:
            print("    (full text missing)"); continue
        hit = False
        for wrap in root.iter("table-wrap"):
            for table in wrap.iter("table"):
                grid = [[tx(c) for c in tr.iter() if c.tag in ("td", "th")] for tr in table.iter("tr")]
                grid = [g for g in grid if g]
                for row in grid:
                    if any(r["value"] == cell.strip() for cell in row) and \
                       any(ALLELE.search(cell) for cell in row):
                        print(f"    HEADERS: {grid[0][:9]}")
                        if len(grid) > 1 and not any(ALLELE.search(c) for c in grid[1]):
                            print(f"    HEADER2: {grid[1][:9]}")
                        print(f"    ROW    : {row[:9]}")
                        hit = True
                        break
                if hit: break
            if hit: break
        if not hit:
            print(f"    (row not relocated) context: {r['context'][:120]}")
    print()
