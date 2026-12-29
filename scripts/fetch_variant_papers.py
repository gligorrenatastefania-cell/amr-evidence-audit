"""Fetch the open-access full texts of the papers that characterise a KPC variant.

Europe PMC holds 1,036 open-access papers that mention some KPC allele, but
most are reviews and surveillance reports that mention it in passing. The MIC
tables live in the papers whose own title names a variant, so only those are
downloaded, four at a time.
"""
import json, pathlib, re, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
ROOT = pathlib.Path(__file__).resolve().parents[1]
FT = ROOT / "out" / "fulltext"; FT.mkdir(parents=True, exist_ok=True)
REST = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
UA = {"User-Agent": "blvar-research/1.0"}
ALLELE = re.compile(r"KPC-\d+", re.I)
import sys
WIDE = "--all" in sys.argv   # every paper that mentions a variant, not only those naming it in the title

index = json.loads((ROOT / "out" / "europepmc_index.json").read_text())
wanted: dict[str, set[str]] = {}
for allele, hits in index.items():
    for hit in hits:
        if not (hit.get("oa") and hit.get("pmcid")):
            continue
        title = hit.get("title") or ""
        if WIDE or ALLELE.search(title):         # the paper is about a variant
            wanted.setdefault(hit["pmcid"], set()).add(allele)
print(f"{len(wanted)} open-access papers whose title names a KPC variant")

def fetch(pmcid: str) -> bool:
    path = FT / f"{pmcid}.xml"
    if path.exists():
        return True
    for attempt in range(3):
        try:
            body = urllib.request.urlopen(
                urllib.request.Request(f"{REST}{pmcid}/fullTextXML", headers=UA), timeout=120
            ).read()
            if body and b"<article" in body[:4000]:
                path.write_bytes(body)
                return True
            return False
        except Exception:
            time.sleep(2 * (attempt + 1))
    return False

with ThreadPoolExecutor(max_workers=6) as pool:
    done = list(pool.map(fetch, sorted(wanted)))
print(f"{sum(done)} of {len(wanted)} retrieved; {len(list(FT.glob('*.xml')))} files on disk")
json.dump({k: sorted(v) for k, v in wanted.items()},
          open(ROOT / "out" / "variant_papers.json", "w"), indent=1)
