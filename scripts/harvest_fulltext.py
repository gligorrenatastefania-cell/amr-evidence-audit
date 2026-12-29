"""Find, for every KPC allele, the papers that mention it, and keep the open-access full texts."""
import csv, json, pathlib, time, urllib.parse, urllib.request
ROOT = pathlib.Path(__file__).resolve().parents[1]
FT = ROOT / "out" / "fulltext"; FT.mkdir(parents=True, exist_ok=True)
REST = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
UA = {"User-Agent": "blvar-research/1.0"}

def get(url, tries=3, binary=False):
    for k in range(tries):
        try:
            data = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=90).read()
            return data if binary else data.decode("utf-8", "replace")
        except Exception:
            time.sleep(2 * (k + 1))
    return b"" if binary else ""

alleles = sorted({r["allele"] for r in csv.DictReader(open(ROOT / "out" / "kpc_aligned.csv"))})
index, oa = {}, {}
for i, allele in enumerate(alleles):
    query = urllib.parse.quote(f'"{allele}"')
    page = get(f"{REST}search?query={query}&format=json&pageSize=25&resultType=core")
    if not page:
        continue
    try:
        results = json.loads(page)["resultList"]["result"]
    except Exception:
        continue
    hits = []
    for r in results:
        pmcid = r.get("pmcid")
        hits.append({"pmid": r.get("pmid"), "pmcid": pmcid, "year": r.get("pubYear"),
                     "oa": r.get("isOpenAccess") == "Y", "title": r.get("title")})
        if pmcid and r.get("isOpenAccess") == "Y":
            oa[pmcid] = True
    index[allele] = hits
    time.sleep(0.3)
    if (i + 1) % 50 == 0:
        print(f"searched {i+1}/{len(alleles)}, {len(oa)} open-access papers so far", flush=True)
json.dump(index, open(ROOT / "out" / "europepmc_index.json", "w"))
print(f"{sum(1 for v in index.values() if v)} alleles with hits, {len(oa)} open-access papers")

fetched = 0
for pmcid in sorted(oa):
    path = FT / f"{pmcid}.xml"
    if path.exists():
        continue
    body = get(f"{REST}{pmcid}/fullTextXML", binary=True)
    if body and b"<article" in body[:4000]:
        path.write_bytes(body); fetched += 1
    time.sleep(0.3)
    if fetched % 100 == 0 and fetched:
        print(f"fetched {fetched} full texts", flush=True)
print(f"full texts stored: {len(list(FT.glob('*.xml')))}")
