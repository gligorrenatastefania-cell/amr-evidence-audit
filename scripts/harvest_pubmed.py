"""Collect PubMed abstracts that mention each KPC/NDM allele."""
import json, pathlib, time, urllib.parse, urllib.request, xml.etree.ElementTree as ET
ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "out" / "abstracts"
OUT.mkdir(parents=True, exist_ok=True)
meta = json.load(open(ROOT / "data" / "alleles_meta.json"))
alleles = sorted({m["allele"] for m in meta.values() if m["family"] in ("blaKPC", "blaNDM")})
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
UA = {"User-Agent": "blvar-research/1.0"}

def fetch(url, tries=3):
    for k in range(tries):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=90).read()
        except Exception:
            time.sleep(3 * (k + 1))
    return b""

index = {}
for i, allele in enumerate(alleles):
    name = allele.replace("bla", "")
    term = f'"{name}"[tiab]'
    data = fetch(E + "esearch.fcgi?db=pubmed&retmax=20&retmode=json&term=" + urllib.parse.quote(term))
    if not data: continue
    ids = json.loads(data)["esearchresult"]["idlist"]
    index[name] = ids
    if ids:
        xml = fetch(E + "efetch.fcgi?db=pubmed&retmode=xml&id=" + ",".join(ids))
        if xml:
            (OUT / f"{name}.xml").write_bytes(xml)
    time.sleep(0.4)
    if (i + 1) % 50 == 0:
        print(f"{i+1}/{len(alleles)}", flush=True)
json.dump(index, open(ROOT / "out" / "pubmed_index.json", "w"), indent=1)
hits = {k: v for k, v in index.items() if v}
print(f"{len(hits)} of {len(index)} alleles have at least one paper; "
      f"{sum(len(v) for v in hits.values())} records")
