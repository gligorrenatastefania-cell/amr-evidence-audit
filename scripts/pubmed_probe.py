"""Probe: how many KPC/NDM variants have PubMed records, and do abstracts carry MICs?"""
import json, re, time, urllib.parse, urllib.request, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
meta = json.load(open(ROOT / "data" / "alleles_meta.json"))
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
UA = {"User-Agent": "blvar-research/1.0"}

def esearch(term):
    url = E + "esearch.fcgi?db=pubmed&retmax=5&retmode=json&term=" + urllib.parse.quote(term)
    d = json.loads(urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60).read())
    return int(d["esearchresult"]["count"]), d["esearchresult"]["idlist"]

def abstracts(ids):
    url = E + "efetch.fcgi?db=pubmed&retmode=xml&id=" + ",".join(ids)
    return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=90).read().decode()

alleles = sorted({v["allele"] for v in meta.values()
                  if v["family"] in ("blaKPC", "blaNDM") and v["allele"]})
print(len(alleles), "KPC/NDM alleles in catalogue")
hits = 0; withmic = 0; probe = alleles[:40]
for a in probe:
    name = a.replace("bla", "")
    cnt, ids = esearch(f'"{name}"[tiab] AND (beta-lactamase[tiab] OR lactamase[tiab])')
    tag = ""
    if cnt and ids:
        hits += 1
        xml = abstracts(ids[:2])
        if re.search(r"MIC[s]?\b[^.]{0,120}?\d", xml) or "minimum inhibitory" in xml.lower():
            withmic += 1; tag = " MIC-in-abstract"
    print(f"{name}: {cnt} papers{tag}")
    time.sleep(0.4)
print(f"\nof {len(probe)} probed: {hits} with >=1 paper, {withmic} with MIC wording in abstract")
