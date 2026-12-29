"""Pull the sentences that could carry a phenotype for each allele."""
import json, pathlib, re, csv, xml.etree.ElementTree as ET
ROOT = pathlib.Path(__file__).resolve().parents[1]
DIR = ROOT / "out" / "abstracts"
DRUGS = ["ceftazidime", "avibactam", "cefiderocol", "taniborbactam", "meropenem",
         "imipenem", "ertapenem", "cefepime", "aztreonam", "relebactam", "vaborbactam",
         "zidebactam", "carbapenem", "ampicillin", "cefotaxime", "piperacillin"]
PHENO = ["mic", "resistan", "suscept", "hydroly", "kcat", "km ", "kinetic", "inhibit",
         "non-susceptible", "nonsusceptible", "efficiency"]
rows = []
for path in sorted(DIR.glob("*.xml")):
    allele = path.stem
    try: root = ET.fromstring(path.read_bytes())
    except ET.ParseError: continue
    for art in root.iter("PubmedArticle"):
        pmid = (art.findtext(".//PMID") or "").strip()
        year = (art.findtext(".//PubDate/Year") or art.findtext(".//PubDate/MedlineDate") or "")[:4]
        title = "".join(art.find(".//ArticleTitle").itertext()) if art.find(".//ArticleTitle") is not None else ""
        abstract = " ".join("".join(n.itertext()) for n in art.iter("AbstractText"))
        text = f"{title} {abstract}"
        if allele.lower() not in text.lower():
            continue
        for sentence in re.split(r"(?<=[.;])\s+", text):
            low = sentence.lower()
            if allele.lower() not in low: continue
            if any(d in low for d in DRUGS) and any(p in low for p in PHENO):
                rows.append({"allele": allele, "pmid": pmid, "year": year,
                             "sentence": sentence.strip()[:600]})
seen = set(); uniq = []
for r in rows:
    key = (r["allele"], r["sentence"][:120])
    if key in seen: continue
    seen.add(key); uniq.append(r)
with open(ROOT / "out" / "phenotype_sentences.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["allele","pmid","year","sentence"]); w.writeheader(); w.writerows(uniq)
alleles = sorted({r["allele"] for r in uniq})
print(f"{len(uniq)} candidate sentences covering {len(alleles)} alleles")
import collections
print("per family:", collections.Counter("KPC" if a.startswith("KPC") else "NDM" for a in alleles))
print("alleles:", ", ".join(alleles[:40]), "...")
