"""Pull protein sequences for the carbapenemase allele catalogue from NCBI."""
import csv, json, pathlib, time, urllib.request, urllib.parse
ROOT = pathlib.Path(__file__).resolve().parents[1]
CAT = ROOT / "data" / "ReferenceGeneCatalog.txt"
OUT = ROOT / "data" / "alleles.faa"
FAMILIES = {"blaKPC", "blaNDM", "blaVIM", "blaIMP", "blaOXA"}
rows = [r for r in csv.DictReader(open(CAT), delimiter="\t")
        if r["gene_family"] in FAMILIES and r["refseq_protein_accession"]]
accs = sorted({r["refseq_protein_accession"] for r in rows})
print(len(rows), "alleles,", len(accs), "accessions")
meta = {r["refseq_protein_accession"]: {"allele": r["allele"] or r["gene_family"],
        "family": r["gene_family"], "subclass": r["subclass"],
        "pubmed": r["pubmed_reference"]} for r in rows}
json.dump(meta, open(ROOT / "data" / "alleles_meta.json", "w"), indent=1)
chunks = [accs[i:i+200] for i in range(0, len(accs), 200)]
with open(OUT, "w") as fh:
    for i, ch in enumerate(chunks):
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&rettype=fasta&retmode=text&id="
               + ",".join(ch))
        req = urllib.request.Request(url, headers={"User-Agent": "blvar-research/1.0"})
        fh.write(urllib.request.urlopen(req, timeout=180).read().decode())
        print("chunk", i + 1, "of", len(chunks)); time.sleep(1)
