"""Stream NCBI Pathogen Detection metadata and count isolates with AST per drug."""
import collections, csv, io, sys, urllib.request
csv.field_size_limit(10**9)
org, path = sys.argv[1], sys.argv[2]
url = f"https://ftp.ncbi.nlm.nih.gov/pathogen/Results/{org}/latest_snps/Metadata/{path}"
req = urllib.request.Request(url, headers={"User-Agent": "blvar-research/1.0"})
resp = urllib.request.urlopen(req, timeout=1800)
rd = csv.DictReader(io.TextIOWrapper(resp, encoding="utf-8", errors="replace"), delimiter="\t")
n = ast_n = 0
drugs = collections.Counter()
for r in rd:
    n += 1
    a = r.get("AST_phenotypes") or ""
    if a and a != "NULL":
        ast_n += 1
        for item in a.split(","):
            drugs[item.split("=")[0]] += 1
new = {d: c for d, c in drugs.items() if any(k in d.lower() for k in
       ("avibactam", "cefiderocol", "taniborbactam", "relebactam", "vaborbactam", "colistin"))}
print(f"{org}: {n} isolates, {ast_n} with AST; new agents + colistin: {new}")
