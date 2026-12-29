"""Pull MIC values for KPC variants out of open-access full texts.

Two places carry them: the MIC tables, and sentences in the body. Both are
collected, and each row records the background the value was measured in,
because a variant cloned into E. coli and the same variant in a clinical
Klebsiella are not the same measurement: the clinical strain adds porin loss
and gene copy number on top of the enzyme.
"""

from __future__ import annotations

import csv
import json
import pathlib
import re
import xml.etree.ElementTree as ET

ROOT = pathlib.Path(__file__).resolve().parents[1]
FT = ROOT / "out" / "fulltext"
OUT = ROOT / "out" / "mic_candidates.csv"

ALLELE = re.compile(r"KPC-\d+", re.I)
# A laboratory mutant of a named variant, e.g. "KPC-2 L169T" or
# "blaKPC-81del_I173": the row reports a derivative, not the variant itself.
DERIVATIVE = re.compile(r"[A-Z]\d{2,3}[A-Z]\b|\bdel[_ ]|\bins[_ ]|Δ|∆|\bfs\b|_[A-Z]\d+")
# A combination must be recognised before its partner drug, or a
# "meropenem/vaborbactam" column is read as plain meropenem. The inhibitor name
# is the reliable marker, so those entries come first and the single agents last.
# The abbreviations matter as much as the full names: a column headed FEP-TAN
# is cefepime-taniborbactam, and reading it as plain cefepime turns a protected
# measurement into an unprotected one.
# Single agents, by their names and the abbreviations used in MIC tables.
AGENTS = {
    "ceftazidime": ["ceftazidime", "caz", "ctz"],
    "cefepime": ["cefepime", "fep"],
    "meropenem": ["meropenem", "mem", "mer", "mero", "mp"],
    "imipenem": ["imipenem", "ipm", "imi", "ipn"],
    "ertapenem": ["ertapenem", "etp", "erta"],
    "aztreonam": ["aztreonam", "atm", "azt"],
    "cefiderocol": ["cefiderocol", "fdc", "cfdc"],
    "ceftolozane": ["ceftolozane", "tol", "czt"],
    "piperacillin": ["piperacillin", "pip", "tzp", "ptz"],
}
# Inhibitors. A column naming one of these reports the PROTECTED agent, which is
# a different measurement from the agent alone: reading "MER-VAB" as meropenem
# turns an inhibited enzyme into an uninhibited one.
INHIBITORS = {
    "avibactam": ["avibactam", "avi", "avb"],
    "taniborbactam": ["taniborbactam", "tan", "tani", "tnb"],
    "vaborbactam": ["vaborbactam", "vab", "vbr", "vabo"],
    "relebactam": ["relebactam", "rel", "relb"],
    "tazobactam": ["tazobactam", "tazo", "taz"],
    "zidebactam": ["zidebactam", "zid"],
}
# Abbreviations that name a pair outright.
PAIRS = {
    "ceftazidime-avibactam": ["cza", "caz-avi", "caz/avi", "c/a", "czv", "cav"],
    "meropenem-vaborbactam": ["mev", "mvb", "m/v"],
    "imipenem-relebactam": ["imr", "i/r"],
    "ceftolozane-tazobactam": ["c/t", "tol/tazo"],
    "piperacillin-tazobactam": ["tzp", "ptz", "p/t"],
    "cefepime-taniborbactam": ["f/t", "fep-tan"],
    "aztreonam-avibactam": ["atm-avi", "aza"],
}
# Aztreonam-avibactam would otherwise be filed as ceftazidime-avibactam.
AZTREONAM_AVIBACTAM = re.compile(r"aztreonam[\s/-]*avibactam|atm[\s/-]*avi", re.I)
CLONED = re.compile(
    r"(DH5|TOP10|TOP-10|BL21|JM109|J53|PAO1|transformant|transconjugant|recombinant|"
    r"clon(ed|ing)|pET|pBC|pMBLe|pHSG)", re.I)
# Which host the gene was expressed in changes the MIC by several dilutions on
# its own, because efflux and porins differ, so it is recorded separately.
HOSTS = (
    ("P. aeruginosa", re.compile(r"PAO1|aeruginosa", re.I)),
    ("E. coli", re.compile(r"DH5|TOP10|TOP-10|BL21|JM109|J53|TG1|E\.\s?coli|Escherichia", re.I)),
    ("K. pneumoniae", re.compile(r"pneumoniae|ATCC\s?13883|Klebsiella", re.I)),
)


def host_of(text: str) -> str:
    for name, pattern in HOSTS:
        if pattern.search(text):
            return name
    return "unstated"
VALUE = re.compile(r"^[><≥≤]?\s?\d+(?:[.,]\d+)?(?:/\d+(?:[.,]\d+)?)?$")
# Tables of enzyme kinetics look exactly like MIC tables to a parser, and their
# numbers are IC50s, inhibition constants or fold changes. They are thrown out.
KINETICS = re.compile(r"(IC\s?50|IC₅₀|\bKi\b|\bKm\b|kcat|catalytic|fold[- ](change|decrease|increase|reduction)|"
                      r"relative to|µM|μM|nM|s-1|s−1|zone|diameter|mm\b)", re.I)
# An MIC is read off a doubling series, or off a gradient strip, which steps by
# a third of a log2. A number on neither ladder is not an MIC: a strain number,
# a percentage or a ratio has slipped into the column.
LADDER = [2.0 ** (n / 3.0) for n in range(-30, 34)]


def is_mic(raw: str) -> bool:
    text = raw.replace(" ", "").replace(",", ".").lstrip("><≥≤=")
    text = text.split("/")[0]
    try:
        value = float(text)
    except ValueError:
        return False
    if not 0.001 <= value <= 1024:
        return False
    return any(abs(value - step) <= 0.05 * step for step in LADDER)


def text_of(node) -> str:
    return re.sub(r"\s+", " ", "".join(node.itertext())).strip()


def _token(name: str, low: str) -> bool:
    return re.search(rf"(^|[^a-z]){re.escape(name)}([^a-z]|$)", low) is not None


def drug_of(label: str) -> str | None:
    """Which drug a column header names, or None if it cannot be decided.

    An inhibitor in the header means the column reports the protected agent, so
    the partner is looked for and the pair is returned. A header naming an
    inhibitor with no partner anywhere in it is given up on rather than guessed:
    taniborbactam is paired with cefepime in some papers and with cefiderocol in
    others, and there is no way to tell from the column alone.
    """
    low = label.lower()
    # "MIC with cefepime fixed at 8 mg/L" reports some other agent, with
    # cefepime held constant, so the column is not a cefepime MIC at all.
    held = re.search(r"([a-z]+)\s+(?:is\s+)?fixed", low)
    if held and any(held.group(1) == n for names in AGENTS.values() for n in names):
        return None
    for pair, names in PAIRS.items():
        if any(_token(n, low) for n in names):
            return pair
    inhibitor = next((i for i, names in INHIBITORS.items()
                      if any(_token(n, low) for n in names)), None)
    agents = [a for a, names in AGENTS.items() if any(_token(n, low) for n in names)]
    if inhibitor:
        if len(agents) != 1:
            return None
        return f"{agents[0]}-{inhibitor}"
    if len(agents) == 1:
        return agents[0]
    return None


def build_grid(table) -> list[list[str]]:
    """Lay the table out as a rectangular grid.

    A cell that spans columns or rows occupies every slot it covers, exactly as
    a browser would place it. Without this a species name spanning four rows
    leaves the rows below it one cell short, and every value in them is read
    under the wrong drug.
    """
    grid: list[list[str]] = []
    pending: dict[tuple[int, int], str] = {}  # (row, column) filled by a rowspan
    for r, tr in enumerate(table.iter("tr")):
        row: list[str] = []
        for cell in tr.iter():
            if cell.tag not in ("td", "th"):
                continue
            while (r, len(row)) in pending:
                row.append(pending.pop((r, len(row))))
            width = int(cell.get("colspan") or 1) if (cell.get("colspan") or "1").isdigit() else 1
            height = int(cell.get("rowspan") or 1) if (cell.get("rowspan") or "1").isdigit() else 1
            value = text_of(cell)
            start = len(row)
            row.extend([value] * width)
            for extra in range(1, height):
                for column in range(start, start + width):
                    pending[(r + extra, column)] = value
        while (r, len(row)) in pending:
            row.append(pending.pop((r, len(row))))
        if row:
            grid.append(row)
    return grid


def rows_from_table(table, pmcid: str, caption: str):
    """Values from an MIC table.

    These tables rarely have one clean header row: the drug names sit in a
    first header row and the method or the inhibitor concentration in a second,
    and the allele is usually in a column of its own rather than in the row
    label. So the header rows are flattened per column, and the allele is looked
    for anywhere in the row.
    """
    grid = build_grid(table)
    if len(grid) < 2:
        return

    # Header rows are the leading rows that carry no MIC-shaped value.
    header_rows, body = [], []
    for row in grid:
        numeric = sum(1 for cell in row if is_mic(cell))
        if not body and numeric <= 1 and len(header_rows) < 3:
            header_rows.append(row)
        else:
            body.append(row)
    if not header_rows or not body:
        return
    width = max(len(r) for r in grid)
    columns, labels = {}, {}
    for i in range(width):
        joined = " ".join(r[i] for r in header_rows if i < len(r))
        columns[i] = drug_of(joined)
        labels[i] = joined.strip()[:60]
    if not any(columns.values()):
        return

    if KINETICS.search(caption + " " + " ".join(" ".join(r) for r in header_rows)):
        return
    for row in body:
        named = {m.group().upper() for cell in row for m in ALLELE.finditer(cell)}
        if len(named) != 1:
            # Two variants in one row leaves no way to tell which value belongs
            # to which, so the row is dropped rather than attributed by guess.
            continue
        found = next((ALLELE.search(cell) for cell in row if ALLELE.search(cell)), None)
        if not found:
            continue
        cell_with_allele = next(c for c in row if ALLELE.search(c))
        rest = ALLELE.sub("", cell_with_allele)
        derivative = "yes" if DERIVATIVE.search(rest) else "no"
        label = " ".join(row[:2])
        where = label + " " + caption
        background = "cloned" if CLONED.search(where) else "isolate"
        host = host_of(where)
        for i, cell in enumerate(row):
            drug = columns.get(i)
            if drug and is_mic(cell):
                yield {"allele": found.group().upper(), "drug": drug, "value": cell.strip(),
                       "background": background, "host": host, "source": "table",
                       "derivative": derivative, "column": labels[i], "pmcid": pmcid,
                       "context": (caption or label)[:200]}


def rows_from_text(root, pmcid: str):
    """Values stated in prose, e.g. 'the MIC of ceftazidime-avibactam rose to 64 mg/L'."""
    body = " ".join(text_of(p) for p in root.iter("p"))
    for sentence in re.split(r"(?<=[.;])\s+", body):
        if "mic" not in sentence.lower() or KINETICS.search(sentence):
            continue
        alleles = {m.group().upper() for m in ALLELE.finditer(sentence)}
        if len(alleles) != 1:
            # "MICs rose for KPC-2 and KPC-157" gives no way to tell which
            # value belongs to which variant, so the sentence is dropped.
            continue
        named = [d for d, names in {**AGENTS, **PAIRS}.items()
                 if any(_token(n, sentence.lower()) for n in names)]
        values = [v for v in re.findall(
            r"[><≥≤]?\s?\d+(?:\.\d+)?(?:/\d+(?:\.\d+)?)?\s?(?:mg/L|µg/ml|μg/ml|mg/l)",
            sentence, re.I)
            if is_mic(re.sub(r"(mg/L|µg/ml|μg/ml|mg/l)$", "", v.strip(), flags=re.I))]
        # One drug and one value is the only pairing a sentence states beyond
        # doubt; anything richer needs the reading order, which is not recoverable.
        if len(named) != 1 or len(values) != 1:
            continue
        found = ALLELE.search(sentence)
        background = "cloned" if CLONED.search(sentence) else "isolate"
        host = host_of(sentence)
        yield {"allele": found.group().upper(), "drug": named[0],
               "value": values[0].strip(), "background": background, "host": host,
               "source": "text", "derivative": "no", "column": "", "pmcid": pmcid,
               "context": sentence[:300]}


def main() -> None:
    files = sorted(FT.glob("*.xml"))
    rows = []
    for path in files:
        try:
            root = ET.fromstring(path.read_bytes())
        except ET.ParseError:
            continue
        pmcid = path.stem
        for wrap in root.iter("table-wrap"):
            caption = text_of(wrap.find("caption")) if wrap.find("caption") is not None else ""
            for table in wrap.iter("table"):
                rows.extend(rows_from_table(table, pmcid, caption))
        rows.extend(rows_from_text(root, pmcid))

    seen, uniq = set(), []
    for r in rows:
        key = (r["allele"], r["drug"], r["value"], r["pmcid"], r["background"], r["host"])
        if key in seen:
            continue
        seen.add(key)
        uniq.append(r)

    with OUT.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["allele", "drug", "value", "background",
                                                "host", "source", "derivative", "column", "pmcid",
                                                "context"])
        writer.writeheader()
        writer.writerows(uniq)

    import collections
    print(f"{len(files)} full texts read, {len(uniq)} MIC values for "
          f"{len({r['allele'] for r in uniq})} alleles")
    print("by background:", dict(collections.Counter(r["background"] for r in uniq)))
    print("by host:", dict(collections.Counter(r["host"] for r in uniq)))
    print("by source:", dict(collections.Counter(r["source"] for r in uniq)))
    print("\nvalues per drug:")
    for drug, n in collections.Counter(r["drug"] for r in uniq).most_common():
        alleles = len({r["allele"] for r in uniq if r["drug"] == drug})
        print(f"  {drug:<24} {n:>5} values, {alleles:>3} alleles")


if __name__ == "__main__":
    main()
