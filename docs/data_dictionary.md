# `out/mic_candidates.csv` — field by field

One row is one MIC value as one paper reports it. A variant measured in three
papers has three rows, and a variant measured twice in the same paper has two.
Rows are candidate measurements read by a program, not a curated database.

| Field | Meaning | Notes for anyone analysing this |
| --- | --- | --- |
| `allele` | The KPC variant, e.g. `KPC-33`. | Taken from the same table row as the value. |
| `drug` | The antibiotic, or the agent-plus-inhibitor pair. | A pair such as `meropenem-vaborbactam` is a different measurement from `meropenem`: never pool them. |
| `value` | The value exactly as printed, e.g. `16`, `>64`, `≤0.06`, `4/4`. | 23% carry a comparison sign and are **bounds, not measurements**. Use `src/kpcvar/intervals.py`, which turns each into the interval it asserts. For a pair printed as `4/4` the first number is the active agent. |
| `background` | `cloned` (the gene moved into a laboratory strain) or `isolate` (a clinical strain). | Only `cloned` isolates the enzyme; a clinical strain adds porin loss and copy number. |
| `host` | `E. coli`, `K. pneumoniae`, `P. aeruginosa`, or `unstated`. | `unstated` is **missing information, not a species**: 48% of rows. Hosts differ by several dilutions by themselves, so filter rather than pool. |
| `source` | `table` or `text`. | 3,650 of the 3,685 rows come from tables. Prose rows are kept only when the sentence names exactly one variant, one drug and one value. |
| `derivative` | `yes` if the row reports a laboratory mutant of the variant (`KPC-2 L169T`, `blaKPC-81 del_I173`) rather than the variant itself. | 176 values. Exclude them when the question is about the named variant. |
| `column` | The flattened column header the value was read under. | This is the audit trail: it is what makes a wrong drug assignment visible without reopening the paper. Empty for prose rows. |
| `pmcid` | PubMed Central identifier of the source paper. | `https://pmc.ncbi.nlm.nih.gov/articles/<pmcid>/`. 96 papers; the three largest supply 29.6% of all values, so values are **not** independent observations. |
| `context` | The table caption, or the sentence. | Truncated. |

## What the file is not

It is not a validated database. It is the output of a parser that has been
wrong seven times in documented ways (see the README), checked automatically on
every row and by hand on a sample. Treat a single row as a lead to verify in
the paper, not as a fact.
