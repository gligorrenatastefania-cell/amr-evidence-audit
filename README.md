# AMR Evidence Audit

**Auditing the robustness of scientific conclusions in automatically constructed biomedical datasets.**

A dataset built from the published literature by a program is only as good as the program's reading of the tables. This project measures what happens when that reading is wrong: not how accurate the extraction is, which is routinely reported, but how far its errors move the conclusions of the study built on top of it.

The working case is a corpus of 3,685 minimum inhibitory concentrations for 115 KPC β-lactamase variants, read out of 1,010 open-access papers. Over the course of building it, **nine extraction faults were found, and correcting them reversed the project's headline conclusion three times.** That sequence is the evidence, and this repository is organised around it.

![Three conclusions, before and after the nine extraction faults were corrected](docs/conclusion-reversals.png)

*Left: the median disagreement between two papers reporting the same variant in the same host. The 6–7 dilution gap that was first reported was the parser, not the laboratories. Right: how far a sequence-based model beats a constant baseline. Ceftazidime, the one drug the sequence appeared to predict, loses its advantage; meropenem, which appeared useless, becomes the only drug where the sequence helps. The figure is produced by [`scripts/figure_reversals.py`](scripts/figure_reversals.py).*

Status: experimental research code. The corpus is a set of candidate values read by a program, not a validated database, and nothing here is fit for clinical or laboratory use.

## Why this is a methodological problem, not a bug report

Human extraction error in systematic reviews has been measured carefully: in 46 diagnostic Cochrane reviews extraction could not be reproduced for 5.5% of studies, affecting [33.1% of meta-analyses](https://pmc.ncbi.nlm.nih.gov/articles/PMC13720697/); in adverse-event reviews, errors changed the direction of effect in 3.5% of meta-analyses and significance in 6.6%. Machine extraction accuracy has also been measured, as a score: around [6.6% of extracted values wrong](https://doi.org/10.3390/a19030214), the [ASPIRE validation](https://www.cambridge.org/core/journals/research-synthesis-methods/article/accuracy-and-efficiency-of-a-hybrid-aihuman-data-extraction-workflow-in-metaanalysis-a-largescale-validation-within-the-aspire-study/E9BB9CD2B9F2081F2A7773657C9CC5D6) finding similar rates for AI-assisted and human extraction (13% against 10% per trial) but **different error profiles**, the machine arm skewing towards omission.

What nobody has done is hold the error burden constant and vary only the error's *structure*. That is the question here, and the reason it matters is visible in this corpus: a fault that touched 3.5% of rows did not add 3.5% of noise. A parser that misreads one table shape misreads every table of that shape, in the same direction, so its errors **bias** a result rather than blurring it.

[`PROTOCOL.md`](PROTOCOL.md) states the question, the hypotheses, the indicators and the analysis plan, fixed before the confirmatory experiments, and carries a revision log.

## The nine faults

Each was found by sampling extracted values and reading the paper, or by automatic checks over every row. Each was a real error in an earlier version of this code.

| # | Fault | Effect |
| --- | --- | --- |
| 1 | Combination agents read as single agents: `MER-VAB`, `IPM/REL`, `Ceftazidime AVI`, `C/A`, `FEP-TAN` filed under the unprotected drug. | 127 values, 3.5% of the corpus — and in the direction that matters, since the enzyme is inhibited in those columns. |
| 2 | Multi-row headers aligned by column index, ignoring `colspan`. | A group header spanning nine columns shifted every drug name. Most sampled values were under the wrong drug. |
| 3 | `rowspan` ignored, so a species name spanning four rows left those rows one cell short. | Same class of error, in the body rather than the header. |
| 4 | Enzyme-kinetics tables (IC50, Ki, fold change) read as MIC tables. | Ratios such as 21.67 entered the dataset as concentrations. |
| 5 | Host species pooled: *E. coli*, *K. pneumoniae* and *P. aeruginosa* recombinants treated alike. | Hosts differ by several dilutions by themselves. |
| 6 | The target builder never applied the host filter it documented. | Every "cloned *E. coli*" result was silently pooled over all hosts. |
| 7 | Rows naming two variants attributed to the first one found. | Attribution impossible; such rows are now dropped. |
| 8 | Laboratory derivatives (`KPC-2 L169T`, `blaKPC-81 del_I173`) counted as the named variant. | 176 values, now flagged and excluded. |
| 9 | Columns where the named agent is the fixed partner ("MIC with cefepime fixed at 8 mg/L"). | Reports some other agent entirely. |

Faults 2, 3 and 6 each reversed a published-in-this-repository conclusion. [`docs/RETRACTED.md`](docs/RETRACTED.md) lists every withdrawn result with its cause; it is kept rather than deleted, because the reversals are the point.

## What the corrected data show

With censored values treated as the intervals they assert, one host at a time, derivatives excluded, and uncertainty resampled over source papers rather than rows:

| Drug | variants | model | constant baseline | gain | 95% (papers) |
| --- | --- | --- | --- | --- | --- |
| meropenem | 33 | **1.59** | 2.74 | +1.15 | +0.68 to +2.14 |
| imipenem | 15 | 2.43 | 3.07 | +0.64 | −1.19 to +2.32 |
| cefepime | 30 | 1.80 | 1.90 | +0.10 | −0.68 to +0.45 |
| ceftazidime-avibactam | 39 | 1.90 | 1.90 | −0.01 | −0.46 to +0.39 |
| ceftazidime | 34 | 0.99 | 0.70 | −0.28 | −0.50 to +0.11 |
| cefiderocol | 29 | 2.02 | 1.66 | −0.36 | −1.32 to +0.11 |

Error is in log2 dilutions. Meropenem is the only drug where the variant's sequence helps, and the result holds across three feature sets sharing no code path: hand-built structural features (1.55), an ESM-2 protein language model representation (1.59), and its difference from KPC-2 (1.59). It is still not accurate enough to act on: an error of 1.59 dilutions spans the gap between susceptible and resistant.

## Checking, and what it does not establish

`consistency.py` checks every row for faults 1, 4, 7, 8 and 9 and reports source concentration, censoring share and attribute completeness; it currently flags nothing. `audit_report.py` draws a random sample with the table row and a link to each paper. Twenty values have been traced into the papers by hand, with verdicts in [`results/audit_verdicts.csv`](results/audit_verdicts.csv): 17 correct, 1 wrong attribution, 2 derivatives — the three failures produced faults 7 and 8.

That is 0.5% of the corpus checked by hand, and the person who wrote the parser also chose the sample, so **the audit is not independent**. A corpus passing every automatic check is described here as *internally consistent*, never as *verified*. Each of the nine faults passed every check that existed before it was found.

## Running it

```sh
python -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python -m pytest tests/ -q          # 17 tests, each one a fault above
.venv/bin/python scripts/consistency.py       # checks over every row
.venv/bin/python scripts/model_censored.py meropenem --features mean
```

The 1,010 full texts (~150 MB) are not in the repository; `scripts/fetch_variant_papers.py --all` fetches them from Europe PMC, and `scripts/extract_mics.py` rebuilds the corpus. Every random draw is seeded.

## What this project will not do

No model is trained or released to rank, design or optimise β-lactamase variants for resistance to any agent, and no predictive output is published in a form that works as a design tool. The meropenem observation above stays as a measurement; it is not developed into a variant-scoring interface. Aggregate reporting is the default form for anything published. The reasoning is in the biosecurity section of [`PROTOCOL.md`](PROTOCOL.md).

## Data, provenance and licence

`data/kpc_mic_corpus.csv` carries one row per value with its source identifier and the column header it was read under; field by field in [`docs/data_dictionary.md`](docs/data_dictionary.md). The `context` column of the working corpus, which quotes captions and sentences from the articles, is **not** published here, because the articles carry their own licences; the identifiers let any value be traced to its source.

Sequences and the allele catalogue are NCBI public-domain works. The values were read from Europe PMC open-access articles. ESM-2 weights are Meta's, under the MIT licence. An auxiliary NDM-1 deep-mutational-scanning deposit (Zenodo 25517571, Beiji Lu and colleagues, code MIT, data CC BY 4.0) was examined and is used in no result here; it is not redistributed in this repository.

Code and the derived corpus: see [`LICENSE`](LICENSE). Cite with [`CITATION.cff`](CITATION.cff).
