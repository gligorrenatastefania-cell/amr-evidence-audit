# AMR Evidence Audit: protocol

Revision 2, 29 December 2026.

This protocol is fixed before the confirmatory experiments. Version 0.2.0 of the KPC corpus is the frozen reference it is written against, and no change after the first measurement may be edited into place — it is appended to the revision log at the end.

## The question

When a scientific dataset is built from the literature by a program rather than by hand, how often do the program's extraction errors change the study's conclusion, and which errors do so?

In testable form: **a programmatic extraction error is more likely to reverse a conclusion than a human extraction error of the same frequency, because it is systematic rather than random.** A parser that misreads one table shape misreads every table of that shape, in the same direction, so its errors bias the result instead of adding noise to it.

The KPC corpus is the worked case, not the subject. The subject is the method: what an audit of a machine-built evidence base has to check, and what it establishes when it passes.

## What is already known, and where the gap is

| Field | What it establishes | What it leaves open |
| --- | --- | --- |
| Meta-research on human data extraction | In 46 diagnostic Cochrane reviews, extraction could not be reproduced for 5.5% of studies, affecting 33.1% of meta-analyses and 73.9% of reviews, with no systematic bias after correction. In adverse-event reviews, errors appeared in 66.8% of meta-analyses but changed direction of effect in 3.5% and significance in 6.6%. | All of it is human extraction into a meta-analysis. None covers a program extracting into a trained model. |
| Automated extraction accuracy | A 2026 biomedical study reports a 6.6% error rate, mostly values placed in the wrong field. A preprint on full-text PDFs warns that table-detection and reading-order errors cascade. PubTables-1M gives a million PMC tables with header and span annotation. | Accuracy is reported as a score. None of it measures how far a given error rate moves a downstream conclusion. |

The nearest neighbour in this domain is ResLit, a literature-mined AMR database whose authors ran a blind manual audit and reported precision of 73.8% for genes and 64.6% for mutations, presenting low-confidence entries as leads for expert review. That is an audit of a corpus; it does not ask what the errors did to anything built on it.

Three further sources narrow the claim this project may make. Jäger and Biessmann (AISTATS 2024) show that automated cleaning of tabular data changes downstream predictive performance, so the link from data handling to model result is already established in machine learning. The ASPIRE validation compares AI-assisted with human extraction over 11,760 cells and finds similar error rates, 13% against 10% per trial, but **different error profiles**: the machine arm skews towards omission, the human arm towards numeric and misallocation errors. ResLit has since been published in Frontiers in Microbiology.

**The gap, stated precisely.** It is wrong to say that nobody has studied the effect of automated extraction errors on downstream analysis. What has not been done is this: hold the error burden constant and vary only the error's *structure* — random against systematic, wrong value against omitted value — and measure how far each moves a scientific conclusion. Error rate is the field's summary statistic. This project's claim is that error rate is the wrong summary, and that two corpora with the same rate can support opposite conclusions.

## Hypotheses

Each hypothesis is labelled with what it can establish. Only H2 is confirmatory; the others are retrospective or exploratory and are reported as such, whatever they show.

**H2 (confirmatory, primary) — error structure matters more than error rate.** At a fixed error burden, corpora corrupted systematically yield conclusions that differ more from the truth than corpora corrupted at random. Tested on synthetic tables where the truth is known by construction, so the comparison is against truth, not against another corpus.

This separates two things an earlier draft confused: where an error came from (a human, a program, a model) and what shape it has (independent across rows, or a rule applied to every row of one kind). Machine extraction tends to produce systematic errors and human extraction random ones, but that is a tendency, not a definition, and the experiment varies shape while holding origin and rate fixed.

**H2b (confirmatory) — omission and corruption are not interchangeable.** At a fixed error burden, values silently dropped move conclusions differently from values read wrongly. ASPIRE finds machine extraction skews towards omission and human extraction towards misallocation, so this is where the two profiles should diverge in consequence.

**H1 (retrospective) — the faults in this corpus moved its conclusions.** Nine faults are known, and some of their consequences are already known, so this is not a test: it is a documented case study. It contributes no evidence of generality.

**H3 (methodological) — at equal verification budget, checking position beats checking plausibility.** Given the same number of person-minutes, a protocol that verifies where a value sits in its table finds more consequential faults than one that verifies whether the value looks reasonable. Falsified if the two find the same faults at the same budget.

**H4 (exploratory) — table structure predicts per-row error.** Developed on synthetic tables, where rows can be labelled by construction, then checked on wholly new documents never used in development. Any figure from the corpus that produced the method is descriptive only.

## Indicators

Each is a number a third party can recompute from the files, with no judgement left to the person computing it. All are reported per corpus and, where they are per-row, per source paper as well.

| Indicator | How it is computed | Why it is not optional |
| --- | --- | --- |
| Traceability | Share of values carrying the source identifier, the column header or sentence they were read from, and enough to relocate them in the source. | Without the header, a wrong drug assignment cannot be seen without reopening the paper. |
| Censoring share | Share of values that are bounds rather than point measurements. | A bound analysed as a point is a measurement that was never made. |
| Attribute completeness | Share of values whose conditioning attributes are stated, per attribute. | Missing conditioning is not a value; pooling it silently is the error. |
| Source concentration | Share of values from the largest source, and the Herfindahl index over sources. | Decides whether n values are n observations. |
| Attribution ambiguity | Share of rows where more than one entity is named and the value could belong to either. | The fault class that no plausibility check finds. |
| Omission rate | Share of values present in the source tables and absent from the corpus, against a reference extraction of a sample. | An extractor is judged on what it produced; silence is invisible to every other indicator. |
| Automatic check pass rate | Share of rows passing every structural check, per check. | The only thing that scales to a whole corpus. |
| Hand-verified fraction | Share of rows traced into the source by a person, with a recorded verdict from a fixed vocabulary. | An audit without per-row verdicts cannot be reviewed or extended. |
| Hand-verified precision | Correct rows over hand-verified rows, with a confidence interval and the sampling scheme stated. | The only direct estimate of corpus precision. |
| Conclusion sensitivity | A conclusion computed before and after a fault is corrected, in the conclusion's own units. | The quantity the field does not report. |
| Conclusion stability | Spread of a conclusion across replicate corruptions at a fixed burden. | Distinguishes a conclusion that happens to survive from one that is robust. |
| Reversal rate | Share of conclusions whose direction, significance or ranking changes, counted as three separate events. | Comparable with the systematic-review figures, once the events are kept apart. |

## Design

**Set A — the KPC corpus, replayed.** Version 0.2.0 is frozen. Each of the nine documented faults is reintroduced alone into the current extractor and the full analysis is rerun, giving per fault the rows affected and the shift in each conclusion. Retrospective: the faults were found on this corpus, so finding that they matter here is not evidence of generality.

**Set B — synthetic tables with known truth.** Tables are generated with the structural features that occur in the literature — spanning cells, multi-row headers, combination columns, footnote markers, mixed units, censored values — with the correct answer known by construction. Faults are injected in three modes at matched rates: random, systematic, and omission. Answers H2 and H2b.

**Set C — biomedical tables from other fields.** The same checks, unchanged, over tables from domains with no antimicrobial content: clinical-chemistry reference ranges, pharmacokinetic parameter tables, haematology reference tables; PubTables-1M for structure annotation. Answers whether the indicators are computable outside the domain they were written in.

**Set D — a second independent extraction, as triage, not as a precision estimate.** An earlier draft claimed that disagreement between two extractors bounds the error of both. That is false. Where two extractors share an assumption — the same library, the same reading of a spanning header, the same handling of a footnote marker — they agree on the same wrong value, and agreement rises while accuracy does not. The three cases are: both right (agree), one wrong (disagree), both wrong in the same way (agree). Only the middle case is visible.

So concordance is used for what it can do: it finds rows worth a person's attention at a cost far below auditing everything, and its yield is reported as rows triaged per fault found. It also estimates the share of faults common to both extractors, which is how much of the error belongs to the approach rather than the implementation. The precision of either extractor still comes only from reading the paper.

## Definitions, endpoints and sample sizes

Nothing below may be decided after a measurement is seen.

**Primary confirmatory endpoint.** The absolute difference between a conclusion computed on a corrupted corpus and the same conclusion computed on the true corpus, in the conclusion's own units, averaged over replicates. For the model conclusions that unit is log2 dilutions of interval error. One endpoint, stated for H2 at the 5% error burden. Everything else is secondary and labelled so.

**A conclusion reversal is three distinct events, counted separately and never summed.**

| Event | Definition | Reported |
| --- | --- | --- |
| Direction change | The sign of the estimated effect differs between true and corrupted corpus: the model beats the baseline on one and loses on the other. | Separately |
| Significance change | The 95% interval excludes zero on one and includes it on the other, direction unchanged. | Separately, as the weaker event |
| Rank change | The item identified as best differs. | Separately, for conclusions that name a winner |

No single figure for "conclusions changed" is reported. The systematic-review literature mixes these events, which is part of why its 3.5% and 6.6% are not directly comparable with anything measured here.

**Sample sizes, fixed now.** Set B: 500 synthetic tables per condition, a condition being one error mode (random, systematic, omission) crossed with one burden (1%, 2%, 5%, 10%); 20 replicate corpora per condition, each with its own recorded seed. Set C: 200 tables per outside domain, three domains. Set D: the full overlap of the two extractions. Set A: one run per fault, no replicates, because the corpus is fixed.

**Adjudication.** A disagreement between two readers, or between a reader and a check, is settled by a third reader who sees the table and the candidate value but not either verdict, and whose decision is recorded with its reason. Where no third reader is available the row is recorded as `unadjudicated`, never as correct, and unadjudicated rows are reported as their own count.

**Uncertainty.** Resampling over source papers, never over rows. Five thousand draws, seed fixed and recorded. Where a quantity is a difference between two corpus versions, the same papers are resampled in both, paired.

**Multiplicity.** Six drugs are tested, so a single p value below 0.05 is not evidence. Intervals are reported rather than p values, and any claim of significance states the number of tests and the correction applied.

**Protocol changes.** Any change after the first measurement is appended to the revision log with its date and reason, not edited into place.

## Automatic checking versus independent expert checking

These are not two strengths of the same thing.

| | Automatic checks | Independent expert check |
| --- | --- | --- |
| Covers | Every row, every run. | A sample; here 0.5% of rows. |
| Establishes | That no row violates a rule somebody thought to write. | That a specific row says what the paper says. |
| Blind to | Every fault not yet imagined. Each of the nine faults passed all checks that existed before it was found. | Anything outside the sample, and any fault that leaves values plausible. |
| Can be fooled by | A rule written after seeing the data it is run on. | An auditor who knows what the extractor did and reads the table expecting it. |
| Who can do it | Anyone, in seconds. | Someone who can read the primary literature of the field. |

Three consequences are carried into the project's wording. A corpus that passes every automatic check is described as *internally consistent*, never as *verified*. A claim of precision names its sample size and sampling scheme. An expert check counts as independent only when the person checking did not write the extractor and does not know which rows are suspected — so the hand audits done so far are **not** independent. Arranging a blind check, with a second reader on a random sample, is a deliverable, not a footnote.

## Biosecurity

**What this project will not do.** No model is trained to rank, design or optimise variants for resistance to any agent, and no predictive output is published in a form that reads as a design tool: no per-position ranking of which substitutions raise an MIC, no scoring interface over unobserved variants, no release of a model fitted for that purpose. The meropenem result from version 0.2.0 stays as a measured observation in the frozen reference and is not developed further.

**What is published freely.** The audit method, the indicators, the checks and the synthetic generator carry no hazard: they describe how to find mistakes in reading tables.

**The judgement that needs care.** A catalogue of which variants escape which agent is also a map of what works against what. That information is already public, drug by drug, in the papers; what is new here is the assembly. Aggregate reporting — how many variants, which structural regions, over which years — carries the public-health value without the per-variant lookup, and is the default form for anything published.

### Rules for releasing the data

| Material | Released | Form |
| --- | --- | --- |
| Audit method, indicators, checks, synthetic generator | Yes, openly | Code and documentation |
| Synthetic tables and their truth | Yes, openly | Generated, so no licence question and no biology in them |
| Per-value corpus of extracted MICs | Yes, without the quoted-text column | Each row carries its source identifier, so it is attribution-complete; the quoted captions and sentences stay unpublished because the articles carry their own licences |
| Aggregate statistics over the corpus | Yes, openly | Counts by structural region, by year, by agent class |
| Any fitted model that scores unobserved variants | No | Withheld regardless of performance |

The corpus is released in the form that lets a reader check this project's claims. The judgement recorded for it is that reassembling already-published measurements with full attribution adds no capability that reading the papers does not, while withholding it would make the audit unverifiable — and an unverifiable audit is worse than none. That judgement is written down so it can be disputed.

## Deliverables and order of work

| # | Step | Produces | Depends on |
| --- | --- | --- | --- |
| 1 | Freeze version 0.2.0; separate withdrawn results from current ones. | Frozen archive, `docs/RETRACTED.md`. | Done |
| 2 | This protocol, agreed before measurement. | `PROTOCOL.md`. | Done, revision 2 |
| 3 | Replay each of the nine faults alone against the current extractor. | Rows affected and conclusion shift per fault. | 1, 2 |
| 4 | Synthetic table generator and error injection in three modes. | A package anyone can run, truth by construction. | 2 |
| 5 | Indicators and checks over tables from other biomedical fields. | Evidence that the method is not antimicrobial-specific. | 4 |
| 6 | Second independent extraction; concordance as triage. | Rows worth attention, and the share of faults common to both approaches. | 4 |
| 7 | Blind hand audit on a random sample, verdicts recorded per row. | The only independent precision estimate in the project. | A second reader |
| 8 | Write-up: method, indicators, case study, synthetic validation. | A manuscript, aggregate in form, reviewed against the biosecurity section. | 3–7 |

Steps 3 and 4 are independent and run in parallel. Step 7 needs a person who did not write the extractor; until one exists, no precision figure in this project is independent, and the write-up says so.

Working title: *Beyond Extraction Accuracy: Auditing the Robustness of Scientific Conclusions in Automatically Constructed Biomedical Datasets.*

## Revision log

**Revision 2, 29 December 2026.** Written in response to a full methodological review of revision 1.

| Change | Reason |
| --- | --- |
| Originality claim narrowed, from "nobody has measured the impact of machine extraction error on conclusions" to "nobody has held error burden constant and varied error structure". | Jäger and Biessmann 2024 and the ASPIRE validation were missed in revision 1 and make the broader claim false. |
| H2 promoted to the single confirmatory hypothesis; H2b added for omission against corruption; H1 relabelled retrospective; H3 restated at equal verification budget; H4 relabelled exploratory with validation on unseen documents. | The faults and some of their consequences were already known when revision 1 was written, so H1 could never have been a test. H3 compared sample sizes rather than effort. |
| Set D rewritten: concordance as triage, not as a precision bound. | The claim was mathematically wrong. Two extractors sharing an assumption agree on the same wrong value, so agreement rises while accuracy does not. |
| Added: primary confirmatory endpoint; three reversal events defined and counted apart; sample sizes and replicate counts; adjudication with an `unadjudicated` category; omission rate and conclusion stability as indicators; rules for releasing the data. | Each was missing, and each could otherwise have been chosen after seeing a result. |

**Still open before the protocol is frozen.** A named second reader for the blind audit and the adjudication role.

**Revision 1, 29 December 2026.** First version, written before any experiment of this stage.
