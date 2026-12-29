# Withdrawn results

Results produced by this project that are **wrong and must not be cited**, with
what caused each one. They are kept here, rather than deleted, because the
sequence of reversals is itself the evidence for the project's current
question: how much a programmatic extraction error moves a scientific
conclusion.

Current results live in the README and in `results/`. Nothing in this file is
current.

| Withdrawn on | Claim | Cause | What replaced it |
| --- | --- | --- | --- |
| 2026-12-29 12:09 | Hand-built structural features predict the meropenem MIC: error 2.57 vs 2.90 for the median baseline, and predictions within one dilution rise from 16% to 35% (n = 31). | Small sample. At n = 46 the same model lost to the median. | Nothing; the claim was abandoned. |
| 2026-12-29 ~13:30 | Published laboratories disagree about the same variant, in the same host, for the same drug, by a median of 6.5 to 7.6 log2 dilutions — more than the spread between variants, so literature-mined labels cannot support variant-level prediction. | Table parser aligned multi-row headers by column index, ignoring `colspan`. Values were compared across papers under the wrong drug. | Corrected disagreement is 0.0 (meropenem) to 3.5 (ceftazidime) dilutions. `results/noise.txt`. |
| 2026-12-29 ~13:30 | Ceftazidime is the only drug whose MIC the sequence predicts: error 2.52 vs 3.63 for the median baseline, better on 27 of 39 variants, bootstrap 95% [0.36, 1.81], Wilcoxon p = 0.0043. | Same parser fault, plus hosts pooled and censored values read as point values. | On corrected data ceftazidime is among the drugs where the model does worst (0.99 vs 0.70 for the baseline). |
| 2026-12-29 ~17:00 | ESM-2 beats the baseline on ceftazidime-avibactam (gain 0.36, p = 0.029) and cefepime (0.21, p = 0.013). | Censored values treated as point values; hosts pooled; laboratory derivatives counted as the variant; uncertainty resampled over variants rather than papers. | Both gains vanish: ceftazidime-avibactam −0.01 [−0.46, +0.39], cefepime +0.10 [−0.68, +0.45]. |

## The pattern

Every one of these reversals was caused by a *systematic* fault, not by random
noise: a parser that mishandles one table shape mishandles every table of that
shape, in the same direction. Three of the four survived an initial hand audit
of the corpus and were caught only by a later, larger one.
