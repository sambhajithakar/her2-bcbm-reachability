# Tier 3 predictor: fitted, and measured on held-out compounds

Source: B3DB classification set. 7807 labelled records, 7805 parsed by RDKit (100.0%). Stratified 70/30 split, seed 20261013. Held-out n = 2342, BBB+ base rate 63.5%. No query compounds were withheld; see the v2 run for the applied model's own discrimination.

| predictor | held-out ROC AUC |
|---|---|
| CNS-MPO-style rule (no training data) | 0.739 |
| Logistic regression on the same 7 descriptors | 0.834 |

Difference in AUC (regression minus rule), bootstrap 95% CI: +0.095 [+0.076, +0.114].

Logistic regression also: accuracy 0.795 at a 0.5 threshold, Brier score 0.150.

Standardised coefficients (positive favours BBB+): MW +0.167, cLogP +0.133, TPSA -1.868, HBD -0.442, HBA +0.441, RotB -0.391, ArRings -0.279.

Calibration on the held-out split, by quantile bin:

| mean predicted | observed BBB+ fraction |
|---|---|
| 0.075 | 0.088 |
| 0.337 | 0.284 |
| 0.572 | 0.497 |
| 0.694 | 0.775 |
| 0.774 | 0.809 |
| 0.833 | 0.832 |
| 0.887 | 0.884 |
| 0.935 | 0.911 |

## What this predictor is, and what it is not

Tier 3 is the last resort in the registered order: physicochemical prediction, used only for small molecules and only where clinical pharmacokinetics and B3DB are both empty. The agents it is applied to, and their predicted probabilities, are in `tier3_applied.md`.

Two limits survive having the structures. The descriptors are tumour-agnostic and say nothing about efflux liability, which is the mechanism that demoted the CDK4/6 inhibitors on clinical evidence, so a compound can score well here and still be pumped out at the barrier. And they are undefined for antibodies and antibody-drug conjugates, so the four unresolved biologics are outside the predictor's domain regardless.
