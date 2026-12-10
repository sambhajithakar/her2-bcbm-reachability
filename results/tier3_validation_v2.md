# Tier 3 predictor: fitted, and measured on held-out compounds

Source: B3DB classification set. 7797 labelled records, 7795 parsed by RDKit (100.0%). Stratified 70/30 split, seed 20261013. Held-out n = 2339, BBB+ base rate 63.5%. 10 record(s) whose InChIKey skeleton matches an agent the predictor is applied to were removed before the split, so the discrimination below belongs to the same model that produces the applied predictions.

| predictor | held-out ROC AUC |
|---|---|
| CNS-MPO-style rule (no training data) | 0.751 |
| Logistic regression on the same 7 descriptors | 0.837 |

Difference in AUC (regression minus rule), bootstrap 95% CI: +0.086 [+0.067, +0.103].

Logistic regression also: accuracy 0.805 at a 0.5 threshold, Brier score 0.146.

Standardised coefficients (positive favours BBB+): MW +0.082, cLogP +0.164, TPSA -1.734, HBD -0.512, HBA +0.448, RotB -0.366, ArRings -0.292.

Calibration on the held-out split, by quantile bin:

| mean predicted | observed BBB+ fraction |
|---|---|
| 0.064 | 0.089 |
| 0.316 | 0.249 |
| 0.572 | 0.526 |
| 0.696 | 0.752 |
| 0.777 | 0.842 |
| 0.839 | 0.857 |
| 0.889 | 0.869 |
| 0.935 | 0.901 |

## What this predictor is, and what it is not

Tier 3 is the last resort in the registered order: physicochemical prediction, used only for small molecules and only where clinical pharmacokinetics and B3DB are both empty. The agents it is applied to, and their predicted probabilities, are in `tier3_applied.md`.

Two limits survive having the structures. The descriptors are tumour-agnostic and say nothing about efflux liability, which is the mechanism that demoted the CDK4/6 inhibitors on clinical evidence, so a compound can score well here and still be pumped out at the barrier. And they are undefined for antibodies and antibody-drug conjugates, so the four unresolved biologics are outside the predictor's domain regardless.
