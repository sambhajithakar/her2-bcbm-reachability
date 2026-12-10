# Tier 3 applied: the agents Tiers 1 and 2 could not reach

Run 17 October 2026, seed 20261013. Structures from ChEMBL (`data/structures.csv`), fitted on B3DB with every query compound removed from the training set.

## Integrity checks

- Structures retrieved: 19. Parsed by RDKit: 19.
- InChIKey recomputed from each SMILES and compared with the identifier ChEMBL returned: all 19 agree.
- Query compounds already present in B3DB, therefore left at Tier 2 and not predicted: alpelisib, everolimus, lapatinib, rosuvastatin, temsirolimus.
- B3DB records removed from the training set because they match a query compound: 7. Training n = 7798.

## Predictions

| agent | target | P(BBB+) | band | ChEMBL |
|---|---|---|---|---|
| niraparib | HRR/PARP | 0.573 | [0.27, 0.87] | CHEMBL1094636 |
| niraparib | PTEN | 0.573 | [0.27, 0.87] | CHEMBL1094636 |
| bemcentinib | AXL | 0.524 | [0.22, 0.82] | CHEMBL3809489 |
| capivasertib | PTEN | 0.340 | [0.04, 0.64] | CHEMBL2325741 |
| neratinib | ERBB2 | 0.322 | [0.02, 0.62] | CHEMBL180022 |

## How to read these

Every row carries the `predicted` provenance label and the widest band short of `conflicting`, because a prediction is weaker evidence than a measurement and weaker still than clinical pharmacokinetics. The held-out discrimination of this predictor is 0.834 ROC AUC (`tier3_validation.md`), against 0.739 for the untrained CNS-MPO-style rule, so these numbers are informative but should not be read as equal in standing to the Tier 1 scores they sit beside on the map.

Two limits survive having the structures. The descriptors say nothing about efflux liability, which is the mechanism that demoted the CDK4/6 inhibitors on clinical evidence, so a compound can score well here and still be pumped out at the barrier. And they are undefined for antibodies and antibody-drug conjugates, so the four unresolved biologics stay `unknown` by design, not by accident.
