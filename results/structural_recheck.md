# Reachability re-scored with retrieved structures

Run 17 October 2026, re-run 10 December 2026 on the amended agent table. Structures from ChEMBL (`data/structures.csv`), B3DB matched on the InChIKey skeleton after salt stripping and charge neutralisation.

- Structures accepted: 19 of 19.
- B3DB indexed on structure: 4019 distinct skeletons.
- Query compounds found in B3DB by structure: 7 (alpelisib, atorvastatin, everolimus, lapatinib, rosuvastatin, talazoparib, temsirolimus).
- Query compounds absent from B3DB: abemaciclib, bemcentinib, capivasertib, neratinib, niraparib, olaparib, palbociclib, paxalisib, poziotinib, ribociclib, selpercatinib, tucatinib.
- B3DB training records withheld because they match a query compound: 10. Tier 3 training n = 7795.
- **Triples resolving on reachability: 23 of 38 before, 28 of 38 after.**

## Every score that changed

| agent | target | was | now | why |
|---|---|---|---|---|
| neratinib | ERBB2 | unknown (unknown) | predicted (predicted) | Tier 3 applied |
| capivasertib | PTEN | unknown (unknown) | predicted (predicted) | Tier 3 applied |
| niraparib | PTEN | unknown (unknown) | predicted (predicted) | Tier 3 applied |
| niraparib | HRR/PARP | unknown (unknown) | predicted (predicted) | Tier 3 applied |
| bemcentinib | AXL | unknown (unknown) | predicted (predicted) | Tier 3 applied |

## What this does and does not fix

The matching fix is a correction, not a new result: name matching was under-recovering B3DB, and any count of unresolved agents from the 13 October run is therefore an overcount. Tier 3 is a genuine extension of coverage, but it is prediction, labelled as such and carrying the widest band short of `conflicting`, and it is applied to no antibody or ADC because the descriptors are undefined for them.
