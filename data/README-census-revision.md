# The census revision of 31 October 2026

`census.csv` holds 28 nominations. `census_superseded_31nominations.csv` holds the 31
nominations analysed in the version of this work prepared to 30 October 2026, and is kept
so the revision can be inspected rather than taken on trust.

**What was removed, and why.** The title-and-abstract screen of the logged PubMed search of
29–30 October 2026 applied the eligibility criteria of Supplementary Methods S2.1 to the
records that search returned. Three nominations in the earlier census came from studies those
criteria exclude:

| id | target | study | PMID | exclusion |
|---|---|---|---|---|
| N20 | TROP2/HER3/B7-H3 | Coy 2024, *Neuro Oncol* | 37870091 | cohort is primary CNS tumours, not brain metastases |
| N14 | TGFB1 macrophage axis | Khatri 2026, *iScience* | 42666958 | brain-metastasis cohort pooling primaries, no breast-specific result |
| N12 | MEK/ERK | Abboud 2026, *Neuro Oncol* | 42799678 | brain-metastasis database analysis, no breast-specific result |

Each was the only nomination supporting its canonical node, so the ADC antigen panel,
TGFB1-macrophage and MEK-ERK nodes leave the map with them: 23 nodes become 20.

**What else was removed, to keep the inputs consistent.** `agents.csv` lost the five agents
that served only those three targets (trametinib, selumetinib, sacituzumab-govitecan,
patritumab-deruxtecan, galunisertib), taking the triple inventory from 42 to 37;
`agent_target_map.csv` lost their three mappings; `structures.csv` lost the three small
molecules among them, taking it from 22 to 19. Nothing else in any input file changed.

**What changed in the results.** The Pareto front did not: PI3K-MTOR, IL34-CSF1R and
ERBB3-NRG1 hold it, and the collapse-sensitivity conclusion is unchanged. Bootstrap membership
percentages move by at most two points. Two Tier 3 predicted scores move in the third decimal
(olaparib 0.550 to 0.549, capivasertib 0.340 to 0.339) because three fewer query compounds are
withheld from the predictor's training set; for the same reason the Tier 3 held-out ROC AUC
moves from 0.840 to 0.837 and the untrained rule from 0.750 to 0.751.

**Who decided.** The authors, on 31 October 2026, choosing to apply the stated criteria rather
than restate them. The alternative considered and rejected was to keep the three nominations
under a dated declared deviation.
