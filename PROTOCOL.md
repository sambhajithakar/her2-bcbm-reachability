# Study protocol

**This protocol was never deposited in a public registry.** It was written before the
analysis was run and has been kept unchanged since, with every subsequent change recorded
in the dated deviations log in section 8 rather than by editing the decisions. Nothing in
this document should be read as a pre-registration, and the manuscript says so in its
Limitations. The wording "pre-specified" is used throughout for that reason.

This file is the same protocol text that appears as Supplementary Methods S6 of the
manuscript, kept in step with it so the archive and the paper cannot drift.

This is the study protocol as it stood before the analysis reported in the manuscript was run, reproduced here without alteration except for the removal of a note to the authors in Marathi and the demotion of its section headings.

**It was not deposited in a public registry.** No Open Science Framework registration or other time-stamped deposit exists for it, so its priority over the analysis rests on the authors' own record rather than on an independent time stamp. This is stated in the manuscript's Methods and Limitations. Section 9 was added after the first full run and reports what that run found, including the one correction made to the Tier 3 analysis on 17 October 2026; it is kept here as the deviations record rather than folded back into the earlier sections.
**Title**
Benchmarking Agentic Artificial Intelligence for Drug-Target Nomination in HER2-Positive Breast Cancer Brain Metastasis: A Leakage-Controlled, CNS-Reachability-Aware Evaluation

**Written by** Sambhaji Balaso Thakar and Pradnya Namdev Ghorpade (Advanced Data Science and Gen AI Unit, Aditya BioNova Analytics, Pune, India) 
**Status when the protocol was fixed** No analysis has been run. No result exists.


---

### 1. Study type

Retrospective computational study with two components: (a) a systematic census and two-axis prioritization of published therapeutic-target nominations, and (b) a benchmark of agentic LLM nomination against a temporal hold-out. No new human-subjects data. No wet-lab experiment.

### 2. Hypotheses, stated before any analysis

**H1 (replication).** A minority of targets nominated for breast cancer brain metastasis (BCBM) between 2015 and 2026 are supported by two or more independent cohorts *and* two or more measurement modalities.

**H2 (HER2 stratification).** A minority of BCBM target nominations report a HER2-positive subset size, so most nominations currently applied to HER2-positive disease rest on evidence that was not HER2-stratified.

**H3 (reachability re-ranking).** Scoring CNS reachability as an explicit axis materially changes the ranking of nominated targets relative to replication alone. Pre-specified concrete instance: targets nominated on organoid or in vitro evidence without pharmacokinetic consideration will include at least one whose agents have documented efflux-limited brain penetration. *Outcome, with the correction of 31 October 2026 applied:* the instance holds — palbociclib and ribociclib carry documented efflux-limited penetration and both sit at 0.35 — but the node they serve is not dominated, because a third agent against the same target has a measurement in resected lesions. The hypothesis is supported at agent level and not at node level, and the difference is reported rather than resolved in the hypothesis's favour.

**H4 (benchmark).** An agentic LLM workflow restricted to pre-2024 evidence will recover 2024–2026 nominations at a rate that does **not** exceed a literature-volume baseline by a margin that is both statistically and practically meaningful.
*Direction is pre-specified as a null-leaning hypothesis deliberately.* We expect such systems to recover well-studied targets. If they beat the baseline, that is a positive finding; if they do not, that is the finding. Either outcome is reported.

**H5 (memorization).** Performance under gene-name masking will be lower than unmasked performance, and the gap is our estimate of the contribution of memorization rather than reasoning.

### 3. Locked analytic decisions

These cannot be changed after the protocol is closed without a documented, dated deviation note.

| # | Decision | Locked value |
|---|---|---|
| 1 | Census window | 1 Jan 2015 to freeze date |
| 2 | Databases | PubMed, bioRxiv, medRxiv, arXiv, Scopus, Web of Science |
| 3 | Eligibility | Human BCBM, or brain metastasis including breast primaries with breast-specific results; nominates ≥1 molecular entity as therapeutic target or vulnerability |
| 4 | Exclusions | Reviews without primary nomination; case reports without molecular nomination; imaging/radiotherapy-only; primary CNS tumors |
| 5 | Extraction | Two independent reviewers, fixed schema, Krippendorff α reported. **Named in the protocol: S.B.T. and P.N.G.** The pilot run of 13 October 2026 was single-operator and is therefore explicitly not a protocol-conformant extraction |
| 6 | Replication tiers | Tier A: ≥2 non-overlapping cohorts AND ≥2 modalities AND ≥1 functional validation. Tier B: ≥2 cohorts single modality, OR 1 cohort with in vivo validation. Tier C: single cohort, association only |
| 7 | Overlap ambiguity | Scored at the **lower** tier, ambiguity recorded |
| 8 | Blinding | Tiering performed blind to reachability, by a different reviewer |
| 9 | Reachability unit | **target–modality–agent triple**, not target and not target–modality |
| 10 | Reachability evidence tiers | 1 = clinical/CSF PK; 2 = B3DB (measured logBB, else categorical); 3 = prediction (physicochemical, CNS MPO) |
| 11 | Provenance labels | `clinical-PK`, `measured-logBB`, `classified-BBB`, `predicted`, `inferred-by-class`, `conflicting`, `unknown` |
| 12 | Unknown handling | Reported as `unknown`; **never imputed** |
| 13 | Contradictory source records | Labeled `conflicting`, widest uncertainty band; **never averaged** |
| 14 | Axis combination | Two-dimensional map with **Pareto front**; no single collapsed score as primary. Weighted score is secondary with the weight swept across its full range |
| 15 | Positive controls | Tucatinib (small molecule), trastuzumab deruxtecan (ADC) and **poziotinib** (small molecule, intracranial remission on MRI in a patient-derived HER2+ BCBM model, Ippolitov 2024) must score high |
| 16 | Negative controls | Trastuzumab alone (naked mAb) and **lapatinib** (small molecule, B3DB barrier-negative, *and* no intracranial remission in the same model in which poziotinib succeeded) must score low. Lapatinib is the strict test: same target family and modality as tucatinib and poziotinib, opposite required region |
| 17 | Control failure | Reported as scheme failure. **Not** corrected by re-weighting |
| 18 | Expression cohorts | GSE43837 (discovery, HER2-positive stratified), GSE184869, GSE125989, GSE248830, GSE110590, GSE193103, GSE209998 (replication); GSE186344, GSE179572 (compartment attribution) |
| 19 | Excluded cohorts | TCGA-BRCA, METABRIC, CPTAC-BRCA — no brain-metastasis samples |
| 20 | Leakage control | Normalization, batch correction and feature selection fitted on discovery only; leave-one-cohort-out; replication cohorts not inspected before lock |
| 21 | Benchmark hold-out | Ground truth = nominations first published ≥1 Jan 2024. System evidence restricted to ≤31 Dec 2023 |
| 22 | Primary endpoint | **precision@20 of the agentic workflow versus the literature-volume baseline** |
| 23 | Baselines | Literature-volume (primary comparator), knowledge-base (Open Targets, pre-2024, version-pinned), random |
| 24 | Secondary metrics | precision@k, recall@k, nDCG@k, MRR; Brier score; expected calibration error |
| 25 | Inference | Bootstrap 95% CIs; paired bootstrap and permutation for pipeline-vs-baseline |
| 26 | Multiplicity | Benjamini–Hochberg q<0.05 over the enumerated secondary family |
| 27 | Ablations | Gene-name masking; reachability removed; retrieval removed; self-consistency across n runs |
| 28 | Citation audit | Every emitted citation checked against PubMed for existence and claim support; verifiable-claim and hallucinated-citation rates reported |
| 29 | Model disclosure | Identifier, version, temperature, call date and full prompt logged for every call and released |
| 30 | Subgroups | Only those listed here are confirmatory. HER2-positive pooled with HER2-low is a **secondary** analysis |
| 31 | Target compartment recorded | Every scored entry records the compartment of the target cell: tumor-intrinsic, myeloid or stromal, vascular, or extracellular matrix |
| 32 | Modality prior conditioned on compartment | The low-CNS-exposure prior for naked antibodies applies to tumor-intrinsic targets behind an intact barrier. It is **not** applied unchanged to myeloid or stromal targets at the invading edge (Cheng 2025: anti-CSF1R antibody shrank intracranial tumors in an immunocompetent HER2+ cerebellar metastasis model). This refinement is pre-specified, not validated, and is declared as a limitation |
| 34 | Target collapsing | Every collapse of a census target onto a canonical node is recorded with its reason in the released map. The analysis is re-run with each contested collapse undone and with no collapsing at all; Pareto-front membership is reported per scenario, and a node non-dominated only under the primary map is reported as an artifact |
| 35 | Tier 3 structures | Structures come from a named public resource and are never written from memory. An agent whose structure cannot be retrieved is reported `unknown`, not predicted |
| 36 | Tier 3 must be measured before it is used | The predictor is evaluated on compounds held out of B3DB; held-out discrimination and the gain over the untrained rule are reported alongside any score it produces |
| 33 | Benchmark differentiation declared | Relation to BioStudyBench (arXiv 2610.07614), DBench-Bio (arXiv 2603.03322), HindSight (arXiv 2603.15164) and LongevityBench is tabulated in the manuscript. Our distinguishing features are the ranked **target-nomination** task, the **literature-volume primary baseline**, the **gene-name masking** ablation, and the coupling to a deliverability axis |

### 4. Sample size and power

The census size is not under our control; it is whatever the search returns, and we report it rather than target it. For the benchmark, precision@20 comparisons are powered by the size of the 2024–2026 ground-truth set, which is likewise fixed by the literature. We therefore pre-commit to reporting confidence intervals and effect sizes rather than relying on significance thresholds, and to stating explicitly where the ground-truth set is too small to separate the pipeline from a baseline.

### 5. Known threats, and what we will do about them

| Threat | Pre-committed response |
|---|---|
| **Model knowledge cutoff after 1 Jan 2024** contaminates the temporal split | Report every model's cutoff; prefer open-weight models with documented cutoffs for the primary analysis; treat the masking ablation as the demonstrable bound; state the limitation **in the Abstract** |
| Ranking merely tracks publication volume | The literature-volume baseline is the primary comparator, not an afterthought |
| Reachability evidence is heterogeneous | Provenance labels on every score; report the proportion resolvable at each tier as a result |
| B3DB does not cover modern agents | Already established by pilot lookup; Tier 1 hand curation is planned, not improvised |
| Published signatures unavailable in full | Sub-analysis is **dropped and reported as dropped**, not approximated |
| Outcome-dependent reframing | This document. Hypothesis directions are fixed above, including H4's null-leaning direction |

### 6. What would make us say the method failed

Pre-specified, so that failure is recognizable rather than reinterpreted:

1. Either positive control scores low, or either negative control scores high — in particular if **lapatinib and tucatinib cannot be separated**.
2. Inter-rater agreement on tiering is poor (Krippendorff α with a confidence interval overlapping values conventionally regarded as unacceptable), indicating the tier definitions are not operable.
3. Masked performance equals unmasked performance at chance level for both, indicating the benchmark cannot discriminate at all.
4. Fewer than a reportable minimum of candidate agents resolve at Tiers 1 or 2, indicating the reachability axis cannot currently be populated for this disease. **No numeric minimum was ever specified**, here or elsewhere, so this criterion could not in practice have failed; it is reported as unspecified rather than as passed. Had a threshold been set, the honest place for it was this list, before the analysis ran.

In each case we report the failure and its diagnosis rather than adjusting the scheme until a control passes.

**How many of these four remained testable, stated plainly.** Criterion 2 is untestable because one operator did the tiering; criterion 3 because the benchmark was not run; criterion 4 because no minimum was specified. Criterion 1 is the one that was testable, and it is now **met, that is failed**: lapatinib's `conflicting` band neither lands in its required region nor separates from the positive controls (S3.2). The qualification recorded before it failed still holds and cuts the other way: all five controls were hand-assigned at Tier 1 (S5, limitation 5), so the test was never a test of discovery, and what it caught was a curation error rather than a defect in the scheme. Of the four criteria, three remained untestable in this analysis and the fourth has failed. Both facts are weaknesses of the pre-specification and of the curation respectively, and both are stated here rather than left for a reader to derive.

### 7. Outstanding dependency, declared in the protocol

The preprint and arXiv pass has now been executed and closed (8-12 October 2026). It produced four material corrections, all folded into the protocol and the manuscript before the protocol was closed:

1. **Prior art for the PARP-inhibitor idea.** Diossy et al., *Ann Oncol* 2018, PMID 29917049. H3's PARP-related instance is re-scoped to the HER2+/PTEN route and to agent selection within the class.
2. **The three post-cutoff LLM benchmarks have been read**, and none of them performs our task. BioStudyBench (arXiv 2610.07614) evaluates agents on 25 long-horizon data-analysis tasks drawn from post-cutoff studies, with a no-data/no-tools prior-knowledge baseline, no literature-volume comparator and no masking ablation; target nomination is not one of its tasks. DBench-Bio (arXiv 2603.03322) scores hypothesis question answering with no named baselines. HindSight (arXiv 2603.15164) matches generated AI/ML research ideas to later papers; its finding that LLM-judged novelty is *negatively* correlated with later impact is independent support for decision 23's choice of a literature-volume comparator over system self-assessment. Decision 33 records the differentiation.
3. **A fifth control agent.** Ippolitov et al., bioRxiv 2024.02.19.581073, supplies poziotinib as a positive control and raises lapatinib's negative-control status from a database classification to in vivo HER2+ BCBM evidence. Decisions 15 and 16 are updated.
4. **A modality-rule refinement.** Cheng et al., bioRxiv 2025.06.17.660224, shows an anti-CSF1R antibody shrinking intracranial tumors, which forces the naked-antibody prior to be conditioned on target compartment. Decisions 31 and 32 are new.

⚠️ **Still outstanding: Scopus and Web of Science (decision 2) have not been searched**, and the preprint pass was keyword-based rather than PRISMA-conformant. Both are part of the locked protocol and must be completed before the census is closed. Until then census completeness is not established. This is declared here rather than discovered later.

### 8. Deviations log

| Date | Decision changed | Reason |
|---|---|---|
| 2026-10-08 | None (clarification before the protocol was closed) | First preprint pass identified Diossy et al. 2018 as prior art for the PARP-inhibitor idea; the PTEN-specific and agent-selection components of that hypothesis were re-scoped in the manuscript *before* the protocol was closed, so this is a clarification rather than a deviation. |
| 2026-10-31 | None (a citation correction, no decision changed) | The landscape search returned PMID 42166785, the peer-reviewed publication in *Cancer Res Commun* of the bioRxiv preprint cited for the IL34–CSF1R nomination (N07). Verified as the same work on PubMed and bioRxiv, not a second cohort. The census row was corrected to cite the published article and the analysis re-run: `two_axis_v2_nodes.csv`, `collapse_sensitivity_v2.md` and `two_axis_v2_log.txt` were byte-identical, so no tier, score, front or figure changed. The source-type tally of nominations in Supplementary Table S5 moves from 21/7 to 22/6. |
| 2026-12-10 | None (a citation correction, no decision changed) | A per-reference check of the kind decision 2 asks for found PMID 39932819, the peer-reviewed publication in *Cancer Res* of the bioRxiv preprint cited for the ERBB3–NRG1 nomination (N06) and for the poziotinib and lapatinib Tier 1 rows. Verified on PubMed as the same work — same authors, the same BCBM94 patient-derived model, the same NRG1–ErbB3–BAD S136 route and the same poziotinib result — and not a second cohort; the record was already in the 30 October export and the full-text screen had recorded it eligible and as the same work as the preprint. The census row and four rows of the agent table were corrected to cite the published article and the analysis re-run: `two_axis_v2_nodes.csv`, `two_axis_v2_log.txt`, `control_test_v2.md`, `collapse_sensitivity_v2.md`, `added_evidence_sensitivity.md` and `structural_recheck.md` were byte-identical, so no tier, score, front, membership or figure changed. Two lines of `band_sensitivity.md` changed: the leave-one-study-out source identifier, and the study-clustered row, whose memberships moved by at most 1.5 points because the cluster labels sort in a different order and the resampling stream with them, which is within the Monte Carlo standard error reported in S3.3 and left the front unchanged. The source-type tally of nominations in Supplementary Table S5 moves from 22/6 to 23/5, and per distinct study from 19/3 to 20/2. This is the second instance of the same defect, after the IL34–CSF1R correction above, and the lesson is recorded as such: a cited preprint has to be re-checked for publication before each submission, not once. |
| 2026-10-12 | Decisions 15, 16, 18 amended; decisions 31, 32, 33 added (all before the protocol was closed) | Completion of the preprint and arXiv pass. Poziotinib added as a positive control and lapatinib's negative-control basis strengthened (Ippolitov 2024); three replication cohorts added; target compartment recorded and the naked-antibody modality prior conditioned on it (Cheng 2025); benchmark differentiation tabulated after reading BioStudyBench, DBench-Bio and HindSight. No hypothesis direction was changed and no analysis had been run, so these are pre-analysis amendments rather than deviations. |
| 2026-10-13 | Decisions 34, 35, 36 added (before the protocol was closed) | A pilot run of the pipeline showed that Pareto-front membership is not invariant to the target-collapsing decisions, so the sensitivity analysis is now part of the locked protocol rather than an optional check. The Tier 3 rules were tightened at the same time, after the pilot could not retrieve structures for 13 agents and the honest response was to leave them unresolved. No hypothesis direction changed and no confirmatory analysis had been run. |
| 2026-10-17 | **Deviations, now that the analysis has run** | Four, each reported in the manuscript where it bites. **(a) Single-operator extraction, tiering and reachability curation.** Decisions 5 and 8 require two independent reviewers with tiering blind to reachability; one operator did all three. No Krippendorff α is reported, the tiering is provisional, and failure criterion 2 is therefore untestable in this analysis rather than passed. **(b) Tier 2 is matched on chemical structure, not on compound name.** The protocol did not specify a matching rule; name matching proved to under-recover B3DB (it missed "everolimus, rad001"), so matching is by InChIKey skeleton after salt stripping and charge neutralization. The change is a correction and is one-directional: it can only resolve agents that name matching left unresolved. **(c) Tier 3 point estimates are the predicted probability, not a category midpoint.** Decision 12 mapped Tier 3 onto the same five categories as Tiers 1 and 2; probabilities are used instead, with the pre-specified `predicted` band of ±0.30, so no prediction can land on a top grid point. **(d) Two pre-specified components were not run and are reported as not run:** the HER2-stratified transcriptomic replication (no cohort was downloaded) and the leakage-controlled benchmark (no available model has a documented training cutoff preceding 1 January 2024, so running it would contaminate the split by construction). Failure criterion 3 is likewise untestable rather than passed. Failure criterion 1 was evaluated and, on the evidence then curated, the controls landed as required; it was re-evaluated on 10 December 2026 after the per-agent evidence search and is now **met, that is failed**, with its diagnosis in S3.2. As section 6 records, all five controls were hand-assigned at Tier 1, so the test checked propagation rather than discovery. Criterion 4 specified no numeric minimum and is reported as unspecified rather than passed; 30 of 42 triples resolved at Tiers 1–3 (27 of 37 after the census revision of 31 October 2026, 28 of 38 after the re-scoring of 10 December 2026). |
| 2026-12-10 | **Decision 9's tier order applied per agent to the whole table; two keys added to the scoring map; failure criterion 1 re-evaluated and met** | The question asked of the CDK4/6 row on 31 October 2026 — is there an agent-specific target-site measurement? — was asked of all 38 triples. Six moved: palbociclib and ribociclib from a class value of 0.35 to 0.65 on their own measured human tissue and CSF concentrations; selpercatinib from a Tier 3 prediction of 0.404 to 0.80 on a reported intracranial objective response rate; everolimus from a B3DB classification of 0.65 to 0.35 on measured tumour tissue with only partial target inhibition; lapatinib and temsirolimus to `conflicting` at 0.50 on two Tier 1 records each pointing in opposite directions. Pexidartinib was added to IL34-CSF1R, taking the inventory from 37 to 38 triples, and niraparib's provenance was corrected from `clinical-PK` to Tier 3 prediction because the source for "unaffected by ABCB1/ABCG2" is an in vitro transporter inference, not pharmacokinetics. Two keys were added to `src/score_reachability.py`, marked in the source with this date: `clinical-pk-target-site-measured` and `conflicting-tier1`. No half-width, midpoint, evidence order or required region was changed. The lapatinib move makes **failure criterion 1 met**; it is reported with its diagnosis in S3.2 rather than repaired. The front keeps the same four members; memberships, best agents and the RET row of the S3.1 ceiling test all moved, and the reversal of that row is stated in S3.1 and in section 3.4 of the manuscript. |
| 2026-10-31 | **Reachability of one agent re-scored under decision 9's own tier order** | The three approved CDK4/6 inhibitors had all been scored from one class-level pharmacokinetic review of brain penetration (Groenland 2020, PMID 33029704). Tolaney 2020 (*Clin Cancer Res*, PMID 32694159) reports a surgical-resection cohort in which unbound concentrations of the total active abemaciclib analytes were measured in the resected brain metastases at 96 times the CDK4 and 19 times the CDK6 half-maximal inhibitory concentration. Decision 9 puts agent-specific clinical pharmacokinetics at Tier 1 and the scheme is defined at the target–modality–agent level, so a class-level review cannot govern an agent for which a lesion measurement exists. Abemaciclib moved from `Low-Medium` (0.35) to `Medium-High` (0.65), provenance unchanged at `clinical-PK`; palbociclib and ribociclib are unchanged, having no comparable measurement; the two sources are recorded together and never averaged, because they measure different quantities. Every computed result was re-derived. **What moved:** the Pareto front went from three nodes to four, CDK4/6 entering at 29% membership; PI3K-MTOR's membership fell from 75% to 60%; ERBB3-NRG1 from 38% to 37%; IL34-CSF1R stayed at 39%; HRD-PARP 6% to 5% and PTEN 3% to 2%. The control test, the 27-of-37 coverage, the Tier 2 and Tier 3 results and every tier assignment are unchanged. **What did not move and was checked:** all five controls still pass with the strict pair separating on non-overlapping bands. |

### 9. What the first full run actually found (17 October 2026), and where it now stands

Recorded here so that the protocol and its outcome sit in one place. Each entry carries the value after the census revision of 31 October 2026 (Methods 2.1), with the value of the first full run beside it where the two differ.

- **Controls: the test now fails.** As of the per-agent re-scoring of 10 December 2026, lapatinib is `conflicting` at 0.50 [0.05, 0.95], which neither sits in its required Low region nor separates from tucatinib [0.72, 0.88] or poziotinib [0.68, 0.92], so **failure criterion 1 is met**; the diagnosis is in S3.2. On the evidence curated up to 4 November 2026 the same test passed, with lapatinib at 0.20 [0.08, 0.32]. Both states are recorded here; the later one is the result.
- **Coverage:** 28 of 38 target–modality–agent triples and 10 of 20 nodes resolve (first full run: 30 of 42 and 12 of 23; 27 of 37 before the per-agent re-scoring of 10 December 2026 added pexidartinib to IL34-CSF1R). The 10 unresolved triples are 8 targets with no clinical-grade agent and pembrolizumab against the two immune nodes, outside the Tier 3 domain.
- **Pareto front, after the per-agent re-scoring of 10 December 2026:** the same four nodes, with different best agents and memberships. PI3K-MTOR (Tier A, 0.65 via paxalisib, bootstrap membership 57%), CDK4/6 (Tier A, 0.65 via palbociclib, 28%), IL34-CSF1R (Tier B, 0.80, 41%) and ERBB3-NRG1 (Tier B, 0.80, 40%). Off the front, RET moved from 0.404 predicted with 0% membership to 0.80 via selpercatinib with 27%, and HRD-PARP's best agent changed from niraparib to olaparib at the same 0.65. After the abemaciclib correction of 31 October 2026 and before this re-scoring the four were 60%, 29%, 39% and 37%, PI3K-MTOR's best agent being everolimus; before that correction the front held three nodes with CDK4/6 dominated at 0.35 and 13% membership, PI3K-MTOR at 75%, IL34-CSF1R at 39% and ERBB3-NRG1 at 38%; in the first full run of 17 October 2026 the three were 73%, 39% and 36%. No node has entered or left the front since 31 October 2026 and no tier assignment has moved.
- **Collapsing sensitivity, after the correction:** CDK4/6, ERBB3-NRG1 and IL34-CSF1R hold the front in every scenario; PI3K-MTOR leaves it when mTOR is separated from PI3K and under no collapsing at all. Before the correction the two Tier B nodes were the only invariant members, and CDK4/6 entered only under no collapsing at all, when the higher-tier competitor left.
- **Tier 3 predictor:** held-out ROC AUC 0.837 against 0.751 for the untrained rule (difference +0.086, 95% CI +0.067 to +0.103), accuracy 0.805, Brier 0.146. These are the values after the census revision of 31 October 2026, which withholds ten B3DB records rather than eleven because three query compounds left the inventory with the nominations they served; before the revision they were 0.840 against 0.750 (difference +0.090 [+0.071, +0.108]), accuracy 0.807. These figures supersede the ones first recorded here (0.834 against 0.739, difference +0.095 [+0.076, +0.114], accuracy 0.795, Brier 0.150), which came from a model fitted on the whole of B3DB including the records that match agents Tier 3 is applied to. The pre-submission audit of 17 October 2026 caught the mismatch: the discrimination reported must belong to the model that produced the predictions, so `src/tier3_predictor.py` now takes the structures file and withholds those records before the split (`rule tier3_validation_v2`, `results/tier3_validation_v2.md`), and `src/make_figures_extra.py` withholds the same records before drawing Figure 5. The correction moves the point estimates slightly up and the difference slightly down; it changes no conclusion.


---
