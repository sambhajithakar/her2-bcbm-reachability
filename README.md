# Provenance-aware prioritization of therapeutic targets in breast cancer brain metastasis

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23436838.svg)](https://doi.org/10.5281/zenodo.23436838)

Analysis archive for the manuscript **"Provenance-Aware Computational Prioritization of
Therapeutic Targets in Breast Cancer Brain Metastasis: Integrating Biological Replication
and CNS Reachability"**, prepared for the *Journal of Neuro-Oncology*.

Every number reported in the manuscript comes from this pipeline. Nothing in the paper was
computed outside it.

> **Version 2.0.0 (10 December 2026) supersedes version 1.0.0 in substance, not only in
> wording.** Version 1.0.0 archived an earlier analysis of **31 nominations and 42 triples**
> prepared for a different journal; it is retained unchanged and stays citable at
> [10.5281/zenodo.23436839](https://doi.org/10.5281/zenodo.23436839). This version holds
> **28 nominations and 38 triples**, a per-agent re-search of the reachability evidence that
> moved six scores in both directions, three new sensitivity analyses, and a **control test
> that now fails**. If you are checking a number in the manuscript, check it against this
> version.

## Reproduce everything

```
conda env create -f environment.yml      # or: mamba env create -f environment.yml
snakemake --cores 1 --use-conda
```

Self-contained: B3DB is bundled (CC0), chemical structures are bundled as retrieved, and no
rule makes a network call. Outputs are written to `results/` and `results/v2/`, the latter
holding the five manuscript figures at **600 dpi**.

## Three results to know before reusing this

**The pre-specified control test fails, and that is a result, not a bug.**
`results/control_test_v2.md` reports `FAIL`. Lapatinib, the negative control, was scored
from a mouse intracranial efficacy result while a concentration measured in four resected
human brain metastases existed and had not been looked up (PMID 25015089). Two Tier 1
records in opposite directions are `conflicting` under the scheme's own rule, which forbids
averaging and carries the widest band, so the control no longer sits in its required region
and no longer separates from the positive controls. **No half-width, category midpoint,
evidence order or required region was changed in response.**

**The Pareto front is not robust to the aggregation rule.** Node reachability is the maximum
over the agents scored against a node. Under the median or the mean,
`results/aggregation_sensitivity.md` shows PI3K-MTOR and ERBB3-NRG1 leaving the front and RET
joining it. Every other encoding tested — band half-widths, category midpoints, within-band
distribution, study-clustered resampling, one shared draw per agent — leaves the
point-estimate front identical (`results/band_sensitivity.md`). The maximum is the
pre-specified rule; the median and mean runs are exploratory and labelled as such.

**Tier 3 predictions are extrapolations in scaffold space.**
`results/scaffold_validation.md` reports Bemis-Murcko scaffold-grouped cross-validation
(0.835, against 0.836 on a random split, so no scaffold memorisation) and a Williams leverage
applicability domain. All four agents Tier 3 is applied to sit inside the leverage domain and
**none shares a Bemis-Murcko scaffold with any training compound**. Earlier versions of this
archive described grouping by InChIKey skeleton as scaffold validation; that was wrong — an
InChIKey skeleton separates salts and stereoisomers of the same compound, not compounds that
share a ring system — and it is corrected here.

## What is here

| Path | What it is |
|---|---|
| `Snakefile` | The pipeline. Every reported result is a rule in it. |
| `environment.yml` | The pinned conda environment. |
| `environment-as-executed.txt` | The environment the 10 December 2026 run actually used, and how it differs from the pinned one. Read it before concluding that a number failed to reproduce. |
| `src/` | The analysis code: scoring, two-axis mapping, controls, collapsing, band, aggregation and scaffold sensitivity, the Tier 3 predictor and the figure scripts. |
| `data/census.csv` | The nomination census: **28** target nominations from 22 studies, 2016-2026, one row each, with cohort size, modality, HER2 stratification, evidence level, provisional tier and target compartment. |
| `data/census_superseded_31nominations.csv` | The 31-nomination census of version 1.0.0, kept so the revision is inspectable. |
| `data/agents.csv` | The agent table: **38** target-modality-agent triples with their Tier 1 evidence and source. Scoring happens at the triple, not the target. |
| `data/agent_target_map.csv` | Maps agent-table target labels onto canonical targets. |
| `data/target_map.csv` | The target-collapsing map, one note per decision. The sensitivity analysis contests each one. |
| `data/structures.csv` | ChEMBL identifiers and SMILES, as retrieved on 17 October 2026. |
| `data/b3db-raw/` | B3DB, bundled under CC0. See `LICENSE`. |
| `results/` | Every scoring output and log. Files ending `_v2` are the structure-matched run reported in the manuscript; the unsuffixed files are the name-matched pilot, kept so the difference is inspectable. |
| `results/v2/` | The five manuscript figures, 600 dpi. |
| `PROTOCOL.md` | The study protocol with its dated deviations log, identical to Supplementary Methods S6. **It was never deposited in a public registry.** |
| `.zenodo.json` | Metadata for the Zenodo record. |

## Two things to know before you reuse the method

**Tier 2 matches on chemical structure, not on compound name.** B3DB stores synonym lists in
its name field, so an exact-name lookup silently misses records — `"everolimus, rad001"` was
invisible to a search for `everolimus`. Matching on InChIKey skeleton after salt stripping
and charge neutralisation raised resolution from 23 to 28 of 38 triples. Any pipeline joining
curated chemistry to a target list on free-text names has this bug.

**Scoring a drug class is not scoring a drug.** Several agents were first scored from
class-level pharmacokinetic reviews. Asking the same question per agent on 10 December 2026
moved six of thirty-eight triples in both directions and broke the control test. An
*inspection* of the table is not a *search* of the literature.

## Citing

Archive DOI, all versions: [10.5281/zenodo.23436838](https://doi.org/10.5281/zenodo.23436838).
The snapshot accompanying the current manuscript is **version 2.0.0**,
[10.5281/zenodo.25074179](https://doi.org/10.5281/zenodo.25074179); version 1.0.0,
[10.5281/zenodo.23436839](https://doi.org/10.5281/zenodo.23436839), archives the superseded
analysis. See `CITATION.cff`. Please cite both the archive version you used and the paper it
supports.

## Licence

MIT for the code and for the data files we authored; bundled third-party data keep their own
terms. See `LICENSE`.
