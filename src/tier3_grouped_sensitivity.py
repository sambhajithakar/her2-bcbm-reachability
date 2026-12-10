#!/usr/bin/env python3
"""Duplicate-structure sensitivity analysis for the Tier 3 predictor.

B3DB aggregates measurements from many primary sources, so one compound can
appear as several records. A stratified random split can therefore put a
compound's structural twins on both sides of the split, and the held-out
discrimination is then measured partly on structures the model has already
seen. This script quantifies that overlap and re-fits under a grouped split in
which every InChIKey skeleton is assigned wholly to one partition.

Everything else is held fixed against `tier3_predictor.py`: same descriptors,
same untrained comparator, same 70/30 ratio, same seed, same withholding of
records that match a query compound.

Usage: tier3_grouped_sensitivity.py B3DB_CLASSIFICATION_TSV STRUCTURES_CSV OUT_MD
"""
import sys

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupShuffleSplit, train_test_split
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from tier3_predictor import (SEED, cns_mpo_like, featurize, load,
                             query_skeletons, skeleton_of)


def fit_and_score(X_train, y_train, X_test, y_test):
    rule = np.array([cns_mpo_like(row) for row in X_test])
    model = make_pipeline(StandardScaler(),
                          LogisticRegression(max_iter=5000, random_state=SEED))
    model.fit(X_train, y_train)
    proba = model.predict_proba(X_test)[:, 1]
    return roc_auc_score(y_test, proba), roc_auc_score(y_test, rule), proba, rule


def bootstrap_diff(y_test, proba, rule):
    rng = np.random.default_rng(SEED)
    diffs = []
    for _ in range(2000):
        idx = rng.integers(0, len(y_test), len(y_test))
        if len(np.unique(y_test[idx])) < 2:
            continue
        diffs.append(roc_auc_score(y_test[idx], proba[idx])
                     - roc_auc_score(y_test[idx], rule[idx]))
    return float(np.mean(diffs)), np.percentile(diffs, [2.5, 97.5])


def main():
    data_path, structures_path, out_path = sys.argv[1:4]
    smiles, labels, _names = load(data_path)

    queries = query_skeletons(structures_path)
    skeletons = [skeleton_of(s) for s in smiles]
    kept = [i for i, sk in enumerate(skeletons) if sk not in queries]
    withheld = len(smiles) - len(kept)
    smiles = [smiles[i] for i in kept]
    labels = [labels[i] for i in kept]
    skeletons = [skeletons[i] for i in kept]

    features, keep = [], []
    for i, smi in enumerate(smiles):
        vector = featurize(smi)
        if vector is not None:
            features.append(vector)
            keep.append(i)
    X = np.asarray(features)
    y = np.asarray([labels[i] for i in keep])
    groups = np.asarray([skeletons[i] or f"__unparsed_{i}" for i in keep])

    # Overlap under the split the manuscript actually reports.
    idx = np.arange(len(X))
    tr, te = train_test_split(idx, test_size=0.3, random_state=SEED, stratify=y)
    train_skeletons = set(groups[tr])
    overlap = float(np.mean([g in train_skeletons for g in groups[te]]))

    strat_model, strat_rule, strat_proba, strat_rulescore = fit_and_score(
        X[tr], y[tr], X[te], y[te])
    strat_diff, strat_ci = bootstrap_diff(y[te], strat_proba, strat_rulescore)

    gtr, gte = next(GroupShuffleSplit(n_splits=1, test_size=0.3,
                                      random_state=SEED).split(X, y, groups))
    assert not (set(groups[gtr]) & set(groups[gte])), "skeleton leaked across the grouped split"
    g_model, g_rule, g_proba, g_rulescore = fit_and_score(X[gtr], y[gtr], X[gte], y[gte])
    g_diff, g_ci = bootstrap_diff(y[gte], g_proba, g_rulescore)

    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("# Tier 3: duplicate-structure sensitivity analysis\n\n")
        fh.write(
            f"Usable records {len(X)}, of which {len(set(groups))} carry a distinct "
            f"InChIKey skeleton. {withheld} record(s) matching a query compound were "
            f"withheld before any split. Under the stratified random split the "
            f"manuscript reports, {overlap:.1%} of held-out records share a skeleton "
            f"with a record in the training partition.\n\n")
        fh.write("| split | logistic regression | untrained rule | difference (95% CI) |\n")
        fh.write("|---|---|---|---|\n")
        fh.write(f"| stratified random, as reported | {strat_model:.3f} | {strat_rule:.3f} | "
                 f"+{strat_diff:.3f} [+{strat_ci[0]:.3f}, +{strat_ci[1]:.3f}] |\n")
        fh.write(f"| grouped by InChIKey skeleton | {g_model:.3f} | {g_rule:.3f} | "
                 f"+{g_diff:.3f} [+{g_ci[0]:.3f}, +{g_ci[1]:.3f}] |\n\n")
        fh.write(f"Grouped split: held-out n = {len(gte)}, BBB+ base rate "
                 f"{y[gte].mean():.1%}, zero skeleton overlap verified.\n")
    print(f"stratified {strat_model:.3f}/{strat_rule:.3f}  grouped {g_model:.3f}/{g_rule:.3f}")
    print(f"records {len(X)} skeletons {len(set(groups))} overlap {overlap:.1%} withheld {withheld}")


if __name__ == "__main__":
    main()
