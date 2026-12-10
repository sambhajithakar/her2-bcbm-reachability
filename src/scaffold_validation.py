#!/usr/bin/env python3
"""Bemis-Murcko scaffold-grouped validation of the Tier 3 predictor, and a
formal applicability-domain assessment of the agents it is applied to.

Written 10 December 2026, after a reviewer pointed out that grouping by
InChIKey skeleton is not scaffold validation. An InChIKey skeleton collapses
salts, charges and stereochemistry of the *same* compound; a Bemis-Murcko
scaffold collapses *different* compounds that share a ring system. Only the
second answers "does this model work on a ring system it has never seen?".

Three things are measured here:

  1. Scaffold-grouped cross-validation: GroupKFold over Bemis-Murcko scaffolds,
     so no scaffold appears in both the training and the evaluation side of any
     fold. Compared against a random split on the same data.
  2. Applicability domain: leverage (hat value) in the 7-descriptor space, the
     Williams h* = 3(p+1)/n threshold, and the Euclidean distance to the 5
     nearest training compounds in standardised descriptor space.
  3. The domain status of each agent Tier 3 is actually applied to, with its
     scaffold reported as present or absent from the training set.

Usage:
    scaffold_validation.py B3DB_CLASSIFICATION_TSV STRUCTURES_CSV OUT_MD [SCORES_V2_CSV]
"""
import csv
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from tier3_predictor import DESCRIPTORS, featurize, load, query_skeletons, skeleton_of

RDLogger.DisableLog("rdApp.*")
SEED = 20261013
N_FOLDS = 5
N_NEIGHBOURS = 5


def murcko(smiles):
    """Bemis-Murcko scaffold SMILES, or '' for an acyclic compound."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    except Exception:
        return None
    return Chem.MolToSmiles(scaffold) if scaffold is not None else ""


def leverages(X_train_scaled, X_query_scaled):
    """Hat values of the query rows against the training design matrix."""
    design = np.hstack([np.ones((len(X_train_scaled), 1)), X_train_scaled])
    query = np.hstack([np.ones((len(X_query_scaled), 1)), X_query_scaled])
    gram_inverse = np.linalg.pinv(design.T @ design)
    return np.einsum("ij,jk,ik->i", query, gram_inverse, query)


def main():
    data_path, structures_path, out_path = sys.argv[1:4]
    scores_path = sys.argv[4] if len(sys.argv) > 4 else None
    tier3_agents = set()
    if scores_path:
        with open(scores_path, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                if (row.get("provenance") or "").strip() == "predicted":
                    tier3_agents.add((row.get("agent") or "").strip())
    smiles, labels, names = load(data_path)

    # Withhold the query compounds themselves, exactly as the v2 Tier 3 run does.
    queries = query_skeletons(structures_path)
    kept = [i for i, smi in enumerate(smiles) if skeleton_of(smi) not in queries]
    withheld = len(smiles) - len(kept)
    smiles = [smiles[i] for i in kept]
    labels = [labels[i] for i in kept]

    X, y, scaffolds = [], [], []
    acyclic = 0
    for smi, label in zip(smiles, labels):
        vector = featurize(smi)
        scaffold = murcko(smi)
        if vector is None or scaffold is None:
            continue
        if scaffold == "":
            acyclic += 1
            scaffold = "<acyclic>"
        X.append(vector)
        y.append(label)
        scaffolds.append(scaffold)
    X = np.asarray(X, dtype=float)
    y = np.asarray(y)
    scaffolds = np.asarray(scaffolds)
    n_scaffolds = len(set(scaffolds))
    singletons = sum(1 for s in set(scaffolds) if (scaffolds == s).sum() == 1)

    def model():
        return make_pipeline(StandardScaler(),
                             LogisticRegression(max_iter=5000, random_state=SEED))

    # 1a. Scaffold-grouped cross-validation.
    grouped_aucs = []
    for train_idx, test_idx in GroupKFold(n_splits=N_FOLDS).split(X, y, groups=scaffolds):
        fitted = model().fit(X[train_idx], y[train_idx])
        proba = fitted.predict_proba(X[test_idx])[:, 1]
        if len(np.unique(y[test_idx])) == 2:
            grouped_aucs.append(roc_auc_score(y[test_idx], proba))

    # 1b. Random (scaffold-ignorant) cross-validation on the same data.
    random_aucs = []
    for train_idx, test_idx in StratifiedKFold(
            n_splits=N_FOLDS, shuffle=True, random_state=SEED).split(X, y):
        fitted = model().fit(X[train_idx], y[train_idx])
        proba = fitted.predict_proba(X[test_idx])[:, 1]
        random_aucs.append(roc_auc_score(y[test_idx], proba))

    # 2. Applicability domain, fitted on the whole withheld-query training set.
    scaler = StandardScaler().fit(X)
    X_scaled = scaler.transform(X)
    h_train = leverages(X_scaled, X_scaled)
    h_star = 3.0 * (X.shape[1] + 1) / len(X)
    inside_train = (h_train <= h_star).mean()

    # Held-out discrimination inside and outside the domain, scaffold-grouped.
    inside_true, inside_pred, outside_true, outside_pred = [], [], [], []
    for train_idx, test_idx in GroupKFold(n_splits=N_FOLDS).split(X, y, groups=scaffolds):
        fitted = model().fit(X[train_idx], y[train_idx])
        proba = fitted.predict_proba(X[test_idx])[:, 1]
        fold_scaler = StandardScaler().fit(X[train_idx])
        h = leverages(fold_scaler.transform(X[train_idx]), fold_scaler.transform(X[test_idx]))
        fold_h_star = 3.0 * (X.shape[1] + 1) / len(train_idx)
        for value, truth, prediction in zip(h, y[test_idx], proba):
            (inside_true if value <= fold_h_star else outside_true).append(truth)
            (inside_pred if value <= fold_h_star else outside_pred).append(prediction)
    auc_inside = (roc_auc_score(inside_true, inside_pred)
                  if len(set(inside_true)) == 2 else float("nan"))
    auc_outside = (roc_auc_score(outside_true, outside_pred)
                   if len(set(outside_true)) == 2 else float("nan"))

    # 3. The agents Tier 3 is applied to.
    applied = []
    train_scaffolds = set(scaffolds)
    with open(structures_path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            smi = (row.get("smiles") or "").strip()
            vector = featurize(smi)
            if vector is None:
                continue
            scaffold = murcko(smi) or "<unparsed>"
            q = scaler.transform([vector])
            h = leverages(X_scaled, q)[0]
            distances = np.sort(np.linalg.norm(X_scaled - q, axis=1))[:N_NEIGHBOURS]
            applied.append({
                "agent": (row.get("agent") or row.get("compound") or "?").strip(),
                "leverage": h,
                "inside": h <= h_star,
                "knn": distances.mean(),
                "scaffold_seen": scaffold in train_scaffolds,
                "tier3": (row.get("agent") or "").strip() in tier3_agents,
            })
    train_knn = np.sort(
        np.linalg.norm(X_scaled[:, None, :] - X_scaled[None, :1000, :], axis=2),
        axis=1)[:, 1:N_NEIGHBOURS + 1].mean(axis=1)
    knn_95 = float(np.quantile(train_knn, 0.95))

    out = [
        "# Bemis-Murcko scaffold-grouped validation and applicability domain",
        "",
        f"Generated by `src/scaffold_validation.py`, seed {SEED}. "
        f"Training set: B3DB classification records with the {withheld} records matching a "
        f"query compound's InChIKey skeleton withheld, leaving n = {len(X)} parsed compounds "
        f"over {n_scaffolds} distinct Bemis-Murcko scaffolds ({singletons} of them singletons, "
        f"{acyclic} acyclic compounds grouped as `<acyclic>`).",
        "",
        "## 1. Does the predictor work on ring systems it has not seen?",
        "",
        f"| split | folds | mean held-out ROC AUC | range |",
        "|---|---|---|---|",
        f"| Bemis-Murcko scaffold-grouped | {len(grouped_aucs)} | {np.mean(grouped_aucs):.3f} | "
        f"{min(grouped_aucs):.3f}-{max(grouped_aucs):.3f} |",
        f"| Random, stratified | {len(random_aucs)} | {np.mean(random_aucs):.3f} | "
        f"{min(random_aucs):.3f}-{max(random_aucs):.3f} |",
        "",
        f"Difference, scaffold-grouped minus random: "
        f"{np.mean(grouped_aucs) - np.mean(random_aucs):+.3f}.",
        "",
        "This is the comparison the earlier runs did not make. Grouping by InChIKey skeleton, "
        "which the package previously reported, separates salts and stereoisomers of the same "
        "compound; it does not separate compounds that share a ring system, so it cannot detect "
        "scaffold memorisation. The grouped number above is the one that should be read as the "
        "predictor's performance on genuinely new chemistry.",
        "",
        "## 2. Applicability domain",
        "",
        f"Leverage in the {X.shape[1]}-descriptor space, with the Williams threshold "
        f"h* = 3(p+1)/n = {h_star:.5f}. {inside_train:.1%} of the training compounds are inside "
        f"their own domain by this threshold. The 95th percentile of the mean distance to the "
        f"{N_NEIGHBOURS} nearest training neighbours, in standardised descriptor space, is "
        f"{knn_95:.2f}.",
        "",
        "| held-out compounds | ROC AUC |",
        "|---|---|",
        f"| inside the domain (h <= h*) | {auc_inside:.3f} |",
        f"| outside the domain (h > h*) | {auc_outside:.3f} |",
        "",
        "## 3. The agents Tier 3 is actually applied to",
        "",
        "| agent | Tier 3 applied | leverage | inside domain | "
        "mean distance to 5 nearest training compounds | scaffold seen in training |",
        "|---|---|---|---|---|---|",
    ]
    for row in sorted(applied, key=lambda r: r["agent"]):
        out.append("| {} | {} | {:.4f} | {} | {:.2f} | {} |".format(
            row["agent"], "**yes**" if row["tier3"] else "no",
            row["leverage"], "yes" if row["inside"] else "**no**",
            row["knn"], "yes" if row["scaffold_seen"] else "**no**"))
    out += [
        "",
        "A Tier 3 prediction for a compound outside the domain, or on a scaffold absent from "
        "training, is an extrapolation. It is still reported, because the protocol's tier order "
        "requires it where Tiers 1 and 2 are empty, but it is reported as an extrapolation and "
        "it carries the widest band short of `conflicting`. No score was changed by this "
        "analysis; the applicability domain is a declaration about the predictions, not a "
        "re-scoring of them.",
        "",
    ]
    open(out_path, "w", encoding="utf-8").write("\n".join(out))
    print("\n".join(out))


if __name__ == "__main__":
    main()
