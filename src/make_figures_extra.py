#!/usr/bin/env python3
"""Figures 1, 4 and 5: census flow, collapsing sensitivity, Tier 3 validation.

Usage: make_figures_extra.py CENSUS COLLAPSE_MD B3DB_CLS OUT_DIR
"""
import os
import csv
import re
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Output resolution. 300 dpi was the earlier default; the journal asks for
# >=600 dpi for combination artwork, so the build now sets FIG_DPI=600.
DPI = int(os.environ.get("FIG_DPI", "300"))
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from sklearn.calibration import calibration_curve
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.model_selection import train_test_split
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")
SEED = 20261013
plt.rcParams.update({"font.size": 10, "figure.dpi": DPI, "savefig.dpi": DPI,
                     "axes.spines.top": False, "axes.spines.right": False})


def figure1(census_path, out):
    rows = list(csv.DictReader(open(census_path, newline="", encoding="utf-8")))
    # Canonical node count is derived from the census and the collapsing map, never
    # hardcoded: a census change must move this box or the figure lies about the flow.
    tmap_path = os.path.join(os.path.dirname(census_path) or ".", "target_map.csv")
    collapse_map = {r["census_target"]: r["canonical_target"]
                    for r in csv.DictReader(open(tmap_path, newline="", encoding="utf-8"))}
    from two_axis_map import NOT_A_TARGET
    nodes = len({collapse_map.get(r["target"], r["target"]) for r in rows} - NOT_A_TARGET)
    stages = [
        ("Records identified\nPubMed + bioRxiv/medRxiv/arXiv", "search complete;\nScopus and Web of Science outstanding"),
        ("Records screened on title and abstract", "excluded: no human BCBM;\nno molecular nomination"),
        ("Full texts assessed for eligibility", "excluded: review or case report;\nimaging- or radiotherapy-only;\nprimary CNS tumor"),
        (f"Nominations included\nn = {len(rows)} from {len({r['study'] for r in rows})} studies", "mapped onto canonical targets"),
        (f"Canonical target nodes\nn = {nodes}", ""),
    ]
    fig, ax = plt.subplots(figsize=(8.5, 7.5))
    ax.set_xlim(0, 10); ax.set_ylim(0, len(stages) * 2 + 0.5); ax.axis("off")
    for i, (main, side) in enumerate(stages):
        y = (len(stages) - i) * 2 - 1
        ax.add_patch(plt.Rectangle((0.3, y - 0.55), 4.6, 1.1, fill=True,
                                   facecolor="#eef2f8", edgecolor="#39506e", lw=1.2))
        ax.text(2.6, y, main, ha="center", va="center", fontsize=11)
        if side:
            ax.add_patch(plt.Rectangle((5.6, y - 0.5), 4.1, 1.0, fill=True,
                                       facecolor="#f7f7f7", edgecolor="#b0b0b0",
                                       lw=0.9, linestyle="--"))
            ax.text(7.65, y, side, ha="center", va="center", fontsize=10, color="#333333")
            ax.annotate("", xy=(5.55, y), xytext=(4.95, y),
                        arrowprops=dict(arrowstyle="->", color="#888", lw=1))
        if i < len(stages) - 1:
            ax.annotate("", xy=(2.6, y - 1.45), xytext=(2.6, y - 0.6),
                        arrowprops=dict(arrowstyle="->", color="#39506e", lw=1.4))
    ax.set_title("",
                 fontsize=12.5, loc="left", pad=14)
    fig.tight_layout(); fig.savefig(f"{out}/figure1_flow.png", dpi=DPI); plt.close(fig)


def figure4(collapse_md, out):
    text = open(collapse_md, encoding="utf-8").read()
    rows = []
    for line in text.splitlines():
        m = re.match(r"\|\s*`?([a-zA-Z_0-9]+)`?\s*\|.*\|\s*([A-Za-z0-9/,\-\s]+)\s*\|$", line)
        if m and m.group(1) not in {"scenario"}:
            members = [x.strip().replace("/", "-") for x in m.group(2).split(",")]
            rows.append((m.group(1), members))
    nodes = sorted({n for _s, members in rows for n in members})
    grid = np.array([[1 if n in members else 0 for n in nodes] for _s, members in rows])
    fig, ax = plt.subplots(figsize=(1.6 + 1.5 * len(nodes), 0.7 + 0.55 * len(rows)))
    from matplotlib.colors import ListedColormap
    ax.imshow(grid, cmap=ListedColormap(["#f2f2f2", "#17365d"]), vmin=0, vmax=1,
              aspect="auto")
    ax.set_xticks(range(len(nodes))); ax.set_xticklabels(nodes, fontsize=10)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([s.replace("_", " ") for s, _m in rows], fontsize=10)
    for i in range(len(rows)):
        for j in range(len(nodes)):
            ax.text(j, i, "on front" if grid[i, j] else "off front",
                    ha="center", va="center", fontsize=10, fontweight="bold",
                    color="#ffffff" if grid[i, j] else "#333333")
    ax.set_xticks(np.arange(-.5, len(nodes), 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(rows), 1), minor=True)
    ax.grid(which="minor", color="#ffffff", linewidth=2)
    ax.tick_params(which="minor", length=0)
    fig.tight_layout(); fig.savefig(f"{out}/figure4_collapse.png", dpi=DPI); plt.close(fig)


def _query_skeletons(path):
    """InChIKey skeletons of the agents Tier 3 is applied to.

    Withheld before the split so the curves describe the same model that
    produces the applied predictions (see src/tier3_predictor.py).
    """
    from rdkit.Chem.MolStandardize import rdMolStandardize
    chooser = rdMolStandardize.LargestFragmentChooser()
    uncharger = rdMolStandardize.Uncharger()
    out = set()
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            mol = Chem.MolFromSmiles((row.get("smiles") or "").strip())
            if mol is None:
                continue
            key = Chem.MolToInchiKey(uncharger.uncharge(chooser.choose(mol)))
            if key:
                out.add(key.split("-")[0])
    return out


def _skeleton(smiles):
    from rdkit.Chem.MolStandardize import rdMolStandardize
    chooser = rdMolStandardize.LargestFragmentChooser()
    uncharger = rdMolStandardize.Uncharger()
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    key = Chem.MolToInchiKey(uncharger.uncharge(chooser.choose(mol)))
    return key.split("-")[0] if key else None


def figure5(b3db_path, out, structures_path=None):
    smiles, labels = [], []
    with open(b3db_path, newline="", encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            smi = (row.get("SMILES") or "").strip()
            lab = (row.get("BBB+/BBB-") or "").strip()
            if smi and lab in {"BBB+", "BBB-"}:
                smiles.append(smi); labels.append(1 if lab == "BBB+" else 0)
    if structures_path:
        queries = _query_skeletons(structures_path)
        kept = [i for i, smi in enumerate(smiles)
                if _skeleton(smi) not in queries]
        smiles = [smiles[i] for i in kept]
        labels = [labels[i] for i in kept]
    X, y = [], []
    for smi, lab in zip(smiles, labels):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        X.append([Descriptors.MolWt(mol), Crippen.MolLogP(mol),
                  rdMolDescriptors.CalcTPSA(mol), rdMolDescriptors.CalcNumHBD(mol),
                  rdMolDescriptors.CalcNumHBA(mol),
                  rdMolDescriptors.CalcNumRotatableBonds(mol),
                  rdMolDescriptors.CalcNumAromaticRings(mol)])
        y.append(lab)
    X, y = np.asarray(X), np.asarray(y)
    Xtr, Xte, ytr, yte = train_test_split(X, y, test_size=0.3,
                                          random_state=SEED, stratify=y)

    def ramp(v, good, bad):
        if good < bad:
            return 1.0 if v <= good else 0.0 if v >= bad else (bad - v) / (bad - good)
        return 1.0 if v >= good else 0.0 if v <= bad else (v - bad) / (good - bad)

    def rule(f):
        mw, clogp, tpsa, hbd, hba, rotb, _ar = f
        return float(np.mean([ramp(mw, 360., 500.), ramp(clogp, 3., 5.),
                              ramp(tpsa, 40., 120.) * ramp(tpsa, 90., 20.),
                              ramp(hbd, .5, 3.5), ramp(hba, 4., 10.),
                              ramp(rotb, 4., 10.)]))

    rule_scores = np.array([rule(r) for r in Xte])
    model = make_pipeline(StandardScaler(),
                          LogisticRegression(max_iter=5000, random_state=SEED))
    model.fit(Xtr, ytr)
    proba = model.predict_proba(Xte)[:, 1]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 3.3))
    for scores, label, colour, style in (
            (proba, "logistic regression", "#1f4e9c", "-"),
            (rule_scores, "CNS-MPO-style rule", "#b03a2e", (0, (6, 2)))):
        fpr, tpr, _ = roc_curve(yte, scores)
        ax1.plot(fpr, tpr, color=colour, lw=2, linestyle=style,
                 label=f"{label} (AUC {roc_auc_score(yte, scores):.3f})")
    ax1.plot([0, 1], [0, 1], linestyle=(0, (1, 2)), color="#777", lw=1, label="chance")
    ax1.set_xlabel("false positive rate"); ax1.set_ylabel("true positive rate")
    ax1.set_title("Held-out discrimination", fontsize=10.5)
    ax1.legend(frameon=False, fontsize=9)
    ax1.text(-0.18, 1.06, "A", transform=ax1.transAxes, fontsize=13,
             fontweight="bold", va="top", ha="left")

    frac, mean_pred = calibration_curve(yte, proba, n_bins=8, strategy="quantile")
    # Per-bin counts and binomial intervals: a calibration curve without them
    # cannot be read for reliability (raised in review, 10 December 2026).
    _edges = np.quantile(proba, np.linspace(0, 1, 9))
    _edges[0] -= 1e-9
    _idx = np.clip(np.digitize(proba, _edges[1:-1]), 0, 7)
    _n = np.array([int((_idx == b).sum()) for b in range(8)])
    _n = _n[:len(frac)]
    _se = np.sqrt(np.clip(frac * (1 - frac), 0, None) / np.maximum(_n, 1))
    ax2.plot([0, 1], [0, 1], "--", color="#999", lw=1)
    ax2.errorbar(mean_pred, frac, yerr=1.96 * _se, fmt="o-", color="#1f4e9c",
                 lw=1.8, capsize=2.5, elinewidth=1)
    ax2.set_xlabel("mean predicted P(BBB+)"); ax2.set_ylabel("observed BBB+ fraction")
    # Quantile bins are near-equal by construction, so the range is stated once
    # rather than labelled per point, and the bars are 95% binomial intervals.
    ax2.set_title(f"Calibration, eight quantile bins of {_n.min()}-{_n.max()} "
                  f"compounds ({int(_n.sum())} held out)", fontsize=10.5)
    ax2.text(-0.18, 1.06, "B", transform=ax2.transAxes, fontsize=13,
             fontweight="bold", va="top", ha="left")
    fig.tight_layout()
    fig.savefig(f"{out}/figure5_tier3.png", dpi=DPI); plt.close(fig)


if __name__ == "__main__":
    census, collapse, b3db, outdir = sys.argv[1:5]
    structures = sys.argv[5] if len(sys.argv) > 5 else None
    figure1(census, outdir)
    figure4(collapse, outdir)
    figure5(b3db, outdir, structures)
    print("wrote figures 1, 4 and 5 to", outdir)
