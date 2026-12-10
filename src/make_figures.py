#!/usr/bin/env python3
"""Figures 2 and 3. Usage: make_figures.py SCORES_CSV NODES_CSV OUT_DIR"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Output resolution. 300 dpi was the earlier default; the journal asks for
# >=600 dpi for combination artwork, so the build now sets FIG_DPI=600.
DPI = int(os.environ.get("FIG_DPI", "300"))

PROV_COLOR = {
    "clinical-RCT": "#1b5e20", "clinical-PK": "#2e7d32",
    "in-vivo-intracranial": "#558b2f", "barrier-model": "#f9a825",
    "measured-logBB": "#1565c0", "classified-BBB": "#42a5f5",
    "inferred-by-class": "#8e24aa", "conflicting": "#c62828",
    "predicted": "#9e9e9e",
}
PROV_MARKER = {
    "clinical-RCT": "D", "clinical-PK": "s",
    "in-vivo-intracranial": "^", "barrier-model": "P",
    "measured-logBB": "o", "classified-BBB": "v",
    "inferred-by-class": "X", "conflicting": "*",
    "predicted": "o",
}
PROV_HOLLOW = {"predicted"}
MODALITY_ORDER = ["small-molecule", "ADC", "peptide", "naked-mAb"]


# The five agents of the pre-specified control test (results in
# Supplementary Table S3). Marked with a dagger in Figure 2 so the test's
# agents are identifiable without relying on colour.
CONTROL_AGENTS = {"tucatinib", "trastuzumab-deruxtecan", "poziotinib",
                  "lapatinib", "trastuzumab"}


def figure2(scores, out_dir):
    data = scores[scores.score.notna()].copy()
    fig, ax = plt.subplots(figsize=(8.5, 8.0))
    yticks, ylabels, y = [], [], 0
    for modality in MODALITY_ORDER:
        block = data[data.modality == modality].sort_values("score")
        if block.empty:
            continue
        for _, row in block.iterrows():
            ax.errorbar(row.score, y,
                        xerr=[[row.score - row.lo], [row.hi - row.score]],
                        fmt=PROV_MARKER.get(row.provenance, "o"),
                        ms=9 if row.provenance == "conflicting" else 7,
                        capsize=3, lw=1.4,
                        markerfacecolor=("none" if row.provenance in PROV_HOLLOW
                                         else PROV_COLOR.get(row.provenance, "#555555")),
                        markeredgewidth=1.5,
                        color=PROV_COLOR.get(row.provenance, "#555555"))
            compartment = str(row.compartment).replace("tumour", "tumor")
            label = f"{row.agent} — {row.target}  ({compartment})"
            if row.agent in CONTROL_AGENTS:
                label += "  \u2020"
            yticks.append(y)
            ylabels.append(label)
            y += 1
        y += 0.8
        ax.text(1.02, y - 1.4, modality, transform=ax.get_yaxis_transform(),
                fontsize=10, style="italic", va="center")
    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels, fontsize=10)
    ax.set_xlim(-0.03, 1.03)
    ax.set_xlabel("CNS reachability score (0–1), with provenance-set uncertainty band")
    ax.axvspan(0, 0.40, color="#f5f5f5", zorder=0)
    ax.axvspan(0.60, 1.0, color="#f0f7f0", zorder=0)
    handles = [plt.Line2D([], [], marker=PROV_MARKER.get(p, "o"), ls="", color=c,
                          markerfacecolor=("none" if p in PROV_HOLLOW else c),
                          markeredgewidth=1.5, label=p)
               for p, c in PROV_COLOR.items() if p in set(data.provenance)]
    ax.legend(handles=handles, fontsize=9.5, loc="upper center",
              bbox_to_anchor=(0.5, -0.11), ncol=3, frameon=False,
              title="evidence provenance", title_fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{out_dir}/figure2_reachability.png", dpi=DPI)
    plt.close(fig)


def figure3(nodes, out_dir):
    data = nodes[nodes.reach.notna()].copy()
    fig, ax = plt.subplots(figsize=(9.0, 6.4))

    # Spread points vertically *within* their tier so labels do not collide.
    positions = {}
    for tier_value, block in data.groupby("tier_value"):
        block = block.sort_values("reach")
        n = len(block)
        offsets = np.linspace(-0.30, 0.30, n) if n > 1 else np.array([0.0])
        for offset, idx in zip(offsets, block.index):
            positions[idx] = tier_value + offset

    for idx, row in data.iterrows():
        yy = positions[idx]
        on_front = bool(row.on_pareto_front)
        ax.errorbar(row.reach, yy,
                    xerr=[[row.reach - row.reach_lo], [row.reach_hi - row.reach]],
                    fmt="D" if on_front else "o",
                    ms=9 if on_front else 6,
                    color="#b71c1c" if on_front else "#5c6bc0",
                    capsize=2.5, lw=1.3, zorder=3 if on_front else 2)
        # "<1%" rather than "0%": a node that holds the front in a handful of
        # resamples is not a node that never holds it (review, 10 Dec 2026).
        _pf = row.pareto_frequency
        _pct = "<1%" if 0 < _pf < 0.005 else f"{_pf:.0%}"
        ax.annotate(f"{row.node} · {row.best_agent} ({_pct})",
                    (row.reach_hi, yy), textcoords="offset points",
                    xytext=(7, 0), fontsize=10, va="center",
                    fontweight="bold" if on_front else "normal",
                    color="#b71c1c" if on_front else "#333333")

    ax.set_yticks([1, 2, 3])
    ax.set_yticklabels(["Tier C\nsingle cohort,\nassociation only",
                        "Tier B\n2+ cohorts or\nin vivo validation",
                        "Tier A\n2+ cohorts, 2+ modalities,\nfunctional validation"],
                       fontsize=10)
    ax.set_xlim(0, 1.85)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_ylim(0.4, 3.6)
    # Faint tier bands, so the three replication tiers read as bands rather
    # than as three unrelated rows of points.
    for _y, _c in ((1, "#f5f5f5"), (2, "#ececec"), (3, "#e2e2e2")):
        ax.axhspan(_y - 0.45, _y + 0.45, color=_c, zorder=0)
    ax.axvline(0.60, ls=":", lw=1, color="#777777")
    ax.text(0.605, 0.46, "required region floor", fontsize=9,
            color="#777777", rotation=90, va="bottom")
    ax.set_xlabel("CNS reachability of the best-scoring agent for the node "
                  "(bars are provenance-set uncertainty)")
    # In-figure title and explanatory subtitle removed: the journal requires that
    # titles and captions live in the manuscript text, not inside the illustration.
    front_handle = plt.Line2D([], [], marker="D", ls="", ms=9, color="#b71c1c",
                              label="non-dominated (on the Pareto front)")
    other_handle = plt.Line2D([], [], marker="o", ls="", ms=6, color="#5c6bc0",
                              label="dominated by at least one other node")
    # The legend sits below the axes: with RET and PTEN now in Tier C at the
    # right-hand end of the reachability axis, a legend inside the axes
    # overlapped their labels (raised in review, 10 December 2026).
    ax.legend(handles=[front_handle, other_handle], fontsize=9.5,
              loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2,
              frameon=False)
    ax.grid(axis="x", ls=":", alpha=0.35)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(f"{out_dir}/figure3_two_axis.png", dpi=DPI)
    plt.close(fig)


if __name__ == "__main__":
    scores_p, nodes_p, out_dir = sys.argv[1:4]
    figure2(pd.read_csv(scores_p), out_dir)
    figure3(pd.read_csv(nodes_p), out_dir)
    print(f"wrote figure2_reachability.png and figure3_two_axis.png to {out_dir}")
