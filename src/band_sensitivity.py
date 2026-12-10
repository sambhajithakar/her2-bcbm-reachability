#!/usr/bin/env python3
"""Robustness of Pareto-front membership to the encoding choices and to the
resampling scheme.

Nothing here changes the reported analysis. Each scenario perturbs one
decision - band half-width, the distribution drawn inside a band, the
category-to-score mapping, the resampling unit, or the denominator - and
reports how front membership moves. Run after two_axis_map.py.

Usage:
    band_sensitivity.py CENSUS TARGET_MAP SCORES AGENT_MAP OUT_MD
"""
import sys

import numpy as np
import pandas as pd

from two_axis_map import (NOT_A_TARGET, TIER_VALUE, assign_tier, build_nodes,
                          pareto)

N_BOOT = 2000
SEED = 20261013

# The mapping actually used (Supplement S2.2) and a compressed alternative
# that halves the distance between adjacent categories.
MIDPOINT = {"High": 0.80, "Medium-High": 0.65, "Medium": 0.50,
            "Low-Medium": 0.35, "Low": 0.20}
MIDPOINT_COMPRESSED = {"High": 0.70, "Medium-High": 0.60, "Medium": 0.50,
                       "Low-Medium": 0.40, "Low": 0.30}


def clip(x):
    return float(min(1.0, max(0.0, x)))


def rebuild_bands(nodes, scores, agent_map, half=None, factor=None,
                  midpoints=None):
    """Return a copy of `nodes` with reach_lo/reach_hi (and optionally reach)
    recomputed under one alternative encoding."""
    out = nodes.copy()
    sc = scores.merge(agent_map, left_on="target", right_on="agents_target")
    cat = {}
    for _, r in sc.iterrows():
        cat[(r.canonical_target, r.agent)] = r.category
    for i, row in out.iterrows():
        if np.isnan(row.reach):
            continue
        centre = row.reach
        if midpoints is not None:
            c = cat.get((row.node, row.best_agent))
            if c in midpoints:
                centre = midpoints[c]
        cur_half = (row.reach_hi - row.reach_lo) / 2.0
        if half is not None:
            new_half = half
        elif factor is not None:
            new_half = cur_half * factor
        else:
            new_half = cur_half
        out.at[i, "reach"] = centre
        out.at[i, "reach_lo"] = clip(centre - new_half)
        out.at[i, "reach_hi"] = clip(centre + new_half)
    return out


def point_front(nodes):
    points = list(zip(nodes.tier_value, nodes.reach))
    return set(nodes.node.iloc[i] for i in pareto(points))


def bootstrap(census, target_map, nodes, rng, draw="uniform",
              cluster=False, correlated=False, n_boot=N_BOOT):
    """Return (membership, presence) counts over n_boot resamples."""
    counts = {n: 0 for n in nodes.node}
    present = {n: 0 for n in nodes.node}
    merged = census.merge(target_map, left_on="target", right_on="census_target")
    merged = merged[~merged.canonical_target.isin(NOT_A_TARGET)]
    if cluster:
        clusters = [g for _, g in merged.groupby("source_id")]
        k = len(clusters)
    else:
        index = merged.index.to_numpy()

    scored = nodes[nodes.reach.notna()]
    agents = sorted(set(scored.best_agent))

    for _ in range(n_boot):
        if cluster:
            pick = rng.integers(0, k, size=k)
            draw_df = pd.concat([clusters[j] for j in pick])
        else:
            draw_df = merged.loc[rng.choice(index, size=len(index), replace=True)]
        tiers = {node: TIER_VALUE[assign_tier(g)[0]]
                 for node, g in draw_df.groupby("canonical_target")}
        if correlated:
            u_agent = {a: rng.uniform() for a in agents}
        points, names = [], []
        for _, row in scored.iterrows():
            tv = tiers.get(row.node)
            if tv is None:
                continue
            present[row.node] += 1
            if correlated:
                u = u_agent[row.best_agent]
            elif draw == "triangular":
                u = rng.triangular(0.0, 0.5, 1.0)
            else:
                u = rng.uniform()
            points.append((tv, row.reach_lo + u * (row.reach_hi - row.reach_lo)))
            names.append(row.node)
        for i in pareto(points):
            counts[names[i]] += 1
    return counts, present


def pct(counts, n):
    return {k: 100.0 * v / n for k, v in counts.items()}


def main():
    census_p, map_p, scores_p, agent_map_p, out_p = sys.argv[1:6]
    census = pd.read_csv(census_p)
    target_map = pd.read_csv(map_p)
    scores = pd.read_csv(scores_p)
    agent_map = pd.read_csv(agent_map_p)

    nodes = build_nodes(census, target_map, scores, agent_map)
    base_front = point_front(nodes)
    scored_nodes = list(nodes[nodes.reach.notna()].node)

    rows = []          # (scenario, front set, membership dict)
    notes = []

    def run(label, nd, **kw):
        rng = np.random.default_rng(SEED)
        counts, present = bootstrap(census, target_map, nd, rng, **kw)
        memb = pct(counts, N_BOOT)
        rows.append((label, point_front(nd), memb))
        return counts, present

    # 1. Baseline, re-run here with the same seed as the reported analysis.
    base_counts, base_present = run("As reported", nodes)

    # 2. Presence-conditional denominator.
    cond = {k: (100.0 * base_counts[k] / base_present[k]) if base_present[k]
            else float("nan") for k in base_counts}
    rows.append(("As reported, presence-conditional", base_front, cond))

    # 3-5. Band width.
    run("Equal half-width 0.15 for every node",
        rebuild_bands(nodes, scores, agent_map, half=0.15))
    run("Half-widths halved", rebuild_bands(nodes, scores, agent_map, factor=0.5))
    run("Half-widths doubled", rebuild_bands(nodes, scores, agent_map, factor=2.0))

    # 6. Compressed category mapping.
    run("Compressed category midpoints",
        rebuild_bands(nodes, scores, agent_map, midpoints=MIDPOINT_COMPRESSED))

    # 7. Triangular draw inside the band.
    run("Triangular draw inside each band", nodes, draw="triangular")

    # 8. Study-clustered resampling.
    run("Study-clustered resampling", nodes, cluster=True)

    # 9. Correlated draws for agents shared across nodes.
    run("One shared draw per agent", nodes, correlated=True)

    # Monte Carlo standard error of the reported membership.
    mc = []
    for rep_seed in range(SEED + 1, SEED + 6):
        rng = np.random.default_rng(rep_seed)
        c, _ = bootstrap(census, target_map, nodes, rng, n_boot=500)
        mc.append(pct(c, 500))
    mc_df = pd.DataFrame(mc)[scored_nodes]

    # Leave-one-study-out on the point-estimate front.
    loso = []
    for sid in sorted(census.source_id.astype(str).unique()):
        sub = census[census.source_id.astype(str) != sid]
        nd = build_nodes(sub, target_map, scores, agent_map)
        f = point_front(nd)
        loso.append((sid, f, sorted(base_front - f), sorted(f - base_front)))

    # ---- report -----------------------------------------------------------
    L = []
    L.append("# Sensitivity of front membership to the encoding and the "
             "resampling scheme\n")
    L.append(f"Generated by `src/band_sensitivity.py`, seed {SEED}, "
             f"{N_BOOT} resamples per scenario. Point-estimate front as "
             f"reported: {', '.join(sorted(base_front))}.\n")

    L.append("## Membership (%) by scenario\n")
    header = ["Scenario", "Front (point estimate)"] + scored_nodes
    L.append("| " + " | ".join(header) + " |")
    L.append("|" + "---|" * len(header))
    for label, front, memb in rows:
        cells = [label, ", ".join(sorted(front))]
        for n in scored_nodes:
            v = memb.get(n, float("nan"))
            cells.append("-" if np.isnan(v) else f"{v:.1f}")
        L.append("| " + " | ".join(cells) + " |")
    L.append("")

    L.append("## Monte Carlo standard error\n")
    L.append("Five independent 500-resample runs of the reported scenario.\n")
    L.append("| Node | mean (%) | SD across runs (pp) | implied SE at "
             "2,000 resamples (pp) |")
    L.append("|---|---|---|---|")
    for n in scored_nodes:
        col = mc_df[n]
        se2000 = col.std(ddof=1) / np.sqrt(2000 / 500)
        L.append(f"| {n} | {col.mean():.1f} | {col.std(ddof=1):.2f} | "
                 f"{se2000:.2f} |")
    L.append("")

    L.append("## Leave-one-study-out (point-estimate front)\n")
    changed = [r for r in loso if r[2] or r[3]]
    L.append(f"{len(loso)} distinct source identifiers in the census; "
             f"dropping one at a time changes the front for "
             f"{len(changed)} of them.\n")
    if changed:
        L.append("| Source dropped | Leaves the front | Joins the front |")
        L.append("|---|---|---|")
        for sid, _, out_, in_ in changed:
            L.append(f"| {sid} | {', '.join(out_) or '-'} | "
                     f"{', '.join(in_) or '-'} |")
    L.append("")

    with open(out_p, "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
