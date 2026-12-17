"""Velocity of a released neutral single, read by two panels on their own record counts.

The wiring, enrollment and sealed priorities are those of an archived complete sphere after
its primary pass. A geodesic line of enrolled contacts is released with one neutral upper
single at its end and vacancies elsewhere; the exterior is held. Panel P is the homes of the
line, each asking whether the single is at it. Panel Q is the contacts of the line, each
asking only whether the single is on it, together with the launch home. Every question uses
its own fresh copies. P counts every record of a home, waits included. Q counts the services
of its own contact, one per period of the release order.
"""

import argparse
import json
from itertools import pairwise
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam_v5 import dynamics, spheres

HERE = Path(__file__).resolve().parent
C_SI = 299_792_458  # metres per second, exact by the definition of the metre
UP, DOWN = dynamics.UP, dynamics.DOWN


def sphere(level):
    """Enrolled contacts of the largest connected component and their sealed priority ranks."""
    board = spheres.preparation(level)
    graph, back, rows = board["neighbors"], board["reverse"], board["primary_rows"]
    depth = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    ballot = np.ascontiguousarray(rows[:, 14:22]).view("<u8").ravel()
    ordered = sorted(
        (
            (int(ballot[i]), int(ballot[j]), i, s, int(j))
            for i, g in enumerate(graph)
            for s, j in enumerate(g)
            if ballot[i] > ballot[j]
        ),
        reverse=True,
    )
    rank = {}
    for k, (_, _, i, s, j) in enumerate(ordered):
        if depth[i, s] != depth[j, int(back[i, s])]:
            raise ValueError("The two ends disagree on enrollment")
        if depth[i, s]:
            rank[frozenset((i, j))] = k
    g = nx.Graph(tuple(e) for e in rank)
    return g.subgraph(max(nx.connected_components(g), key=len)).copy(), rank


def geodesic(g, start):
    """A shortest path from start to a farthest home. Journal versions measure along it."""
    dist = nx.single_source_shortest_path_length(g, start)
    path = nx.shortest_path(g, start, max(dist, key=lambda h: (dist[h], h)))
    # Version r of a journal holds exactly the homes within r enrolled contacts
    # (Consensus.lean), so home j of a geodesic first holds the launch origin at version j.
    if [dist[h] for h in path] != list(range(len(path))):
        raise ValueError("Not a geodesic")
    return path


def longest_line(g, start=0):
    """Farthest-point sweep for a long geodesic line of the component."""
    h = min(g)
    for _ in range(3):
        dist = nx.single_source_shortest_path_length(g, h)
        h = max(dist, key=lambda k: (dist[k], k))
    return geodesic(g, h)


class Release:
    """Exact release of one single on a line with the sealed order of its contacts."""

    def __init__(self, ranks, label=UP, launch=0):
        self.n = len(ranks) + 1
        homes = range(self.n)
        self.edges = sorted(pairwise(homes), key=lambda e: ranks[e[0]])
        self.sector = dynamics.Sector(
            self.edges, {h: label * (h == launch) for h in homes}, [0] * len(ranks)
        )
        self.where = np.array([w.index(label) for w in self.sector.words])
        self.period = len(self.sector.layers)
        self.layer = {
            self.edges[k]: i for i, a in enumerate(self.sector.layers) for k in a
        }
        self.steps = [expm(-1j * self.sector._generator(a)) for a in self.sector.layers]
        self.launch = launch

    def placements(self, counts):
        """Probability of the single at each home after each count from release."""
        v = self.sector.launch()
        out = np.zeros((counts + 1, self.n))
        for c in range(counts + 1):
            out[c, self.where] = abs(v) ** 2
            v = self.steps[c % self.period] @ v
        return out

    def cone(self, counts):
        """Farthest home the launch can influence after each count, from the order alone."""
        r, out = self.launch, []
        for c in range(counts + 1):
            out.append(r)
            if r + 1 < self.n and self.layer[(r, r + 1)] == c % self.period:
                r += 1
        return np.array(out)


def window(rel, margin=8):
    """Rows at period ends from five periods after release until the cone nears the far end."""
    cone = rel.cone(40 * rel.n)
    last = int(np.argmax(cone >= rel.n - 1 - margin))
    rows = np.arange(5 * rel.period, last + 1, rel.period)
    return rows, cone


def slope(t, y):
    """Least-squares slope. It is a fixed combination of differences between marks."""
    return float(np.polyfit(np.asarray(t, float), np.asarray(y, float), 1)[0])


def calibrations(n):
    """Sharp responses D of the two panels and their inverses B, with D B = 1."""
    d_p = np.eye(n)
    d_q = np.zeros((n, n))
    d_q[0, 0] = 1  # the launch home asks whether the single is at it
    for j in range(n - 1):  # contact j, j+1 asks whether the single is on it
        d_q[j, j + 1] = d_q[j + 1, j + 1] = 1
    return {"P": (d_p, np.linalg.inv(d_p)), "Q": (d_q, np.linalg.inv(d_q))}


def velocities(y, cal, x, rows, period):
    """Velocity of the mean for each panel on its own clock, from its own readings only."""
    out = {}
    clock = {"P": rows, "Q": rows / period}  # P: counts; Q: services of its own contact
    for k, (_, b) in cal.items():
        mean = (y[k] @ b) @ x  # W = Y B is the only W with W D = Y
        out[k] = slope(clock[k], mean)
    return out


def read(level, copies=1_000_000, seed=2026121801, replicas=200):
    g, rank = sphere(level)
    path = longest_line(g)
    ranks = [rank[frozenset(e)] for e in pairwise(path)]
    rel = Release(ranks)
    rows, cone = window(rel)
    prob = rel.placements(int(rows[-1]))[rows]
    x = np.arange(rel.n)  # journal ruler: first-receipt version of the launch origin
    cal = calibrations(rel.n)
    rng = np.random.default_rng(seed)

    def sample(p):
        return {k: rng.binomial(copies, np.clip(p @ d, 0, 1)) / copies for k, (d, _) in cal.items()}

    y = sample(prob)
    v = velocities(y, cal, x, rows, rel.period)
    # Sampling error: the same readings redrawn from the recorded frequencies.
    boot = [velocities(sample_from, cal, x, rows, rel.period)
            for sample_from in ({k: rng.binomial(copies, y[k]) / copies for k in y}
                                for _ in range(replicas))]
    sd = {k: float(np.std([b[k] for b in boot], ddof=1)) for k in v}

    # Held prediction: P's decoded weights predict Q's raw readings, with both errors.
    d_q = cal["Q"][0]
    pred = y["P"] @ d_q
    var = (y["P"] * (1 - y["P"])) @ d_q / copies + y["Q"] * (1 - y["Q"]) / copies
    keep = np.minimum(pred, y["Q"]) * copies >= 20
    z = (pred - y["Q"])[keep] / np.sqrt(var[keep])
    rare = ~keep & ((pred * copies > 0) | (y["Q"] * copies > 0))

    c = slope(rows, cone[rows])
    exact = slope(rows, prob @ x)
    return {
        "level": level,
        "line": {"homes": [int(h) for h in path], "contacts": len(path) - 1,
                 "period": rel.period, "sealed_ranks": ranks},
        "rows": [int(r) for r in rows],
        "copies_per_question": copies,
        "seed": seed,
        "held_prediction": {"cells": int(keep.sum()), "chi2_per_cell": round(float(np.mean(z**2)), 4),
                            "max_abs_z": round(float(np.max(np.abs(z))), 3),
                            "rare_cells_max_counts": int(max((pred[rare] * copies).max(), (y["Q"][rare] * copies).max()))},
        "velocity_of_mean": {
            "P_homes_per_count": [round(v["P"], 6), round(sd["P"], 6)],
            "Q_homes_per_service": [round(v["Q"], 6), round(sd["Q"], 6)],
            "Q_over_P": round(v["Q"] / v["P"], 5),
            "tick_ratio": rel.period,
            "exact_homes_per_count": round(exact, 6),
        },
        "cone_homes_per_count": round(c, 6),
        "v_over_c": [round(v["P"] / c, 5), round(sd["P"] / c, 5)],
        "v_SI_m_per_s": [round(v["P"] / c * C_SI), round(sd["P"] / c * C_SI)],
    }


def ratio(ranks, label=UP, launch=0):
    """Exact mean speed over cone speed on a line, in the same window rule."""
    rel = Release(ranks, label, launch)
    rows, cone = window(rel)
    mean = rel.placements(int(rows[-1]))[rows] @ np.arange(rel.n)
    v, c = slope(rows, mean), slope(rows, cone[rows])
    return {"contacts": rel.n - 1, "period": rel.period,
            "v": round(v, 6), "cone": round(c, 6), "ratio": round(v / c, 5)}


def monitored(rel, counts):
    """Control: every placement is recorded at every count, so no amplitudes add."""
    p = np.zeros(rel.n)
    p[rel.launch] = 1
    out = [p.copy()]
    for c in range(counts):
        for k in rel.sector.layers[c % rel.period]:
            i, j = rel.edges[k]
            p[i] = p[j] = (p[i] + p[j]) / 2  # each placement has probability 1/2
        out.append(p.copy())
    return np.array(out)


def survey(levels=(3, 4), lines=16, seed=1):
    """The same ratio on several geodesic lines of each sphere."""
    out = {}
    for level in levels:
        g, rank = sphere(level)
        rng = np.random.default_rng(seed)
        rows = []
        for h in rng.choice(sorted(g), size=lines, replace=False):
            path = geodesic(g, int(h))
            rows.append(ratio([rank[frozenset(e)] for e in pairwise(path)]))
        r = [x["ratio"] for x in rows]
        out[str(level)] = {"lines": rows, "mean": round(float(np.mean(r)), 4),
                           "sd": round(float(np.std(r, ddof=1)), 4)}
    return out


def controls(level=4):
    """A charged single, recorded placements and changed orders on the main line."""
    g, rank = sphere(level)
    path = longest_line(g)
    ranks = [rank[frozenset(e)] for e in pairwise(path)]
    rel = Release(ranks)
    rows, _ = window(rel)
    x = np.arange(rel.n)
    last = int(rows[-1])
    half = rows[len(rows) // 2:]
    free = rel.placements(last) @ x
    held = Release(ranks, DOWN).placements(last) @ x
    seen = monitored(rel, last) @ x
    return {
        "mean_at_last_row": {"neutral_upper": round(float(free[last]), 3),
                             "charged_lower": round(float(held[last]), 3),
                             "neutral_upper_recorded_every_count": round(float(seen[last]), 3)},
        "speed_over_second_half": {"neutral_upper": round(slope(half, free[half]), 6),
                                   "charged_lower": round(slope(half, held[half]), 6),
                                   "neutral_upper_recorded_every_count": round(slope(half, seen[half]), 6)},
        "reversed_order": ratio([-r for r in ranks]),
        "regular_two_set_order": ratio([k % 2 for k in range(299)]),
        "three_set_staircase": ratio([k % 3 for k in range(299)]),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    out = {"reading": read(4), "survey": survey(), "controls": controls()}
    text = json.dumps(out, indent=1)
    if args.write:
        (HERE / "readings.json").write_text(text + "\n")
    print(json.dumps({k: v for k, v in out["reading"].items() if k not in ("line", "rows")}, indent=1))
    print(json.dumps({k: {"mean": v["mean"], "sd": v["sd"]} for k, v in out["survey"].items()}))
    print(json.dumps(out["controls"], indent=1))


if __name__ == "__main__":
    main()
