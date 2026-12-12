"""Carry the original middle group onto bridges, pricing each booking."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise
from math import isqrt
from pathlib import Path

import networkx as nx
import numpy as np

from ..coherent_exit.overlap.common.attainable.arms import advance
from ..coherent_exit.overlap.pairs import chart
from ..coherent_exit.support import (
    HASH,
    MANIFEST,
    Meter,
    kernel,
    require,
    sharp_words,
    source,
)
from ..local_response.study import LAUNCH, chart_bound
from ..unconditional_breakup.branches import trace

RAW = Path(__file__).with_name("receipt.json")
START = [(37, 78), (6, 20)]
ROUTES = {
    10: [
        [10, 13, 15, 14, 17, 29, 31, 28, 18, 1, 3, 0, 16, 12],
        [11, 8, 4, 0, 16],
        [36, 10, 13, 15, 14, 17, 19],
    ],
    11: [[11, 8, 4, 0, 16, 12], [10, 11, 8, 4, 0, 16], [36, 10, 13, 15, 14, 17, 19]],
    36: [
        [36, 74, 33, 35, 32, 70, 29, 31, 28, 18, 1, 3, 0, 16, 12],
        [11, 8, 4, 0, 16],
        [10, 13, 15, 14, 17, 19],
    ],
}
WAIT = 5202
SCALE = 10**11
CAP = F(1, 10**6)


def floor(x):
    return int(x * SCALE // 1)


def band(x, err):
    return [floor(x - err), -floor(-x - err)]


def impulses(edges, C, k):
    """Enclose the conjugate electric response of each opening edge at the wait."""
    E = np.zeros((2, len(edges)), dtype=np.int64)
    for i, e in enumerate(START):
        E[i, edges.index(e)] = SCALE
    B = np.zeros((2, len(k)), dtype=np.int64)
    C = C.astype(np.int64)
    k = np.array(k, dtype=np.int64)
    require(sum(k) == 240 and max(k) <= 29 and abs(C).sum(axis=1).max() == 2, "chart")
    ans = {}
    for n in range(WAIT + 1):
        if n in [0, 241, WAIT]:
            ans[n] = 6 * E - B @ C.T
        if n < WAIT:
            E, B = advance(E, B, C, k)
    return ans


def booking(g, sites, q):
    """Transport every original slot, including the neutral upper."""
    root = sites[3 + q[3:6].index(0)]
    path = [*START, *(e for chain in ROUTES[root] for e in pairwise(chain))]
    end, pulses = trace(sites, q, path, g)
    current = sites[:]
    moves = []
    for j, (a, b) in enumerate(path):
        i = current.index(a)
        other = current.index(b) if b in current else None
        require((j < 2) == (other is not None), "occupied destination")
        current[i] = b
        if other is not None:
            current[other] = a
        else:
            require(3 <= i < 6, "foreign material")
        x = (q[other] if other is not None else 0) - q[i]
        moves.append((*sorted([a, b]), x if a < b else -x))
    require(
        current == end
        and end[9] == sites[9]
        and set(end[3:6]) == {12, 16, 19}
        and end[sites.index(root)] == 12,
        "identity",
    )
    require(
        all(sum(d for x, y, d in moves if (x, y) == e) == z for e, z in pulses.items()),
        "signed currents",
    )
    return root, end, moves


def price(g, m, record, q, j, signals):
    sites = record["sites"]
    root, end, moves = booking(g, sites, q)
    r = F(record["residual_radius"])
    edges = sorted(g.edges)

    def gradient(s):
        v = np.array(q, dtype=object)
        return F(int(v @ m.exact[np.ix_(s, s)] @ v), 18 * m.den)

    start = gradient(sites)
    final = gradient(end)
    gap = final - start - r * r / 18
    pot = m.exact[:, sites] @ np.array(q, dtype=object)
    u = np.array([x for a, b, x in moves[:2]], dtype=np.int64)
    un = int(sum(abs(u)))
    out = dict(j=j, upper_from=root, gradient_gap_lower=floor(gap))
    if gap > CAP:
        out["result"] = "gradient"
        return out
    prices = {n: [] for n in signals}
    val = F(0)
    cross = dict.fromkeys(signals, 0)
    first = 0
    vn = 0
    keys = set()
    for i, (a, b, x) in enumerate(moves):
        require(not x or (a, b) not in keys, "duplicate charged seam")
        if x:
            keys.add((a, b))
        val += x * x + 2 * x * F(int(pot[a] - pot[b]), m.den)
        if i < 2:
            first += abs(x)
        else:
            vn += abs(x)
        for n, t in signals.items():
            if i >= 2 and x:
                cross[n] += x * int(u @ t[:, edges.index((a, b))])
            delta = (val + F(cross[n], 3 * SCALE)) / 18
            err = (r * (first + vn) + F(30 * n * un * vn, SCALE)) / 9
            prices[n].append(band(delta, err))
    out.update(
        end=end,
        launch=band(start, 0),
        gradient=band(final, 0),
        pulses=moves,
        prices=prices,
    )
    if max(v[1] for v in prices[WAIT]) <= 0:
        out["result"] = "delivered"
    elif max(v[0] for v in prices[0][:2]) > CAP * SCALE:
        out["result"] = "opening"
    else:
        out["result"] = "unknown"
    return out


def barrier(g, m, q, sites, end, r):
    """Any integer last block between the same two charge records."""
    interim = sites[:]
    for a, b in START:
        x, y = interim.index(a), interim.index(b)
        interim[x], interim[y] = b, a

    def vector(locations):
        out = np.zeros(len(g), dtype=object)
        out[locations] = q
        return out

    def sq(x):
        return F(int(x @ m.exact @ x), m.den)

    x, y = vector(interim), vector(end)
    delta = y - x
    potential = np.array(
        [min(nx.shortest_path_length(g, i, t) for t in [16, 19]) for i in g],
        dtype=object,
    )
    require(
        all(abs(potential[a] - potential[b]) <= 1 for a, b in g.edges), "distance dual"
    )
    work = int(-potential @ delta)
    need = work - sq(delta)
    budget = sq(vector(sites)) + r * r + 18 * CAP

    def upper(v):
        require(v >= 0, "positive budget")
        return isqrt(floor(v * SCALE)) + 1

    before, after = [upper(budget - sq(t)) for t in (x, y)]
    require(need > F((before + after) ** 2, SCALE**2), "integer last block")
    return dict(
        raw_integer_minimum=work,
        gradient_squared=str(sq(delta)),
        norm_before_upper=before,
        norm_after_upper=after,
    )


def sensors(g, m, C, k):
    groups = [[6, 20, 9], [12, 16, 19], [37, 39, 78]]
    edges = sorted(g.edges)
    tx, rx = [], []
    for t in groups:
        sub = g.subgraph(t)
        paths = [
            nx.shortest_path(sub, a, b)
            for a, b in combinations(t, 2)
            if nx.has_path(sub, a, b)
        ]
        tx.append(paths)
        rx.append(
            [list(e) for e in sorted(tuple(sorted(e)) for e in g.edges(t))]
            + [p for p in paths if len(p) > 2]
        )
    require(
        [len(x) for x in tx] == [3, 1, 3] and rx[1] == [[0, 16], [12, 16], [17, 19]],
        "incident seams",
    )
    for e in rx[1]:
        require(not C[edges.index(tuple(e))].any(), "free response")
        for t in [groups[0], groups[2]]:
            require(set(t).isdisjoint(e), "direct contact")
    contrasts = sum(
        len(tx[i]) * len(rx[j]) for i, j in [(0, 1), (2, 1), (1, 0), (1, 2)]
    )
    H = (C * [F(6, n) for n in k]) @ C.T
    first = -H[edges.index((6, 9)), edges.index((37, 78))] / 9
    pot = m.exact[6] - m.exact[9]
    held = F(pot[37] - pot[78], m.den)
    extra = F(pot[12] - pot[19], m.den)
    require(first == -F(2, 15) and held < -F(1, 10) and extra > F(1, 10), "detectors")
    return dict(
        groups=groups,
        send=tx,
        listen=rx,
        contrasts=contrasts,
        active=dict(
            send=[6, 9], listen=[37, 78], first=str(first), persistent=str(held)
        ),
        expanded=dict(path=nx.shortest_path(g, 12, 19), persistent=str(extra)),
    )


def run(archive=False):
    d, g = source(archive)
    require(kernel() == 36 and F(d["allowance"]) == CAP, "protocol")
    digest = sha256(LAUNCH.read_bytes()).hexdigest()
    require(digest == d["inputs"]["uniform_release/readings.json"], "launch")
    launch = json.loads(LAUNCH.read_bytes())
    m = Meter(g)
    chart_bound(g, m)
    C, k = chart(g)
    signals = impulses(sorted(g.edges), C, k)
    result = dict(
        release=d["release"],
        manifest=MANIFEST,
        sphere=d["sphere_sha256"],
        source=HASH,
        launch=digest,
        scale=SCALE,
        allowance=str(CAP),
        opening=START,
        travel=ROUTES,
        wait=WAIT,
        detectors=sensors(g, m, C, k),
    )
    for i, name in enumerate(("neutral", "positive")):
        src = d[name]
        origin = launch["outcomes"][3 * i]
        require(
            origin["layout"] == src["sites"]
            and origin["uniform_residual_upper"] == src["residual_radius"],
            "source",
        )
        idle = []
        rows = []
        for j, q in enumerate(sharp_words(i)):
            require(list(q) == src["rows"][j]["q"], "sharp reading")
            if 0 not in q[3:6]:
                idle.append(j)
                continue
            row = price(g, m, src, q, j, signals)
            if row["result"] == "unknown":
                row["barrier"] = barrier(
                    g, m, q, src["sites"], row["end"], F(src["residual_radius"])
                )
                row["result"] = "integer"
            rows.append(row)
        success = [r for r in rows if r["result"] == "delivered"]
        require(
            [r["j"] for r in success] == ([34, 43, 52] if not i else []), "population"
        )
        for r in success:
            require(r["prices"][0][-1][0] > 13 * SCALE // 100, "instant control")
            require(
                r["launch"][0] + r["prices"][WAIT][-1][0] > r["gradient"][1],
                "retained radiation",
            )
        result[name] = dict(
            sites=src["sites"],
            radius=src["residual_radius"],
            no_upper=idle,
            rows=rows,
            delivered=len(success),
        )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", action="store_true")
    p.add_argument("--create", action="store_true")
    args = p.parse_args()
    result = run(args.archive)
    text = json.dumps(result, indent=2) + "\n"
    if args.create:
        with RAW.open("x") as f:
            f.write(text)
    else:
        require(RAW.read_text() == text, "receipt")
    print(
        "Delivered neutral, positive",
        [result[k]["delivered"] for k in ["neutral", "positive"]],
    )
