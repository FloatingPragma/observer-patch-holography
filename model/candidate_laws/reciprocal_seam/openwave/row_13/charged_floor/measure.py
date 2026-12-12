"""Exact lower bound for every disconnected placement of the equal charged source."""

import argparse
import json
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path

import networkx as nx
import numpy as np

from ..released_field.complete_sphere import MANIFESTS, Meter, enrollment, require

HERE = Path(__file__).resolve().parent
HOST = (6, 20, 7, 10, 11, 36, 37, 39, 78, 9)
SEED = (10, 8, 11, 20, 6, 7, 78, 39, 37, 9)
SCALE = 10**7


def template():
    words = []
    for pos in product(range(3), repeat=3):
        for i in range(3):
            row = [1] * 9 + [-3]
            for j, r in enumerate(pos):
                row[3 * j + r] = -3 if i == j else 0
            words.append(row)
    q = np.array(words)
    M = q.T @ q
    require(np.all(q.sum(axis=1) == 0), "Total electric charge")
    for i, j in combinations(range(10), 2):
        require(
            int(M[i, j]) == (-81 if j == 9 else -27 if i // 3 == j // 3 else 0),
            "Covariance identity",
        )
    return q


def exact(placement, q, m):
    rows = m.exact[np.ix_(placement, placement)]
    return F(int(((q @ rows) * q).sum()), len(q) * 18 * m.den)


def run(archive):
    graph = enrollment(archive)
    m = Meter(graph)
    q = template()
    incumbent = exact(SEED, q, m)
    released = exact(HOST, q, m)
    require(
        nx.is_connected(graph.subgraph(HOST[:9]))
        and not nx.is_connected(graph.subgraph(SEED[:9])),
        "Candidate classes",
    )
    d = m.exact.diagonal()
    resistance = d[:, None] + d[None, :] - 2 * m.exact
    R = np.array(resistance * SCALE // m.den, dtype=np.int64)
    require(np.all(R >= 0) and R.max() < 100 * SCALE, "Enclosures")
    triples = np.array(list(combinations(range(m.n), 3)))
    a, b, c = triples.T
    local = R[a, b] + R[b, c] + R[a, c]
    limit = int(incumbent * 54 * SCALE)
    data = []
    winners = []
    for p in graph:
        point = 3 * R[p]
        # Sum the nine least possible exterior terms. A symmetric relaxation
        # charges half the two shortest internal distances to each terminal.
        D = R.copy()
        D[:, p] = 10**12
        np.fill_diagonal(D, 10**12)
        caps = 2 * point + np.partition(D, 1, axis=1)[:, :2].sum(axis=1)
        caps[p] = 10**12
        minimum = int(sum(sorted(caps)[:9])) // 2
        if minimum > limit:
            data.append([p, minimum, 0, 0, 0])
            continue
        cost = local + point[a] + point[b] + point[c]
        mask = (a != p) & (b != p) & (c != p)
        valid = mask & (cost <= limit)
        for u in (a, b, c):
            valid &= caps[u] < 10**12
        cheapest = sorted(range(m.n), key=lambda x: caps[x])[:12]
        # Six unoccupied owners still needed once the first triple is fixed.
        acc = np.zeros_like(local)
        count = np.zeros_like(local)
        for x in cheapest:
            take = (a != x) & (b != x) & (c != x) & (count < 6)
            acc += take * caps[x]
            count += take
        require(np.all(count == 6), "Six outside")
        indices = np.flatnonzero(valid & (2 * cost + acc <= 2 * limit))
        rows = sorted(
            (int(cost[i]), tuple(int(v) for v in triples[i])) for i in indices
        )
        pairs = checks = 0
        for i, (x, g) in enumerate(rows):
            if 3 * x > limit:
                break
            for j in range(i + 1, len(rows)):
                y, h = rows[j]
                if x + 2 * y > limit:
                    break
                if not set(g).isdisjoint(h):
                    continue
                used = set(g + h)
                if (
                    2 * (x + y)
                    + sum([int(caps[t]) for t in cheapest if t not in used][:3])
                    > 2 * limit
                ):
                    continue
                pairs += 1
                for k in range(j + 1, len(rows)):
                    z, l = rows[k]
                    if x + y + z > limit:
                        break
                    if not used.isdisjoint(l):
                        continue
                    checks += 1
                    layout = g + h + l + (p,)
                    score = exact(layout, q, m)
                    require(
                        x + y + z <= score * 54 * SCALE < x + y + z + 36,
                        "Direct versus resistance",
                    )
                    if not nx.is_connected(graph.subgraph(layout[:9])):
                        winners.append((score, layout))
        data.append([p, minimum, len(rows), pairs, checks])
    best, pos = min(winners)
    require(best > released, "Positive unresolved threshold")
    # Test a second comparison in which only the regional lower location is read.
    controls = []
    for minority in range(3):
        sub = q[np.arange(len(q)) % 3 == minority]
        same = exact(HOST, sub, m)
        choices = []
        for j in range(9):
            for u in graph:
                if u in HOST:
                    continue
                layout = list(HOST)
                layout[j] = u
                if not nx.is_connected(graph.subgraph(layout[:9])):
                    choices.append((exact(tuple(layout), sub, m) - same, HOST[j], u))
        price, a, b = min(choices)
        controls.append([a, b, str(price)])
    mean = sum(F(r[-1]) for r in controls) / 3
    return {
        "release": "20261203-electric-seams-v1",
        "level1_manifest_sha256": MANIFESTS["level1"],
        "triples_per_probe": comb(79, 3),
        "layouts": 80 * comb(79, 3) * comb(76, 3) * comb(73, 3) // 6,
        "tested_upper": SEED,
        "round_down": SCALE,
        "limit": limit,
        "source": HOST,
        "source_work": str(released),
        "minimum_disconnected": pos,
        "minimum_work": str(best),
        "difference": str(best - released),
        "decimal": [round(float(v), 12) for v in (released, best, best - released)],
        "minority_resolved_replacements": controls,
        "feedback_change_at_rest": str(mean),
        "columns": [
            "probe",
            "lower_scaled",
            "triples_retained",
            "eligible_pairs",
            "exact_refinements",
        ],
        "census": data,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    obj = json.loads(json.dumps(run(args.archive)))
    path = HERE / "readings.json"
    if args.write:
        path.write_text(json.dumps(obj, indent=2) + "\n")
    else:
        require(obj == json.loads(path.read_text()), "Changed census")
    print({k: v for k, v in obj.items() if k != "census"})
