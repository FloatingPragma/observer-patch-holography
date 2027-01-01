"""Reflect local credit sequences of two touching six-edge currents."""

from collections import defaultdict, Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

EXPERIMENTS = next(
    p for p in Path(__file__).resolve().parents if p.name == "experiments"
)
BOOKS = run_path(str(EXPERIMENTS / "collective_current/two_remaining/ticket_books.py"))


def rings(near):
    found = set()

    def walk(path):
        for v in near[path[-1]]:
            if v == path[0] and len(path) >= 3:
                assert len(path) == 6
                if path[1] < path[-1]:
                    found.add(path)
            elif len(path) < 6 and v > path[0] and v not in path:
                walk(path + (v,))

    for v in near:
        walk((v,))
    edges = defaultdict(list)
    for path in sorted(found):
        for a, b in zip(path, path[1:] + path[:1], strict=True):
            edges[tuple(sorted((a, b)))].append(path)
    assert len(found) == 54 and Counter(map(len, edges.values())) == {1: 120, 2: 102}
    contacts = {(u, v) for u, row in near.items() for v in row if u < v}
    assert len(contacts) == 234 and len(contacts - edges.keys()) == 12
    pairs = {e: p for e, p in edges.items() if len(p) == 2}
    assert all(set(x).intersection(y) == set(e) for e, (x, y) in pairs.items())
    return sorted(found), pairs


def currents(sites, loops):
    BOOKS["check"](sites)  # All directed ticket ordinals and payloads.
    words = {
        v: np.frombuffer(bytes.fromhex(raw), dtype=np.uint8) & 7
        for v, (_, _, raw) in sites.items()
    }
    back, sent, credits = {}, {}, {}
    for v, (near, _, _) in sites.items():
        credits[v] = np.flatnonzero(words[v] >= 3) + 1
        for d, u in enumerate(near):
            if u < 0:
                continue
            issue = words[v] == d
            sent[v, u] = np.r_[0, issue.cumsum()]
            receipt = words[u] == 3 + sites[u][1].index(v)
            # Each u prefix determines the most recent matched v issue.
            index = np.zeros(len(words[u]) + 1, dtype=np.int64)
            index[np.flatnonzero(receipt) + 1] = np.flatnonzero(issue) + 1
            back[u, v] = np.maximum.accumulate(index)

    result = {}
    for path in loops:
        for start, r in enumerate(path):
            cut = {r: credits[r]}
            for direction in (1, -1):
                u, limit = r, credits[r]
                for step in range(1, 6):
                    v = path[(start + direction * step) % 6]
                    limit = back[u, v][limit]
                    cut[v] = np.maximum(cut.get(v, 0), limit)
                    u = v
            # Direct closure check. Neither neighbour requires an earlier issue
            # beyond the prefix already included on this side.
            total = 0
            for k, v in enumerate(path):
                previous, following = path[k - 1], path[(k + 1) % 6]
                for u in (previous, following):
                    assert np.all(back[u, v][cut[u]] <= cut[v])
                total = total + sent[v, following][cut[v]] - sent[v, previous][cut[v]]
            assert abs(total).max() <= 6 and len(total) < 600
            result[path, r] = total
    return result


def positive(matrix):
    # Python integers for determinants, including cubic products.
    (a, b, c), (d, e, f), (g, h, i) = matrix.tolist()
    assert b == d and c == g and f == h
    return (
        a > 0
        and a * e > b * b
        and a * (e * i - f * f) - b * (b * i - c * f) + c * (b * f - e * c) > 0
    )


def native(data, seed):
    sys.path.insert(0, str(EXPERIMENTS.parent))
    try:
        from engine import Settlement, prepare, VERSION
        from reference import run as scalar
    finally:
        sys.path.pop(0)
    assert VERSION == "level_indexed_repair/0.1"
    a = prepare(1, seed=seed)
    bank = Settlement(a).advance()
    assert bank.settled
    for key, value in scalar(a).items():
        assert np.array_equal(getattr(bank, key), value)
    sites = {}
    for v in np.flatnonzero(a.active):
        adjacent = [int(i) if i != a.sink else -1 for i in a.near[v]]
        incoming = [int(i) for i in a.priority[v] if i >= 0]
        assert adjacent == data["near"][str(v)] and incoming == sorted(
            x for x in adjacent if x >= 0
        )
        sites[int(v)] = (adjacent, incoming, bank.words(v).tobytes().hex())
    return sites


def run(data, seeds, loops, pairs, fresh=False):
    forms = {edge: np.zeros((2, 3, 3), dtype=np.int64) for edge in pairs}
    comparisons = Counter()
    weakest = F(1)
    for seed in seeds:
        sites = native(data, seed) if fresh else BOOKS["unpack"](data, seed)
        trace = currents(sites, loops)
        for edge, (x, y) in pairs.items():
            cross = norm = 0
            for r in edge:
                j, k = trace[x, r], trace[y, r]
                for mode in range(2):
                    a, b = (j, k) if not mode else (np.diff(j), np.diff(k))
                    series = np.stack([a * a, b * b, a * b])
                    diff = np.diff(series)
                    left, right = diff[:, :-3], diff[:, 3:]
                    # Twice the negative reflected sum, scaled to test a margin.
                    gram = left @ right.T
                    margin = left @ left.T + right @ right.T
                    if fresh:
                        forms[edge][mode] += (
                            (32 * (gram + gram.T) - margin)
                            if not mode
                            else gram + gram.T
                        )
                    else:
                        forms[edge][mode] += (12 if not mode else 200) * (
                            gram + gram.T
                        ) - margin
                    if not mode:
                        cross += int(gram[:2, :2].sum())
                        norm += int(margin[:2, :2].sum())
                q = j * j + k * k
                if seed == 2942 and edge == (0, 7) and r == 0:
                    assert q[2:7].tolist() == [1, 2, 1, 1, 2]
                for step, gap in ((1, 3), (3, 3), (3, 7)):
                    z = q[step:] - q[:-step]
                    shift = step * gap
                    comparisons[step, gap, "n"] += len(z) - shift
                    comparisons[step, gap, "reflection"] -= int(z[:-shift] @ z[shift:])
            weakest = min(weakest, F(2 * cross, norm))
    assert all(positive(m) for group in forms.values() for m in group)
    assert weakest > F(1, 32)
    print(
        len(seeds), "seeds,", len(forms), "contacts, weakest individual ratio", weakest
    )
    panel = []
    for step, gap in ((1, 3), (3, 3), (3, 7)):
        panel.append(
            (comparisons[step, gap, "n"], comparisons[step, gap, "reflection"])
        )
        print(
            "stride",
            step,
            "lag",
            gap,
            comparisons[step, gap, "n"],
            comparisons[step, gap, "reflection"],
        )
    return panel


def main():
    data = BOOKS["read"]()
    loops, pairs = rings({int(i): row for i, row in data["near"].items()})
    assert run(data, (2942, *BOOKS["TRAIN"]), loops, pairs) == [
        (624449, -5104754),
        (614657, 217193),
        (599969, -51396),
    ]
    assert run(data, BOOKS["HELD"], loops, pairs) == [
        (829964, -6924044),
        (816908, 317335),
        (797324, -80152),
    ]
    if "--native" in sys.argv:
        assert run(data, range(2027010100, 2027010108), loops, pairs, True) == [
            (830323, -7532424),
            (817267, 301833),
            (797683, -38278),
        ]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
