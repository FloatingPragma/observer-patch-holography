"""Verify physical contact pairs and the finite hitting-work bounds from local books."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from math import ceil, floor
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
GUIDE = HERE.parents[3] / "outer_binding" / "guide_modes"
C = 15


def hitting(r, s):
    """Harmonic first-hit potential, one half-strip and its returner."""
    diag, rhs = [], []
    for j in range(1, 16):
        a, b = 3 - F(int(j == s), 3), F(int(j == 1))
        if diag:
            a -= 1 / diag[-1]
            b += rhs[-1] / diag[-1]
        diag.append(a)
        rhs.append(b)
    h = [F(1)] + [F(0)] * 16
    for j in range(15, 0, -1):
        h[j] = (rhs[j - 1] + h[j + 1]) / diag[j - 1]
    err = 2 * h[s] / 3  # The returner has neighbours h[s], 0, 0.
    for j in range(1, 16):
        values = [h[j - 1], h[j + 1], h[s] / 3 if j == s else 0]
        assert sum(values) == 3 * h[j]
        err += max(abs(v - h[j]) for v in values)
    return h[r], err


def decode(index, record, chart, hands, active, sources, local):
    flight, offers, purchase = record[index]
    flight = {u: bytes.fromhex(s) for u, s in flight}
    purchase = {u: bytes.fromhex(s) for u, s in purchase}
    pos = Counter()
    routes = []
    for src in sources:
        u = src
        route = [u]
        while u in active and u != C:
            side = flight[u][pos[u]]
            assert side == hands[u]
            pos[u] += 1
            hands[u] = (side + 1) % 3
            v = chart[u][0][side]
            receipt = flight[v][pos[v]]
            assert 3 <= receipt < 6 and chart[v][1][receipt - 3] == u
            pos[v] += 1
            route.append(v)
            u = v
        routes.append(route)
    assert {u: n for u, n in pos.items()} == {u: len(t) for u, t in flight.items()}
    hits = sum(p[-1] == C for p in routes)
    # Reconstruct the actual bid, issuer and payee for each of three purchases.
    expected = [0] * (hits + local) + [8] * (3 - hits - local)
    assert offers == expected
    door = hands[C]
    work = {C: bytes((door, (door + 1) % 3, (door + 2) % 3))}
    for v in chart[C][0]:
        work[v] = bytes([3 + chart[v][1].index(C)])
    assert purchase == work
    return routes, offers.count(8)


def verified(level):
    def load(path):
        with gzip.open(path) as f:
            return json.load(f)

    guide = load(GUIDE / f"level{level}.json.gz")
    d = load(HERE / f"level{level}.json.gz")
    assert d["level"] == level and d["N"] == 512
    chart, record, sites = guide["chart"], d["records"], guide["sites"]
    assert len(set(sites)) == len(sites)
    out = {}
    for r, spacing in product((3, 4, 6), repeat=2):
        case = d["settings"][f"{spacing}/{r}"]
        left, right = C - r, C + r
        pockets = [guide["sides"][j][0] for j in (C - spacing, C + spacing)]
        halves = [set(range(C)) | {pockets[0]}, set(range(C + 1, 31)) | {pockets[1]}]
        active = halves[0] | halves[1] | {C}
        for i, half in enumerate(halves):
            assert all(set(chart[u][0]).isdisjoint(halves[1 - i]) for u in half)
            assert set(chart[pockets[i]][0]) & active == {(C - spacing, C + spacing)[i]}
        assert all(
            set(chart[j][0]) & active
            == {v for v in (j - 1, j + 1) if 0 <= v < 31}
            | (
                {pockets[0]}
                if j == C - spacing
                else {pockets[1]}
                if j == C + spacing
                else set()
            )
            for j in range(31)
        )
        forecast, residual = hitting(r, spacing)
        forecast *= d["N"]
        interval = [ceil(forecast - residual), floor(forecast + residual)]
        hands = guide["hands"].copy()
        captures = [0, 0]
        pilots = [None, None]
        saved = 0
        assert len(case["shots"]) == d["N"]
        for shot, index in enumerate(case["shots"]):
            start = hands.copy()
            paths, price = decode(index, record, chart, hands, active, (left, right), 0)
            for arm, path in enumerate(paths):
                if path[-1] == C:
                    assert path[-2] == (C - 1, C + 1)[arm]
                    captures[arm] += 1
                    if pilots[arm] is None:
                        pilots[arm] = shot, start, path
            saved += 3 - price
        assert all(interval[0] <= count <= interval[1] for count in captures)
        assert sum(captures) == saved
        assert [p[0] for p in pilots] == case["pilots"]
        combined = guide["hands"].copy()
        for i, half in enumerate(halves):
            for u in half:
                combined[u] = pilots[i][1][u]
        prices = {}
        srcs = {
            "blank": [],
            "left": [left],
            "right": [right],
            "both": [left, right],
            "reverse": [right, left],
            "local_two": [],
            "local_three": [],
        }
        assert case["controls"].keys() == srcs.keys()
        for name, sources in srcs.items():
            paths, price = decode(
                case["controls"][name],
                record,
                chart,
                combined.copy(),
                active,
                sources,
                {"local_two": 2, "local_three": 3}.get(name, 0),
            )
            assert paths == [pilots[int(src == right)][2] for src in sources]
            prices[name] = price
        assert prices == dict(
            blank=3, left=2, right=2, both=1, reverse=1, local_two=1, local_three=0
        )
        out[f"{spacing}/{r}"] = dict(
            side_forecast=interval,
            side_hits=captures,
            saved=saved,
            center=sites[C],
            contacts=[len(p[2]) - 1 for p in pilots],
            first_hit_shots=[p[0] + 1 for p in pilots],
            prices=prices,
        )
    for s in (3, 4, 6):
        assert out[f"{s}/3"]["side_forecast"][0] > out[f"{s}/4"]["side_forecast"][1]
        assert out[f"{s}/4"]["side_forecast"][0] > out[f"{s}/6"]["side_forecast"][1]
    return out


if __name__ == "__main__":
    assert __debug__
    print(json.dumps({level: verified(level) for level in (3, 202)}, indent=2))
