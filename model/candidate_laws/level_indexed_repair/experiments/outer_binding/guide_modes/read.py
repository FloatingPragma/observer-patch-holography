"""Recover working currents from witnessed free flights and test two held point drives."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
J = tuple(range(-15, 16))
N = 4096


def solve(rhs, r):
    # Finite Dirichlet system. Off-diagonal entries are -1.
    pivots = []
    load = []
    for j, b in zip(J, rhs, strict=True):
        a = F(3) - (F(1, 3) if r and abs(j) == r else 0)
        if load:
            b += load[-1] / pivots[-1]
            a -= 1 / pivots[-1]
        assert a > 0
        pivots.append(a)
        load.append(b)
    out = [F(0)] * 31
    for i in reversed(range(31)):
        out[i] = (load[i] + (out[i + 1] if i < 30 else 0)) / pivots[i]
    return out


def tent(r, odd):
    edge = 16 - r
    return [
        (F(j, r) if odd else F(1))
        if abs(j) <= r
        else F(16 - abs(j), edge) * (-1 if odd and j < 0 else 1)
        for j in J
    ]


def pulse_bounds(r, odd):
    phi = tent(r, odd)
    h = solve(phi, r)
    # Three-door residue on a cumulative train is at most 2/3 per door.
    # Each strip site receives at most two lateral errors. At ±r the third
    # source of error is a returner, with its own residual and 1/3 of a side residual.
    err = F(4, 3) * sum(map(abs, h)) + F(8, 9) * (abs(h[15 - r]) + abs(h[15 + r]))
    center = N * (h[15 + r] - 1)
    return phi, center - err, center + err


def read_flight(book, chart):
    words = {u: bytes.fromhex(s) for u, s in book}
    assert len(words) == len(book)
    paid, received = Counter(), Counter()
    for u, tape in words.items():
        for a in tape:
            assert a < 6
            v = chart[u][int(a >= 3)][a % 3]
            assert v is not None
            (paid if a < 3 else received)[(u, v) if a < 3 else (v, u)] += 1
    assert paid == received
    net = Counter()
    for (u, v), n in paid.items():
        net[u] += n
        net[v] -= n
    (src,) = [u for u, n in net.items() if n > 0]
    pos = Counter()
    u = src
    visits = {}
    while pos[u] < len(words[u]):
        a = words[u][pos[u]]
        assert a < 3
        v = chart[u][0][a]
        pos[u] += 1
        k = words[v][pos[v]]
        assert k >= 3 and chart[v][1][k - 3] == u
        pos[v] += 1
        if u in visits:
            first, n = visits[u]
            assert a == (first + n) % 3
            visits[u] = (first, n + 1)
        else:
            visits[u] = (a, 1)
        u = v
    assert all(pos[v] == len(t) for v, t in words.items())
    return src, u, visits


def inspect(level):
    with gzip.open(HERE / f"level{level}.json.gz") as f:
        d = json.load(f)
    sites, chart, sides = d["sites"], d["chart"], d["sides"]
    assert len(set(sites)) == len(sites) == len(chart) == len(d["addresses"])
    assert len({a[0] for a in d["addresses"][:31]}) == 31
    assert d["positions"] == list(J)
    for i, row in enumerate(sides):
        assert set(chart[i][0]) == set(row) | ({i - 1, i + 1} & set(range(31)))
    assert len({u for row in sides for u in row}) == 33
    dec = [read_flight(b, chart) for b in d["books"]]
    panels = {}
    for name, case in d["cases"].items():
        spacing, tag = name.split("/")
        r = int(spacing)
        active = list(range(31)) + ([sides[t + 15][0] for t in (-r, r)] if r else [])
        for j in active[31:]:
            assert len(set(chart[j][0]) & set(active)) == 1
        h = d["hands"].copy()
        for start in active:
            node = start
            seen = set()
            while node in active:
                assert node not in seen
                seen.add(node)
                node = chart[node][0][(h[node] - 1) % 3]
            assert node is not None
        turns = Counter()
        funds = case["grants"]
        sources = (i for i, n in enumerate(funds) for _ in range(n))
        for number, (src, index) in enumerate(
            zip(sources, case["flights"], strict=True)
        ):
            origin, dest, visits = dec[index]
            assert origin == src and dest not in active
            if number == 0:
                u, credit, side, v, receipt, priority = case["price"]
                assert u == sites[dest] and credit == 1 and side == h[dest]
                if chart[dest][0][side] is not None:
                    assert v == sites[chart[dest][0][side]]
                assert 3 <= receipt <= 5 and priority[receipt - 3] == u
            for u, (side, n) in visits.items():
                assert u in active and side == h[u]
                h[u] = (side + n) % 3
                turns[u] += n
        panel = [F(turns[i], 3) for i in range(31)]
        panels[r, tag] = (
            funds,
            panel,
            all(h[i] == d["hands"][i] for i in active),
            [turns[i] for i in active[31:]],
        )
    assert len(panels) == 34
    assert panels[0, "plain"][1:] == ([3] * 31, True, [])
    results = {}
    for r, correct in ((3, 3), (4, 0), (6, -2)):
        phi = tent(r, True)
        height = {3: 39, 4: 12, 6: 30}[r]
        t = [int(v * height) for v in phi]
        assert t == [v * height for v in phi]
        base, out, rest, side_jobs = panels[r, "flat"]
        assert min(base) >= 0 and rest and len(set(out)) == 1
        assert side_jobs == [out[0], out[0]]
        assert base == [
            out[0] * (1 + (abs(j) == 15)) - (out[0] / 3 if abs(j) == r else 0)
            for j in J
        ]
        wins = []
        for k in (-3, -2, -1, 0, 1, 2, 3, 4):
            funds, x, closed, pocket = panels[r, f"bid{k:+d}"]
            assert [f - b for f, b in zip(funds, base, strict=True)] == [
                v + k * ((j == r) - (j == -r)) for v, j in zip(t, J, strict=True)
            ]
            if closed and x == [a + b for a, b in zip(out, t, strict=True)]:
                assert pocket == [out[0] - height, out[0] + height]
                wins.append(k)
        assert wins == [correct]
        tests = []
        for odd in (False, True):
            f, lo, hi = pulse_bounds(r, odd)
            measured = []
            for source in (-r, r):
                grants, x, _, _ = panels[r, f"pulse{source:+d}"]
                assert grants == [N * int(j == source) for j in J]
                sign = -1 if odd and source < 0 else 1
                obs = sign * sum(a * b for a, b in zip(f, x, strict=True)) - N
                assert lo <= obs <= hi
                measured.append(obs)
            assert (
                lo > 0 if (not odd or r == 6) else hi < 0 if r == 3 else lo <= 0 <= hi
            )
            tests.append((lo, hi, *measured))
        results[r] = (correct, tests)
    return results


def count_below(x, r):
    # Sturm leading minors for the whole tridiagonal matrix.
    p, q = F(1), F(0)
    signs = [1]
    for j in J:
        a = F(3) - (F(1, 3) if r and abs(j) == r else 0)
        p, q = (a - x) * p - q, p
        if p:
            signs.append(1 if p > 0 else -1)
    return sum(a != b for a, b in zip(signs, signs[1:]))


def eigeninterval(r, number):
    lo, hi = 0, 500001
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if count_below(F(mid, 100000), r) >= number:
            hi = mid
        else:
            lo = mid
    return F(lo, 100000), F(hi, 100000)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (3, 202):
        for r, (bid, tests) in inspect(level).items():
            print(
                level,
                r,
                "closed bid",
                bid,
                "point drives",
                [[round(float(v), 3) for v in row] for row in tests],
            )
    for r in (0, 3, 4, 6):
        print(
            r,
            "two smallest static costs",
            [[float(v) for v in eigeninterval(r, n)] for n in (1, 2)],
        )
