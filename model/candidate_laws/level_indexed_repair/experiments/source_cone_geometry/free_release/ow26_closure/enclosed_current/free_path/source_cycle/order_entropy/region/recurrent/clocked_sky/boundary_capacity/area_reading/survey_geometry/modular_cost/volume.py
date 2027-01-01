"""Compare pooled entropy, the directed work response and the paired volume."""

from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "paths.py"))
PANEL, MOVE, ROUTES, OPENINGS, LAST = D["B"]["Q"]["census"]()
L = D["LEAVES"]
H = (0, *L)
DOC = HERE / "volume.json.gz"
DIGEST = "b21b9182df4694ea4c5ad88db288acdf3517ba8af71d8ee5d6607a11c7050e44"
# The two switches for each positive coordinate. Start from the
# listed opening and buyer pair, then reverse that adjacent pair.
SWITCHES = (
    (("2100", 0, 65), ("2200", 65, 7)),
    (("2110", 0, 65), ("2210", 65, 7)),
    (("0000", 0, 33), ("0210", 0, 33)),
    (("2200", 7, 65), ("2120", 65, 33)),
)


def modes():
    axes = [tuple(int(i == j) for i in range(12)) for j in range(12)]
    p = (0, 0, 0, 1) * 3
    a = (0, 0, 1, 0, -1, 0, -1, -1, 1, 0, 0, 0)
    b = (-1, 0, -1, -1, 1, 0, 0, 0, 0, 0, 1, 0)
    h = tuple(x - y for x, y in zip(a, b, strict=True))
    shear = (0, 0, 1, 0, 0, 0, -1, 0, 0, 0, 0, 0)
    return [(0,) * 12] + [
        tuple(t * x for x in v) for v in [*axes, p, a, b, h, shear] for t in (1, -1)
    ]


def relocated(gate, digits, b, c):
    # Relabel the leaves by the cyclic order and preserve their door
    # positions relative to the return to 0.
    f = D["roles"](gate)
    back = {i: PANEL["doors"][str(i)].index(0) for i in L}
    z = {0: (int(digits[0]) + L.index(gate)) % 3}
    for i, v in zip(PANEL["sites"][1:], digits[1:], strict=True):
        z[f[i]] = (int(v) + back[f[i]] - back[i]) % 3
    return tuple(z[i] for i in PANEL["sites"]), f[b], f[c]


def orders():
    # Contract each reserved pair into one edge. Complete the balanced
    # directed multigraph with at least one spare copy of every transition.
    out = defaultdict(list)
    used = Counter()
    for j in range(12):
        for sign in (1, -1):
            for index in range(max(abs(v[j]) for v in modes())):
                for change in SWITCHES[j % 4]:
                    s, b, c = relocated(L[j // 4], *change)
                    if sign < 0:
                        b, c = c, b
                    used[s, b] += 1
                    used[MOVE[s][b], c] += 1
                    goal = MOVE[MOVE[s][b]][c]
                    assert MOVE[MOVE[s][c]][b] == goal
                    out[s].append((goal, (b, c), (j, sign, index)))
    k = max(used.values()) + 1
    for s in sorted(OPENINGS):
        for b in H:
            out[s].extend([(MOVE[s][b], (b,), None)] * (k - used[s, b]))
    trail = []
    stack = [(D["B"]["U"], (), None)]
    while stack:
        u = stack[-1][0]
        if out[u]:
            stack.append(out[u].pop())
        else:
            trail.append(stack.pop())
    assert not any(out.values())
    plans = []
    for v in modes():
        plan = []
        s = D["B"]["U"]
        edges = Counter()
        for goal, pair, change in reversed(trail):
            if change is not None:
                j, sign, index = change
                if sign * v[j] > index:
                    pair = pair[::-1]
            for b in pair:
                edges[s, b] += 1
                plan.append(b)
                s = MOVE[s][b]
            assert s == goal
        if not plans:
            assert len(edges) == 216 and set(edges.values()) == {k}
        assert s == D["B"]["U"] and len(plan) == 216 * k
        plans.append(plan)
    return k, plans


def acquire():
    bank = run_path(str(HERE / "acquire.py"))["BANK"]
    samples = [bank["acquire"]([*bank["F"]["WARM"], *o, *o]) for o in orders()[1]]
    return json.dumps(samples, sort_keys=True, separators=(",", ":")).encode()


def probes():
    # Basis for all variations at fixed buyer and issue totals by outlet.
    for c in L:
        for side in (1, 2):
            yield Counter(
                {D["column"](c, side, j): v for j, v in enumerate((1, -1, -1, 1))}
            )
        roles = D["roles"](c)
        i, j = roles[7], roles[65]

        def path(seq):
            end = D["column"](c, 1, 0)[-1]
            return tuple(
                (u, PANEL["doors"][str(u)].index(v)) for u, v in zip(seq, seq[1:])
            ) + (end,)

        for group in (
            [(c,), (0, c, 0, i, 0, j, 0, c), (0, c), (c, 0, i, 0, j, 0, c)],
            [(i, 0, c), (c, 0, j, 0, c), (i, 0, j, 0, c), (c, 0, c)],
        ):
            yield Counter(
                {
                    path(seq): sign
                    for seq, sign in zip(group, (1, 1, -1, -1), strict=True)
                }
            )


def rank_test(q, axes):
    cols = [D["margins"]({p: 1}) for p in q]
    fixed = [[c[k][key] for c in cols] for k in (0, 2) for key in D["margins"](q)[k]]
    assert len(q) == 51 and D["rank"](fixed) == 39
    assert len(axes) == D["rank"]([[v[p] for p in q] for v in axes]) == 12
    assert set(q.values()) == {1, 2, 3, 6, 12, 21}
    baseline = geometry(q)
    for v in axes:
        assert set(v) <= set(q)
        tables = D["margins"](v)
        assert all(not any(tables[k].values()) for k in (0, 2))
    measures = []
    for v in axes:
        costs = v.copy()
        costs.update(q)
        if any(n < 0 for n in costs.values()):
            raise AssertionError
        cur = geometry(costs)
        measures.append(
            [
                x - y
                for x, y in zip(
                    cur["dist"] + cur["loops"],
                    baseline["dist"] + baseline["loops"],
                    strict=True,
                )
            ]
        )
    assert D["rank"]([v[:6] for v in measures]) == 6
    assert D["rank"](measures) == 9
    assert all(measures[i] == measures[i + 1] for i in (0, 4, 8))
    # Minimum mean sweep at fixed frequency of at most two issues,
    # on the nonnegative histogram polytope.
    corner = Counter(q)
    for a, v in zip((1, -1, 0, 2) * 3, axes, strict=True):
        corner.update({p: a * w for p, w in v.items()})
    assert min(corner.values()) == 0
    compare(q, corner, (1, -1, 0, 2) * 3)
    assert sum(D["sweep"](p) * n for p, n in corner.items()) == 36
    print("39 constraints. 12 directions. Ranges and loops recover nine coordinates.")


def geometry(h):
    scale = F(4, 3 * sum(h.values()))
    table = D["margins"](h)[1]

    def g(i, b):
        return scale * table[b, i]

    def d(i, b):
        return g(i, i) + g(b, b) - g(i, b) - g(b, i)

    def loop(i, j):
        return g(i, 0) + g(j, i) + g(0, j) - g(j, 0) - g(i, j) - g(0, i)

    K = [[(d(i, 0) + d(0, j) - d(i, j)) / 2 for j in L] for i in L]
    determinant = D["det"](K)
    assert determinant > 0 and K[0][0] > 0 and D["det"]([a[:2] for a in K[:2]]) > 0
    edges = [d(i, j) for i, j in combinations(L, 2)]
    loops = [loop(i, j) for i, j in zip(L, L[1:] + L[:1], strict=True)]
    return dict(
        dist=[d(0, i) for i in L] + edges,
        loops=loops,
        trace=3 * sum(K[i][i] for i in range(3)) - F(2, 3) * sum(map(sum, K)),
        volume2=determinant / 36,
        self_work=g(0, 0),
        area2=(sum(edges) ** 2 - 2 * sum(e * e for e in edges)) / 16,
    )


def totals(v):
    return sum(v[::4]) + sum(v[1::4]), sum(v[2::4]), sum(v[3::4])


def compare(reference, h, v):
    a, b = geometry(reference), geometry(h)
    N = sum(reference.values())
    assert sum(h.values()) == N
    for k in (0, 2):
        assert D["margins"](reference)[k] == D["margins"](h)[k]
    x, y, z = totals(v)
    delta = h.copy()
    delta.subtract(reference)
    assert sum(n for p, n in delta.items() if len(p) <= 2) == x
    assert sum(n for p, n in delta.items() if len(p) == 1) == y
    assert sum(n for p, n in delta.items() if D["flag"](p)[1]) == z
    assert sum(n * D["sweep"](p) for p, n in delta.items()) == 2 * x - 3 * z
    assert N * (b["trace"] - 3) == F(4, 9) * (24 * y - 11 * x)
    assert N * (b["self_work"] - a["self_work"]) == F(4, 3) * (3 * y - x)
    assert N * sum(b["loops"]) == F(4, 3) * (x - 2 * z)
    assert N * (sum(b["dist"][3:]) - 2) == -F(4, 3) * x
    # Verify the modular pairing exactly, including unequal fractions in mixtures.
    for prime, power in ((2, y - x + z), (3, x - z), (7, 0)):

        def exponent(p):
            m = F(reference[p] * 216, N)
            assert m.denominator == 1
            return sum(m.numerator % prime**i == 0 for i in range(1, 6))

        assert sum(n * exponent(p) for p, n in delta.items()) == power
    if x == 0:
        assert (
            b["area2"] <= a["area2"]
            and 6 * sum(n * D["sweep"](p) for p, n in h.items()) >= N
        )
    return b


def volume_controls(base, observed):
    # Pool probabilities linearly before evaluating the geometry.
    N = sum(base.values())
    axis = [observed[1 + 2 * i : 3 + 2 * i] for i in range(12)]
    for sign, keep_sweep in ((1, False), (-1, False), (1, True), (-1, True)):
        x = F(sign, (4 if keep_sweep else 2) * N)
        z = F(2, 3) * x if keep_sweep else 0
        y = x / 3 + F(3, 32) * ((1 - F(2, 3) * x) ** -2 - 1)
        weights = [F(w * N, 3) for w in (x, 0, y, z)] * 3
        assert sum(map(abs, weights)) < 1
        h = Counter(base)
        for w, pair in zip(weights, axis, strict=True):
            arm = pair[int(w < 0)]
            for p in h:
                h[p] += abs(w) * (arm[p] - base[p])
        g = compare(base, h, weights)
        assert g["volume2"] == F(1, 324)
        assert g["dist"] != geometry(base)["dist"]
        t = 1 - F(2, 3) * x
        assert g["dist"][3:] == [F(2, 3) * t] * 3
        assert g["dist"][:3] == [1 / (3 * t * t) + F(2, 9) * t] * 3
        assert g["area2"] == t * t / 12
        if keep_sweep:
            assert sum((h[p] - base[p]) * D["sweep"](p) for p in h) == 0
        if sign < 0:
            # KL <= chi-square, log(3/2) > 1/3 and log(2) > 1/2.
            chi = sum((h[p] - base[p]) ** 2 / base[p] for p in base) / N
            assert chi < -(x - z) / 3 - y / 2
            print("Certified entropy gain exceeds", float(-(x - z) / 3 - y / 2 - chi))
        print("Matched volume, short, singleton and return changes", x, y, z)


def check():
    k, plans = orders()
    assert k == 4
    raw = gzip.decompress(DOC.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if sys.argv[1:]:
        assert acquire() == raw
    _, q = D["census"](PANEL, MOVE, ROUTES, OPENINGS, LAST)
    axes = list(probes())
    rank_test(q, axes)
    base = Counter({p: k * m for p, m in q.items()})
    original = geometry(base)
    assert original["volume2"] == F(1, 324) and original["area2"] == F(1, 12)
    assert sum(D["sweep"](p) * n for p, n in base.items()) == 54 * k
    observed = []
    clocks = []
    for j, (bank, v, plan) in enumerate(
        zip(json.loads(raw), modes(), plans, strict=True)
    ):
        h, dates, ticks = D["read"](PANEL, bank)
        observed.append(h)
        clocks.append(ticks)
        expected = base.copy()
        for a, s in zip(v, axes, strict=True):
            expected.update({p: a * w for p, w in s.items()})
        assert h == expected
        D["clock_measurement"](h, dates, ticks, None, k, fixed=False)
        cur = compare(base, h, v)
        assert (cur["dist"] == original["dist"]) == (j == 0 or 25 <= j <= 32)
        if 25 <= j <= 32:
            assert cur["self_work"] == original["self_work"]
            assert cur["loops"] != original["loops"]
            if j >= 31:
                assert sum(cur["loops"]) == 0
        if j >= 33:
            assert cur["trace"] == 3 and cur["volume2"] < original["volume2"]
        rows = list(D["W"]["G"]["routes"](PANEL, bank))[6:]
        assert [a[0] for a, _, _ in rows] == plan + plan
    assert len(observed) == 35 and all(x == clocks[0] for x in clocks)
    print("35 double circuits. Per-period receipt ticks", clocks[0])
    print(
        "Four opposite changes hide in the six work ranges. One also preserves total circulation."
    )
    volume_controls(base, observed)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Use assertions. Add --acquire to repeat 35 banks.")
    check()
