"""Unconditional entropy of the final door at 129 from three independent work readings."""

from collections import Counter
from dataclasses import replace
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
FORK = run_path(str(LAW / "openRSI/community/forks/read.py"))
CASES = (
    ([38, 37, 33, 0, 7, 96, 129, 134, 64, 1], [35, 56, 45, 46], 16784, 1000000),
    (
        [64, 129, 134, 96, 33, 38, 35, 37, 56, 1, 6, 3, 5, 24],
        [71, 68, 93, 94],
        772064,
        40000000,
    ),
)
PANEL = [129, 64, 134, 96]
X = 136
OFFERS = {
    16784: [
        (100, 36, 23, 120, 273),
        (103, 35, 22, 119, 273),
        (97, 44, 23, 120, 273),
        (99, 36, 26, 120, 273),
        (79, 36, 23, 175, 265),
    ],
    772064: [
        (4925, 11279, 1500, 1360),
        (4928, 11278, 1499, 1359),
        (4924, 11279, 1503, 1360),
        (4784, 11279, 1500, 1728),
    ],
}
DIGEST = "07dd6908abfa40ea636e23e8931748e8e9cf93168d58efe8f21cc8184174b7f1"


def acquire(cases=CASES, offers=OFFERS):
    import numpy as np

    sys.path.insert(0, str(LAW))
    from engine import Settlement
    from opening import prepare

    base = prepare(2, seed=1492, reverse_priority=True)
    data = []
    for core, feed, n, amount in cases:

        def layout(ids):
            assert base.active[ids].all()
            active = np.zeros(X + 1, dtype=bool)
            active[ids] = 1
            near = np.full((X + 1, 3), X, dtype=np.int32)
            pri = np.full_like(near, -1)
            for u in ids:
                near[u] = [v if v in ids else X for v in base.near[u]]
                payers = [v for v in base.priority[u] if v in ids]
                pri[u, : len(payers)] = payers
            hand = base.hand[: X + 1].copy()
            return replace(
                base,
                sink=X,
                active=active,
                near=near,
                priority=pri,
                hand=hand,
                stock=active.astype(np.int32),
                mask=np.zeros(X + 1, dtype=np.uint8),
                bea=129,
            )

        ids = core + feed
        chart = layout(ids)
        chart.stock[feed[-1]] += amount
        bank = Settlement(chart).advance()
        assert bank.settled and (bank.stock[ids] == 1).all() and bank.stock[X] == amount
        other = Settlement(chart).advance(reverse=True)
        assert other.settled and np.array_equal(bank.tape, other.tape)
        del other
        from continuation import reserve, advance_reserved

        buyers = list(dict.fromkeys(PANEL + [core[0]]))
        survey = []
        control = (offers[n][0][0] - 1,) + offers[n][0][1:]
        for vector in offers[n] + [control]:
            order = dict(zip(buyers, vector, strict=True))
            b = reserve(bank, order)
            advance_reserved(b, order)
            assert b.settled and b.stock[X] == amount + sum(vector)
            same = np.array_equal(b.hand, bank.hand)
            assert same == (vector != control)
            logs = []
            for v in ids:
                old = bank.words(v)
                new = b.words(v)
                assert np.array_equal(new[: len(old)], old)
                logs.append(new[len(old) :].tobytes().hex())
            survey.append(logs)
            del b, old, new
        data.append(
            dict(
                core=core,
                feed=feed,
                budget=amount,
                work=survey,
                near=chart.near[ids].tolist(),
                inlet=chart.priority[ids].tolist(),
                first=chart.hand[ids].tolist(),
                books=[bank.words(u).tobytes().hex() for u in core],
                feeder=[sha256(bank.words(u).tobytes()).hexdigest() for u in feed],
            )
        )
        print(
            len(core),
            int(bank.sent[feed[0], list(chart.near[feed[0]]).index(core[0])]),
            flush=True,
        )
        del bank
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def length(g, u, parent):
    # Maximum trip lengths ending elsewhere and ending by return.
    best = [0, 0]
    for j in range(3):
        paid = 0
        for v in g[u][j:] + g[u][:j]:
            paid += 1
            if v == parent or v == X:
                k = int(v == parent)
                best[k] = max(best[k], paid)
                break
            loss, back = length(g, v, u)
            best[0] = max(best[0], paid + loss)
            paid += back
    return tuple(best)


def solve(array, n):
    rows = [list(map(F, row)) for row in array]
    assert len(rows) == n
    for j in range(n):
        k = next(i for i in range(j, n) if rows[i][j])
        rows[j], rows[k] = rows[k], rows[j]
        rows[j] = [x / rows[j][j] for x in rows[j]]
        for k in range(n):
            if k != j:
                rows[k] = [
                    x - rows[k][j] * y for x, y in zip(rows[k], rows[j], strict=True)
                ]
    return [r[n:] for r in rows]


def bought(row, g, inlet, n, offers=OFFERS):
    # Count incoming payments at the inlet as additional measured funding.
    core, feed = row["core"], row["feed"]
    ids = core + feed
    buyers = list(dict.fromkeys(PANEL + [core[0]]))
    trials = []
    hand = {
        u: (row["first"][i] + len(bytes.fromhex(row["books"][i])) // 2) % 3
        for i, u in enumerate(core)
    }
    control = (offers[n][0][0] - 1,) + offers[n][0][1:]
    for vector, logs in zip(offers[n] + [control], row["work"], strict=True):
        budget = dict(zip(buyers, vector, strict=True))
        tape = {u: bytes.fromhex(w) for u, w in zip(ids, logs, strict=True)}
        sends = {}
        for u in ids:
            assert all(t < 6 for t in tape[u])
            outs = [k for k in tape[u] if k < 3]
            assert all(b == (a + 1) % 3 for a, b in zip(outs, outs[1:]))
            if outs and u in hand:
                assert outs[0] == hand[u]
            balance = budget.get(u, 0)
            for code in tape[u]:
                balance += 1 if code >= 3 else -1
                assert balance >= 0
            assert balance == 0
            for j, v in enumerate(g[u]):
                if v != X:
                    assert outs.count(j) == tape[v].count(3 + inlet[v].index(u))
            sends[u] = len(outs)
        closed = all(z % 3 == 0 for z in sends.values())
        assert closed == (vector != control)
        if closed:
            budget[core[0]] += tape[core[0]].count(3 + inlet[core[0]].index(feed[0]))
            trials.append([budget[i] for i in buyers] + [sends[i] // 3 for i in PANEL])
    work = solve(trials, len(buyers))[:4]
    assert work == list(map(list, zip(*work)))
    return work


def recover(single):
    """Use three undirected marginals only. Recover direction and central response."""
    q = [1 - x for x in single]
    a, b, c = [sum(q) / 2 - x for x in q]
    assert min(a, b, c) > 0
    w = (b * c, c * a, a * b)
    p = tuple(x / sum(w) for x in w)
    u = p[0] * p[1] / c
    assert p[1] * p[2] == u * a and p[0] * p[2] == u * b
    return p, u


def readings(row, case):
    core, feed, n, budget = case
    ids = core + feed
    assert row["core"] == core and row["feed"] == feed and row["budget"] == budget
    g = dict(zip(ids, row["near"], strict=True))
    inlet = dict(zip(ids, row["inlet"], strict=True))
    for u in ids:
        assert len(g[u]) == 3
        assert sorted(v for v in inlet[u] if v != -1) == sorted(
            v for v in g[u] if v != X
        )
        assert all(u in g[v] and u % 2 != v % 2 for v in g[u] if v != X)
    assert sum(v != X for u in ids for v in g[u]) == 2 * (len(ids) - 1)
    for i, v in enumerate(feed):
        assert set(g[v]) == {
            X,
            core[0] if not i else feed[i - 1],
            feed[i + 1] if i + 1 < len(feed) else X,
        }
    doors = {u: g[u] for u in core}
    period, _ = FORK["periods"](doors, core[0])
    assert period[0] == n and period[2] == 1
    assert length(g, core[0], feed[0]) == ((13, 9) if n == 16784 else (16, 19))
    assert g[129] == PANEL[1:]

    # First predict from direct purchases alone.
    work = bought(row, g, inlet, n)
    u = work[0][0]
    p = tuple(u - x for x in work[0][1:])
    G = [
        [u + work[i][j] - work[i][0] - work[0][j] for j in (1, 2, 3)] for i in (1, 2, 3)
    ]
    for i, j in product(range(3), repeat=2):
        assert u * (int(i == j) - G[i][j]) == int(i == j) * p[i] - p[i] * p[j]
    a, b, c = G[0]
    _, d, e = G[1]
    f = G[2][2]
    V = a * d * f + 2 * b * c * e - a * e * e - d * c * c - f * b * b
    Q = a * d - b * b + a * f - c * c + d * f - e * e
    assert u == F(552, 1049) and V == F(141, 1049)
    assert Q == (F(911, 1049) if n == 16784 else F(335221, 386032))
    assert sum(p) == 1 and min(p) > 0

    # Then compare with 129's earlier issues at every entrance over a cycle.
    tapes = {i: bytes.fromhex(w) for i, w in zip(core, row["books"], strict=True)}
    h = dict(zip(ids, row["first"], strict=True))
    cursor = Counter()
    root = core[0]
    counts = Counter()
    trial = 0
    pairs = triples = 0
    singles = [0, 0, 0]
    choices = Counter()
    while cursor[root] < len(tapes[root]):
        if trial == 4096:
            assert all(cursor[i] for i in core)
            start = h.copy()
            for i in core:
                j = g[i][(h[i] - 1) % 3]
                assert j not in core or g[j][(h[j] - 1) % 3] != i
        if trial == 4096 + n:
            assert h == start
        if 4096 <= trial < 4096 + n:
            k = tapes[129][cursor[129] - 1]
            counts[k] += 1
            other = tuple(tapes[w][cursor[w] - 1] for w in PANEL[1:])
            choices[other, k] += 1
            facing = [g[w][d] == 129 for w, d in zip(PANEL[1:], other, strict=True)]
            for i in range(3):
                singles[i] += int(i == k or facing[i])
            assert not facing[k]
            contacts = 1 + sum(facing)
            pairs += contacts * (contacts - 1) // 2
            triples += contacts == 3
        now, prev = root, feed[0]
        while now in doors:
            k = cursor[now]
            rx, tx = tapes[now][k : k + 2]
            assert rx == 3 + inlet[now].index(prev) and tx == h[now]
            h[now] = (h[now] + 1) % 3
            cursor[now] += 2
            prev, now = now, g[now][tx]
        assert now in (X, feed[0])
        trial += 1
    assert trial > 4096 + n and all(cursor[i] == len(tapes[i]) for i in core)
    for other, key in choices:
        for j, v in enumerate(PANEL[1:]):
            value = choices[other, key] if g[v][other[j]] != 129 else 0
            assert choices[other, j] == value
    observed = [F(x, n) for x in singles]
    assert observed == [G[i][i] for i in range(3)]
    assert recover(observed) == (p, u)
    print("Singles", singles)
    assert tuple(F(counts[j], n) for j in range(3)) == p
    assert V * n == triples and Q * n == pairs
    assert u == (3 + 9 * V) / 8 and p[1] == 2 * u / 3
    print("Pair sum and triples", pairs, triples)
    print(len(core), "workers", trial, "entrances", n, "compared", dict(counts))
    return p, u, V, Q


def log_bounds(x):
    y = (x - 1) / (x + 1)
    assert 0 <= y <= F(3, 5)
    low = sum(2 * y**j / j for j in range(1, 81, 2))
    return low, low + 2 * y**81 / (81 * (1 - y * y))


def entropy(p):
    return tuple(sum(z * log_bounds(1 / z)[i] for z in p) for i in (0, 1))


def area(q, v):
    # The integration rule in experiments/tidal_shape/reply_area/three/surface.py
    # with an absolute majorant for the signed series in comparison/ADVANCE.
    s = q - v
    assert s > 0 and s * s >= 4 * v
    a, b, c = 1 - 3 * v, 2 - 3 * s, 1 - 3 * s + 9 * v
    r = (a + b, -a * b - c, a * c)
    signed = min(r) < 0
    radius = F(4, 3) if signed else F(3, 2)
    assert 1 - sum(abs(x) * radius**j for j, x in enumerate(r, 1)) > F(1, 8)
    coeff = [F(1)]
    for n in range(1, 160 if signed else 100):
        coeff.append(
            sum(x * (2 * n + j) * coeff[n - j] for j, x in enumerate(r, 1) if j <= n)
            / (2 * n)
        )
    tail = 23 / radius ** len(coeff)
    low = sum(6 * F(-1, 3) ** i / (2 * i + 1) for i in range(50))
    high = low + F(6, 101 * 3**50)
    A = D = F(0)
    for n, w in enumerate(coeff):
        m2 = F(4, (2 * n + 5) * (2 * n + 7))
        m1 = m2 * F(4, 2 * n + 3)
        m0 = m1 * F(6, 2 * n + 1)
        da = q * m0 + 6 * v * (1 + s) * m1 + 27 * v * v * m2
        dd = (m0 + 3 * v * m1) / 2
        if n == 0:
            a0, d0 = da, dd
        A += w * da
        D += w * dd

    def bounds(total, first):
        lower = total - tail * first if signed else total
        assert lower > 0
        return low * lower, high * (total + tail * first)

    return bounds(A, a0), bounds(D, d0)


def gain(p, u, d, omega=F(0)):
    from math import comb

    x, y, z = (3 * v - 1 for v in p)
    b, c = -x * y - x * z - y * z, -x * y * z
    k = abs(b) + abs(c)
    assert k < F(1, 10)
    first = u / 2 + omega * (p[0] * p[1] + p[0] * p[2] + p[1] * p[2]) / u
    second = u * u / 3 + omega * (2 * p[0] * p[1] * p[2]) / u
    val = F(0)
    for n in range(20):
        for j in range(n + 1):
            m = 2 * n + j
            val += (
                comb(n, j)
                * b ** (n - j)
                * c**j
                * (3 * first / ((m + 1) * (m + 2)) + 9 * second / (m + 2))
            )
    error = k**20 / (1 - k) * (3 * first / 2 + 9 * second / 2)
    return ((val - error) / d[1], (val + error) / d[0])


def show(name, x):
    lo, hi = x
    j = int(lo * 10**10)
    assert 0 < j < lo * 10**10 <= hi * 10**10 < j + 1
    print(name, j, "to", j + 1, "in 1e-10")


def check():
    if sys.argv[1:]:
        assert sys.argv[1:] == ["--acquire"]
        assert acquire() == gzip.decompress((HERE / "price.gz").read_bytes())
    raw = gzip.decompress((HERE / "price.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    visit = run_path(str(LAW / "openRSI/community/paired/feeder.py"))["visit"]
    for q in product((-1, 1), repeat=3):
        assert visit(q) in (270, 284, 292)
    summary = []
    for row, case in zip(json.loads(raw), CASES, strict=True):
        p, u, V, Q = readings(row, case)
        H = entropy(p)
        A, D = area(Q, V)
        eta = gain(p, u, D)
        summary.append((H, A, eta, Q))
        print(p, u, V, Q)
        show("H", H)
        show("Area", A)
        show("Gain", eta)
    (h0, a0, k0, q0), (h1, a1, k1, q1) = summary
    dh = (h1[0] - h0[1], h1[1] - h0[0])
    da = (a0[0] - a1[1], a0[1] - a1[0])
    secant = dh[0] / da[1], dh[1] / da[0]
    assert k1[1] < secant[0] < secant[1] < k0[0]
    show("Entropy gain", dh)
    show("Area lost", da)
    show("Ratio", secant)
    conditional = tuple((q0 - q1) * x for x in log_bounds(F(3, 2)))
    assert 0 < conditional[0] < conditional[1] < dh[0]
    show("Conditional entropy gain", conditional)
    show("Conditional ratio", (conditional[0] / da[1], conditional[1] / da[0]))
    show("Information gain", (dh[0] - conditional[1], dh[1] - conditional[0]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
