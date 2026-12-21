"""Independent check of predicted first-receipt discounts and off-source work.

Read the saved journals only. Solve the finite Dirichlet equations and the
distance algebra independently of the paid work survey.
"""

from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations
from math import exp, sqrt
from pathlib import Path
import gzip
import json

from mpmath.ctx_iv import MPIntervalContext
from sympy import Matrix, eye, ones, symbols, factor

HERE = Path(__file__).resolve().parent
PULSE = HERE.parent / "row_04/reserve_pulse.json.gz"
JOURNAL = "88d6150851dd5ac7c03c6b93323383335aac41c14c2a4d8ec6af88680297d163"
KAPPA = 2 * exp((sqrt(5) - 3) / 32) / 165
V = range(20)
PROBES = ((6, 15), (5, 19), (8, 18), (14, 13))
iv = MPIntervalContext()
iv.dps = 48


def contacts():
    journal = json.loads(gzip.decompress(PULSE.read_bytes()))["actual"]["journal"]
    assert (
        sha256(
            json.dumps(journal, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest()
        == JOURNAL
    )
    edges = sorted(set(tuple(r["homes"]) for r in journal if r["kind"] == "load"))
    assert len(edges) == 30
    nb = [[v for v in V if tuple(sorted((i, v))) in edges] for i in V]
    assert all(len(s) == 3 for s in nb)
    dist = []
    for i in V:
        h = {i: 0}
        for t in range(5):
            for u in list(h):
                for v in nb[u]:
                    h.setdefault(v, t + 1)
        assert len(h) == 20
        dist.append([h[j] for j in V])
    return journal, edges, nb, dist


def clock(nb, d):
    # h=(1+kappa)^(-T) in expectation. Last payment tick included.
    marks = [258, 80, 31, 13, 8, 6]
    for i, j in permutations(V, 2):
        assert 4 * marks[d[i][j]] == sum(marks[d[x][j]] for x in nb[i])
    k = 2 * iv.exp((iv.sqrt(5) - 3) / 32) / 165
    assert (1 + k) ** (-2400) < iv.mpf("1e-12")
    return [str(F(n, 258)) for n in marks]


def precision(nb, d, score, starts):
    # Second discount g = E[(1+k)^(-2T)]. Solve from the outside in.
    h = list(map(float, map(F, score)))
    w = 5 + KAPPA
    g = [0.0] * 5 + [1.0]
    g[4] = w / 3
    g[3] = (w * g[4] - 1) / 2
    g[2] = (w - 1) * g[3] - g[4]
    g[1] = (w - 1) * g[2] - g[3]
    g[0] = w * g[1] - 2 * g[2]
    g = [v / g[0] for v in g]
    assert all(
        abs(w * g[d[i][j]] - sum(g[d[x][j]] for x in nb[i])) < 1e-12
        for i, j in permutations(V, 2)
    )

    # The common path to the first of the two targets is counted twice.
    def covariance(i, a, b):
        x, y = d[i][a], d[i][b]
        r = d[a][b]
        return h[r] * (g[x] + g[y]) / (1 + g[r]) - h[x] * h[y]

    def pooled(s, t):
        value = 0
        for i in starts:
            x = [j for j in V if d[i][j] == s]
            y = [j for j in V if d[i][j] == t]
            value += sum(covariance(i, a, b) for a in x for b in y) / (len(x) * len(y))
        return value / (len(starts) ** 2)

    return dict(
        shell_se=[round(sqrt(pooled(i, i)), 9) for i in range(1, 6)],
        gap_se=[
            round(sqrt(pooled(i, i) + pooled(i + 1, i + 1) - 2 * pooled(i, i + 1)), 9)
            for i in range(1, 5)
        ],
    )


def archival(journal, d):
    # Each transfer contributes two local stamps. Reconstruct the holder's
    # own elapsed ticks between receipt and departure. Ignore global order.
    totals = [0.0] * 6
    observations = [0] * 6
    records = []

    def read(start, events):
        remaining = [[] for h in V]
        for homes, ts, prices in events:
            assert sorted(prices) == [6, 7]
            i = prices.index(7)
            remaining[homes[i]].append((ts[i], homes[1 - i], ts[1 - i]))
        size = sum(map(len, remaining))
        for tape in remaining:
            tape.sort(reverse=True)
        first = {start: 0}
        holder = start
        arrival = elapsed = 0
        for _ in range(size):
            departure, receiver, receipt = remaining[holder].pop()
            assert departure > arrival
            elapsed += departure - arrival
            holder, arrival = receiver, receipt
            first.setdefault(holder, elapsed)
        # The last completed payment alone must already span the entire window.
        assert elapsed >= 2400
        for i in V:
            t = first.get(i, 2401)
            score = (1 + KAPPA) ** (-t) if t <= 2400 else 0
            totals[d[start][i]] += score
            observations[d[start][i]] += 1
        records.append(
            dict(
                start=start,
                last_completed_payment=elapsed,
                visits=sum(t <= 2400 for t in first.values()) - 1,
            )
        )

    read(
        0,
        [
            (r["homes"], r["local_ticks"], r["before"]["reserve2"])
            for r in reversed(journal)
            if r["outcome"] == "transferred"
        ],
    )
    pins = {
        "rate": "b965de2eaa3cbce13917fe17e2e90d3e7fd31efa3a92608feada33476d4da26d",
        "direction": "c537be5648de408a1e83b56f3f8b9ac091d2d3d46fe91c362739478dd764c66f",
    }
    for name, pin in pins.items():
        raw = gzip.decompress((HERE.parent / f"holder_{name}.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == pin
        for h, rows in zip((0, 13, 5, 19), json.loads(raw), strict=True):
            read(
                h,
                [(r[3], r[5], r[7]) for r in reversed(rows) if r[-1] == "transferred"],
            )
    return dict(
        pins=pins,
        runs=records,
        counts=observations,
        means=[round(x / n, 9) for x, n in zip(totals, observations, strict=True)],
    )


def algebra(d):
    shells = [Matrix([[int(d[i][j] == k) for j in V] for i in V]) for k in range(6)]
    A = shells[1]
    # The powers of A and the six shell matrices span the same space.
    C = Matrix.hstack(*(s.reshape(400, 1) for s in shells))
    M = Matrix.hstack(*((A**k).reshape(400, 1) for k in range(6)))
    assert M.rank() == C.rank() == M.row_join(C).rank() == 6
    x = symbols("x")
    poly = (x - 3) * (x**2 - 5) ** 3 * (x - 1) ** 5 * x**4 * (x + 2) ** 4
    assert A.charpoly(x).as_expr() == poly.expand()
    # 3 times the angular cosine equals X+sqrt(5)Y.
    X = 3 * (shells[0] - shells[5]) + shells[2] - shells[3]
    Y = shells[1] - shells[4]
    assert A * X == 5 * Y and A * Y == X
    assert X * X + 5 * Y * Y == 20 * X and X * Y + Y * X == 20 * Y
    assert X.trace() == 60 and Y.trace() == 0
    return 3 * eye(20) - A, str(factor(poly))


def routes(nb, L, source, target):
    # Exact independent accumulation of all immediate means for one source.
    # Bareiss elimination on a grounded unit Laplacian, positive pivots.
    def trees(removed):
        ids = [i for i in V if i not in removed]
        a = [[int(L[i, j]) for j in ids] for i in ids]
        previous = 1
        while len(a) > 1:
            pivot = a[0][0]
            assert pivot > 0
            a = [
                [
                    (pivot * w - v[0] * z) // previous
                    for w, z in zip(v[1:], a[0][1:], strict=True)
                ]
                for v in a[1:]
            ]
            previous = pivot
        return a[0][0] if a else 1

    def lists(prefix):
        if prefix[-1] == target:
            yield prefix
        else:
            for i in nb[prefix[-1]]:
                if i not in prefix:
                    yield from lists(prefix + [i])

    net = [[0] * 20 for h in V]
    count = total = 0
    for path in lists([source]):
        w = trees(path)
        total += w
        count += 1
        for i, j in zip(path, path[1:]):
            net[i][j] -= w
            net[j][i] += w
    assert total == trees([target]) == 5184000
    return count, total, net


def static(edges, nb, L, d):
    # Sixty times the potential, with an irrelevant global shift.
    G = Matrix([[-[0, 19, 27, 32, 34, 35][d[i][j]] for j in V] for i in V])
    assert L * G == 60 * eye(20) - 3 * ones(20)
    count, total, net = routes(nb, L, 2, 0)
    circuits = anchors = 0
    for u, v in permutations(V, 2):
        potential = [int(G[i, v] - G[i, u]) for i in V]
        currents = {(i, j): potential[i] - potential[j] for i, j in edges}
        assert all(
            sum(potential[i] - potential[j] for j in nb[i])
            == 60 * ((i == v) - (i == u))
            for i in V
        )
        circuits += len(currents)
        if (u, v) == (2, 0):
            assert all(currents[i, j] * total == 60 * net[i][j] for i, j in edges)
        # For every placement count the shell-difference probes for which
        # the other pole contributes exactly zero and no centre is touched.
        classes = set()
        for i, j in edges:
            if u in (i, j) or v in (i, j) or d[i][u] != d[j][u]:
                continue
            k, h = sorted((d[i][v], d[j][v]))
            if h == k + 1:
                assert abs(currents[i, j]) == [0, 8, 5, 2, 1][k]
                classes.add(k)
        anchors += int(len(classes) == 4)
    assert circuits == 11400
    details = []
    for k, (i, j) in enumerate(PROBES, 1):
        assert d[i][0] == k and d[j][0] == k + 1 and d[i][2] == d[j][2] > 0
        assert 60 * net[i][j] == total * [0, 8, 5, 2, 1][k]
        # Distinct conditional forecast for the free-pair calorimeter. It
        # requires a separate subtraction of the measured circuit work.
        x = eye(20)[:, 0] - eye(20)[:, 2]
        y = eye(20)[:, j] - eye(20)[:, i]
        costs = []
        for sign in (1, -1):
            charge = x + sign * y
            w = F((charge.T * G * charge)[0]) / 60
            assert w == F(23, 15) - 2 * sign * F(net[i][j], total)
            costs.append(str(w))
        details.append(
            dict(
                probe=[i, j],
                distances_to_zero=[k, k + 1],
                common_distance_to_two=d[i][2],
                mean=str(F(net[i][j], total)),
                predicted_free_pair_work=costs,
            )
        )
    return dict(
        all_pair_entries=circuits,
        placements_with_four_probes=anchors,
        two_to_zero_lists=count,
        denominator=total,
        probes=details,
    )


def recover(scores, d):
    # Invert the positive-frequency first-hitting data before reading the work.
    h = list(map(F, scores))
    H = Matrix([[h[d[i][j]] for j in V] for i in V])
    mass = sum(H[0, :])
    assert H * ones(20, 1) == mass * ones(20, 1)
    L = mass * H.inv() - eye(20)
    return L, str(mass)


def enclosure(y):
    scale = 10**9
    lo, hi = int(float(y.a) * scale) - 1, int(float(y.b) * scale) + 2
    assert iv.mpf(lo) / scale < y < iv.mpf(hi) / scale
    return [lo / scale, hi / scale]


def bounds():
    v = [(3 - iv.sqrt(5)) / 6, iv.mpf(1) / 3, iv.mpf(2) / 3, (3 + iv.sqrt(5)) / 6]
    logbound = iv.log(2) / iv.log(v[3] / v[2])
    assert logbound > iv.mpf("2.5741")

    def factors(u):
        def arc(x):
            if u == 0:
                return iv.sqrt(x)
            return iv.atan2(iv.sqrt(u * x), iv.sqrt(1 - u * x)) / iv.sqrt(u)

        a, b, c = map(arc, v[1:])
        return c / a, (b - a) / (c - b)

    # First factor increasing and second decreasing in the curvature parameter.
    nodes = [iv.mpf(0), iv.mpf(3) / 4, iv.mpf(19) / 20, iv.mpf(1)]
    lower = [factors(u)[0] * factors(w)[1] for u, w in zip(nodes, nodes[1:])]
    assert all(r > iv.mpf("2.59") for r in lower)

    def flux(x):
        return (1 - x) / iv.sqrt(x * (1 - x / 2))

    f = list(map(flux, v))
    a, b, c = [x - y for x, y in zip(f, f[1:])]
    assert a / b > iv.mpf("1.65") and b / c < iv.mpf("2.403")
    # Absolute per-edge tolerance retaining the strict exclusion in both tests.
    eps = iv.mpf("0.00068")
    assert (8 / iv.mpf(60) + eps) / (5 / iv.mpf(60) - eps) < a / b
    assert (5 / iv.mpf(60) - eps) / (2 / iv.mpf(60) + eps) > b / c
    assert (5 / iv.mpf(60) + eps) / (2 / iv.mpf(60) - eps) < logbound
    return dict(
        logarithmic=enclosure(logbound),
        positive_arc=[enclosure(x) for x in lower],
        flux_boundary=[enclosure(a / b), enclosure(b / c)],
        per_probe_tolerance="0.00068",
    )


def collect():
    journal, edges, nb, d = contacts()
    score = clock(nb, d)
    archive = archival(journal, d)
    archive["precision"] = precision(
        nb, d, score, [r["start"] for r in archive["runs"]]
    )
    L, mass = recover(score, d)
    direct, poly = algebra(d)
    assert L == direct
    return dict(
        journal_sha256=JOURNAL,
        clock=score,
        discount_row_sum=mass,
        prefix=archive,
        characteristic=poly,
        signed=static(edges, nb, L, d),
        bounds=bounds(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = collect()
    receipt = HERE / "chart.json"
    if receipt.exists():
        assert json.loads(receipt.read_text()) == result
    print(json.dumps(result, indent=2))
