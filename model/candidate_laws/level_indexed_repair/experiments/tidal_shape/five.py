"""Infer a traceless tide from two derivatives of fourteen squared ranges."""

from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
I = [[Q(i == j) for j in range(3)] for i in range(3)]


def tr(a):
    return list(map(list, zip(*a, strict=True)))


def mul(a, b):
    return [[sum(x * y for x, y in zip(u, v, strict=True)) for v in tr(b)] for u in a]


def lin(*pairs):
    return [
        [sum(k * a[i][j] for k, a in pairs) for j in range(len(pairs[0][1][0]))]
        for i in range(len(pairs[0][1]))
    ]


def solve(a, b):
    rows = [[Q(x) for x in u + v] for u, v in zip(a, b, strict=True)]
    n = len(a[0])
    for j in range(n):
        p = next((i for i in range(j, len(a)) if rows[i][j]), None)
        if p is None:
            raise ValueError("Rank loss")
        rows[p], rows[j] = rows[j], rows[p]
        rows[j] = [x / rows[j][j] for x in rows[j]]
        for i in range(len(a)):
            if i != j:
                rows[i] = [x - rows[i][j] * y for x, y in zip(rows[i], rows[j])]
    if any(any(row) for row in rows[n:]):
        raise ValueError("Incompatible probe accelerations")
    return [row[n:] for row in rows[:n]]


def tf(a):
    return lin((1, a), (-Q(sum(a[i][i] for i in range(3)), 3), I))


def measurements(points):
    # At one phase, the three rows of inputs give positions, first
    # derivatives and second derivatives, each as five columns.
    d = {}
    for i, j in combinations(range(6), 2):
        p, v, a = [[row[j - 1] - (row[i - 1] if i else 0) for row in m] for m in points]
        dot = lambda x, y: sum(k * l for k, l in zip(x, y))
        d[i, j] = [dot(p, p), 2 * dot(p, v), 2 * (dot(v, v) + dot(p, a))]
    return d


def grams(d, order=2):
    def r(i, j, k):
        return d[min(i, j), max(i, j)][k] if i != j else 0

    def block(k, cols):
        return [
            [Q(r(0, i, k) + r(0, j, k) - r(i, j, k), 2) for j in cols]
            for i in (1, 2, 3)
        ]

    return [(block(k, (1, 2, 3)), block(k, (4, 5))) for k in range(order + 1)]


def positive(g):
    a, b, c = g
    volume = sum(
        a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - c[(i + 1) % 3] * b[(i + 2) % 3])
        for i in range(3)
    )
    if min(a[0], a[0] * b[1] - a[1] ** 2, volume) <= 0:
        raise ValueError("No spatial basis")


def fit(d):
    """Use 14 squared ranges through order two and forecast the fifteenth."""
    (g, h), (dg, dh), (ddg, ddh) = grams(d)
    positive(g)
    c = solve(g, h)
    v = solve(g, lin((1, dh), (-1, mul(dg, c))))
    acc = solve(g, lin((1, ddh), (-1, mul(ddg, c)), (-2, mul(dg, v))))
    # Each extra tip must lie in the same three-space, through order two.
    inner = [
        mul(tr(h), c),
        lin((1, mul(tr(dh), c)), (1, mul(tr(h), v))),
        lin((1, mul(tr(ddh), c)), (2, mul(tr(dh), v)), (1, mul(tr(h), acc))),
    ]
    if any(d[0, i + 4][k] != z[i][i] for k, z in enumerate(inner) for i in range(2)):
        raise ValueError("Extra height")
    forecast = [z[0][0] + z[1][1] - 2 * z[0][1] for z in inner]
    # Fit the scalar alpha and three entries of the skew matrix gW.
    basis = [g] + [
        [
            [int(i == u and j == w) - int(i == w and j == u) for j in range(3)]
            for i in range(3)
        ]
        for u, w in combinations(range(3), 2)
    ]
    flatten = lambda a: [[x] for row in a for x in row]
    rhs = lin((-Q(1, 2), mul(g, acc)), (-Q(1, 2), mul(dg, v)))
    a = tr([[x[0] for x in flatten(mul(b, v))] for b in basis])
    params = solve(a, flatten(rhs))
    alpha = params[0][0]
    skew = lin(*[(k[0], b) for k, b in zip(params[1:], basis[1:])])
    u = solve(g, lin((Q(1, 2), dg), (1, skew)))
    tide = solve(g, lin((Q(1, 2), ddg), (-1, mul(tr(u), mul(g, u))), (alpha, dg)))
    return tide, alpha, solve(g, skew), forecast


def recover(d):
    tide, alpha, spin, forecast = fit(d)
    return tf(tide), alpha, spin, forecast


def example(p, dp, k, omega, chirp, gain, drift, second):
    # Proper-velocity data p' = dp. chirp = d(log omega)/d phase.
    # drift = d(log gain)/d phase. second = gain''/gain.
    d = lin((1 / omega, dp))
    dd = lin((1 / omega**2, mul(k, p)), (-chirp, d))
    raw = [
        lin((gain, p)),
        lin((gain, d), (gain * drift, p)),
        lin((gain, dd), (2 * gain * drift, d), (gain * second, p)),
    ]
    a = [row[:3] for row in p]
    expected = tf(solve(a, mul(lin((1 / omega**2, k)), a)))
    m = [row[:3] for row in d]
    velocity = tr(solve(tr(a), tr(m)))
    spin = lin((Q(1, 2), velocity), (-Q(1, 2), tr(velocity)))
    data = measurements(raw)
    reserved = data.pop((4, 5))
    tide, alpha, found, forecast = recover(data)
    assert forecast == reserved
    assert alpha == chirp / 2 - drift
    assert tide == expected and found == solve(a, mul(spin, a))
    return data


def reject(d, reason):
    try:
        recover(d)
    except ValueError as err:
        assert str(err) == reason
    else:
        raise AssertionError("Missed " + reason)


def controls():
    p = [[2, 1, -1, 3, 1], [0, 3, 2, 4, -1], [0, 0, 1, 2, 5]]
    dp = [[1, -2, 4, 2, 1], [3, 2, 0, 5, -3], [1, 0, 2, 1, 0]]
    for a, b, c, f, g in product((Q(-1), Q(2)), repeat=5):
        k = [[a, 2, b], [2, c, -1], [b, -1, 4]]
        data = example(p, dp, k, abs(a), f, abs(b), g, c)
    for n in range(3):
        # Leave G and H unchanged, but violate a necessary tip norm.
        for i in range(4):
            data[i, 4][n] += 1
        reject(data, "Extra height")
        for i in range(4):
            data[i, 4][n] -= 1
    data[0, 1][0] = -1
    reject(data, "No spatial basis")
    # Move one extra probe under an independent acceleration. All spatial
    # checks pass, but the five probes cannot share a single free response.
    zero = [[0] * 5 for _ in range(3)]
    bad = [row[:] for row in zero]
    bad[0][3] = 1
    reject(measurements([p, dp, bad]), "Incompatible probe accelerations")
    # Two collinear transverse velocities leave a spin around z undetected.
    p = [[1, 0, 0, 1, 2], [0, 1, 0, 1, 1], [0, 0, 1, 0, 0]]
    v = [[0, -1, 0, -1, -1], [1, 0, 0, 1, 2], [0, 0, 0, 1, 2]]
    z = [[0] * 5 for _ in range(3)]
    aligned = z[:2] + [v[2]]
    same = measurements([p, v, z])
    assert same == measurements([p, aligned, p[:2] + [z[2]]])
    reject(same, "Rank loss")
    # Identical measurements with a scalar tide and changing phase rate.
    for t in (Q(0), Q(3, 5), Q(4, 5)):
        gain = Q(1) if not t else Q(4, 5) if t == Q(3, 5) else Q(3, 5)
        omega = 1 - t * t
        assert gain**2 == omega
        a = [[1, 0, 0, t, 0], [0, 1, 0, 0, t], [0, 0, 1, 0, 0]]
        da = [[0, 0, 0, 1, 0], [0, 0, 0, 0, 1], [0] * 5]
        flat = example(a, da, [[0] * 3 for _ in range(3)], Q(1), Q(0), Q(1), Q(0), Q(0))
        curved = example(
            lin((1 / gain, a)),
            lin((gain, da), (t / gain, a)),
            I,
            omega,
            -2 * t / omega,
            gain,
            -t / omega,
            -1 / omega**2,
        )
        assert flat == curved


def survey():
    old = run_path(str(HERE / "oblique.py"))
    s, j = old["S"], old["J"]
    roster = s["read"](j["HERE"].parent / "held.json.gz")
    for name, row in s["read"](j["HERE"] / "books.json.gz").items():
        inside = {
            i: {str(h): row["sales"][str(i)]["books"][str(h)] for h in j["IN"]}
            for i in j["OUT"]
        }
        pred = j["forecast"](inside, roster["cases"][name]["blank"], roster["roster"])
        actual = j["actual"](row, roster["roster"])
        names = (18, 7, 35, 20, 2, 9)
        for chart in (pred, actual):
            vals = {}
            for i, k in combinations(range(6), 2):
                u, v = names[i], names[k]
                vals[i, k] = [chart.get((u, v), chart.get((v, u))), 0, 0]
            (g, h), *_ = grams(vals)
            positive(g)
            c = solve(g, h)
            # The fifth and sixth points give a direct out-of-basis check.
            inner = mul(tr(h), c)
            residual = [vals[0, i + 4][0] - inner[i][i] for i in (0, 1)]
            if chart is pred:
                assert residual == [0, 0] and c == [[-3, -1], [-3, -1], [-1, 0]]
                assert (
                    vals[4, 5][0] == sum(inner[i][i] for i in (0, 1)) - 2 * inner[0][1]
                )
            else:
                cross = (vals[0, 4][0] + vals[0, 5][0] - vals[4, 5][0]) / 2 - inner[0][
                    1
                ]
                assert residual[0] > 10012 and residual[1] > 5431
                assert residual[0] * residual[1] > cross**2
                reject(vals, "Extra height")
                print(
                    name,
                    "extra squared heights in counts",
                    *[round(float(x), 3) for x in residual],
                )


def check():
    controls()
    survey()
    print(
        "32 oblique controls, rank, height, acceleration, scalar tide and three surveys pass."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
