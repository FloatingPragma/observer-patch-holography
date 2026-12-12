"""Identify every passive delay of one charge by single terminal work readings."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
import json
from math import comb, lcm
from pathlib import Path

import networkx as nx
import numpy as np

from ....electric import repair_terms, swap_term
from ...check_readings import check
from ..charge_clock import study as prev
from ..charged_standard.study import Meter, standards, unit

src = prev.src
FILE = Path(__file__).with_name("result.json")
U = 10**12
ORDER = 53
N = 4096
DECAYS = [F(99, 100), F(97, 100), F(121, 125), F(3, 5), F(2, 5)]
TOL = {
    k: 500
    for k in [
        "observed",
        "control",
        "ordinary_score",
        "control_score",
        "held_bills",
        "observed_steady",
    ]
}


def pp(x):
    return np.rint(U * np.asarray(x, float)).astype("int64").tolist()


def prepare(t):
    graph = nx.Graph(t.seams)
    m = Meter(graph)
    resistance, stars, sites = standards(graph, m)
    h, x, y = sites[0]
    tips = sorted(set(graph[h]) - {x} | {y})
    assert (h, x, tips) == (9, 37, [6, 11, 78]) and len(stars) == 53 and len(sites) == 4
    q = sum(unit(i) for i in tips) - 3 * unit(h)
    price = F(int(q @ m.exact @ q), 18 * m.den)
    assert price == (3 + resistance) / 18
    contacts = [
        (h, x),
        *((a, b) for a in tips for b in sorted(graph[a]) if b not in tips + [h, x]),
    ]
    indices = [t.seams.index(tuple(sorted(pair))) for pair in contacts]
    sign = [1 if a < b else -1 for a, b in contacts]
    voltage = m.exact @ q
    bg = [F(int(voltage[a] - voltage[b]), m.den) for a, b in contacts]
    assert [(v.flux, swap_term(v.left, v.right).flux) for v in repair_terms(6, 0)] == [
        (3, -3),
        (0, 3),
    ] * 2
    assert all(v.amplitude**2 == F(1, 4) for v in repair_terms(6, 0))
    assert swap_term(1, 4).flux == -1 and len(contacts) == 7
    return price, contacts, indices, sign, bg


def exact(c, area, indices, sign, bg):
    """Read each actual mixed launch. Only one swap is booked on a copy."""
    corners = np.rint(6 * area).astype(int)
    assert np.array_equal(area, corners / 6)
    L = lcm(*map(int, corners))
    C = c.toarray().astype(int)
    assert np.array_equal(C, c.toarray())
    a = 3 * L
    face = [
        [(int(j), int(C[j, k])) for j in np.flatnonzero(C[:, k])]
        for k in range(len(area))
    ]
    seam = [
        [(int(k), int(C[j, k])) for k in np.flatnonzero(C[j])] for j in range(len(C))
    ]
    # Moved history minus idle. Area-weighted face flux.
    E = [0] * len(C)
    E[indices[0]] = 3
    flux = [0] * len(area)
    s = 1
    raw = []
    for n in range(ORDER + 1):
        bills = []
        for j, e in enumerate(indices):
            v = E[e] * L - sum(b * (L // int(corners[r])) * flux[r] for r, b in seam[e])
            moved = bg[j] + sign[j] * F(v, L * s)
            if j == 0:
                charges = (3, -3)
            else:
                charges = (-1, -1)
            bills.append(
                sum(
                    (d * d + 2 * d * z) / 36
                    for d, z in zip(charges, (bg[j], moved), strict=True)
                )
            )
        raw.append(bills)
        h = [3 * val - sum(b * E[j] for j, b in face[r]) for r, val in enumerate(flux)]
        weights = [2 * (L // int(k)) * w for k, w in zip(corners, h, strict=True)]
        E = [
            a * val + sum(b * weights[r] for r, b in seam[j]) for j, val in enumerate(E)
        ]
        flux = [L * w for w in h]
        s *= a
    return raw


def recover(raw):
    return [
        [1 - 2 * b[0], *[-6 * (v - u) for u, v in zip(raw[0][1:], b[1:], strict=True)]]
        for b in raw
    ]


def annihilator(self_price):
    """Levinson recursion on rational autocorrelations. No input spectrum."""
    r = self_price
    assert r[0] == 1
    a = [F(1)]
    residual = F(1)
    before = residual
    for m in range(1, len(r)):
        before = residual
        assert residual > 0
        k = -sum(x * r[m - j] for j, x in enumerate(a)) / residual
        a.append(F(0))
        a = [x + k * y for x, y in zip(a, reversed(a), strict=True)]
        residual *= 1 - k * k
    assert residual == 0
    assert all(
        sum(x * r[abs(i - j)] for i, x in enumerate(a)) == 0 for j in range(len(a))
    )
    assert sum(a) == 0
    return a, before


def polys(a, r):
    p = [sum(a[j] * r[n - j] for j in range(n + 1)) for n in range(ORDER)]
    assert sum(a[j] * r[ORDER - j] for j in range(ORDER + 1)) == 0
    return p


def value(a, z):
    total = F(0)
    for x in reversed(a):
        total = x + total * z
    return total


def forecast(a, p, z):
    if z == 1:
        return -sum(p) / sum(j * x for j, x in enumerate(a))
    return (1 - z) / (1 + z) * (2 * value(p, z) / value(a, z) - p[0])


def one_crossing(a, p, steady):
    """Descartes rule after the positive substitution z=y/(1+y)."""
    assert p[0] == 0
    b = [sum(a[: j + 1]) for j in range(ORDER)]
    h = [
        4 * r / steady - x - y
        for r, x, y in zip(p + [0], b + [0], [0] + b, strict=True)
    ]
    # A single change from negative to positive gives a unique simple root.
    h = [
        sum(comb(ORDER - k, j - k) * h[k] for k in range(j + 1))
        for j in range(ORDER + 1)
    ]
    count = sum(r < 0 for r in h)
    assert 0 < count < len(h) and min(h[count:]) > 0 and max(h[:count]) < 0
    lo, hi = F(0), F(1)
    for k in range(36):
        z = (lo + hi) / 2
        if forecast(a, p, z) / steady > F(1, 2):
            hi = z
        else:
            lo = z
    return count, round((lo + hi) * U / 2)


def certify_support(a):
    """Locate all non-static roots of the price-derived recurrence."""
    import sympy as sy

    b = [sum(a[: j + 1]) for j in range(ORDER)]
    assert b == list(reversed(b))
    t = sy.Symbol("t")
    p = sy.Poly(
        b[26] + 2 * sum(x * sy.chebyshevt(j, t) for j, x in enumerate(b[27:], 1)), t
    )
    assert p.degree() == 26
    # All roots lie strictly inside the optical band.
    lo, hi = sy.Rational(1, 2), sy.Rational(17, 18)
    assert p.eval(lo) * p.eval(hi) != 0
    assert p.count_roots(lo, hi) == 26
    return 26


def held_bills(a, raw, r, column, grid):
    # Use count 0 to 52 only, rescaling by a common denominator at each step.
    den = 1952280
    q = [x * den**j for j, x in enumerate(a)]
    t = [r[j][column] * den**j for j in range(ORDER)]
    assert all(x.denominator == 1 for x in q + t)
    q, t = [int(y) for y in q], [int(y) for y in t]
    while len(t) <= max(grid):
        t.append(-sum(u * t[-i] for i, u in enumerate(q[1:], 1)))
    out = []
    for j in grid:
        value = F(t[j], den**j)
        bill = (1 - value) / 2 if column == 0 else raw[0][column] - value / 6
        out.append(round(bill * U))
    return out


def acquire(f, idx, orientation, bg, g):
    """Independent oscillator replay after the appointment forecasts."""
    v = (f.u[idx] * np.array(orientation)[:, None]) / np.sqrt(f.k)
    weights = v[0] * v
    base = np.eye(len(idx))[0] - weights.sum(axis=1)
    angles = -np.angle(f.phase)
    ages = np.arange(N + 1)
    truth = base[:, None] + weights @ np.cos(np.outer(angles, ages))
    # Add a charged pole while keeping instantaneous, one-count and DC bills.
    share = 0.01
    shift = np.arccos((np.cos(angles) - share * np.cos(g)) / (1 - share))
    assert min(shift) > 0.36 and max(shift) < 1.05
    extra = (1 - share) * np.cos(np.outer(shift, ages)) + share * np.cos(g * ages)
    changed = base[:, None] + weights @ extra
    assert np.max(abs(truth[:, :2] - changed[:, :2])) < 1e-13

    def bill(K):
        b = np.array(bg, float)[:, None]
        write0 = -np.ones_like(b)
        write0[0] = 3
        write1 = write0.copy()
        write1[0] = -3
        stay = (write0**2 + 2 * write0 * b) / 18
        moved = (write1**2 + 2 * write1 * (b + 3 * K)) / 18
        both = (stay + moved) / 2
        response = -6 * (both - both[:, :1])
        response[0] = 1 - 2 * both[0]
        assert np.max(abs(response - K)) < 1e-14
        return both, response

    regular, control = bill(truth), bill(changed)
    return base, regular, control


def score(K):
    # Even kernels use only nonnegative real lags of the self response.
    n = 128
    M = 500
    low = np.array([comb(n, i) / 2**n for i in range(n + 1)])
    tri = np.convolve(np.ones(M) / M, np.ones(M) / M)
    lhs = np.zeros(4 * n + 1)
    lhs[::4] = low
    kernel = np.convolve(lhs, -tri)
    kernel[M - 1 : M + len(lhs) - 1] += lhs
    assert abs(kernel.sum()) < 1e-12 and abs(kernel).sum() < 2
    half = len(kernel) // 2
    return float(kernel @ K[abs(np.arange(-half, half + 1))])


def prediction(a, p, r):
    steady = forecast(a, p, 1)
    gains = [forecast(a, p, z) / steady for z in DECAYS]
    asc, root = one_crossing(a, p, steady) if r else (0, 0)
    return dict(
        static=str(steady),
        predicted=[round(x * U) for x in gains],
        sign_change=asc,
        half_continue=root,
    )


def run(mounted=False):
    prior = json.loads(prev.FILE.read_bytes())
    t, c, area, _, _, sha = src.chart(1, mounted)
    assert sha == prior["archive_sha256"] and prior["manifest_sha256"] == src.PINS[0]
    assert prior["prior_sha256"] == src.digest(prev.prev.FILE)
    price, contacts, idx, s, bg = prepare(t)
    assert str(price) == prior["floor"]
    raw = exact(c, area, idx, s, bg)
    r = recover(raw)
    a, resid = annihilator([row[0] for row in r])
    nlines = certify_support(a)
    assert max(map(abs, a)) > 9 * 10**12
    grid = [54, 100, 300]
    rows = []
    for j, link in enumerate(contacts):
        p = polys(a, [u[j] for u in r])
        rows.append(
            dict(
                contact=list(link),
                forecast_bills=held_bills(a, raw, r, j, grid),
                **prediction(a, p, j)
            )
        )
    # One prompt mean on a fresh copy. No address or coin report.
    prompt_field = sum(F(t.amplitude**2) * (bg[0] + t.flux) for t in repair_terms(6, 0))
    prompt = prompt_field / 3
    gap = prompt - (1 - F(rows[0]["static"])) / 2
    slope = gap / 6
    assert gap == F(prior["cases"][0]["stationary"][1]) - price
    assert abs(
        -F(rows[5]["static"]) / 3 - F(prior["cross"]["price"], prior["unit"])
    ) < F(1, U)
    f = prev.Field(c.toarray(), area, t.seams, 1)
    dc, regular, control = acquire(f, idx, s, bg, float(slope))
    assert np.max(abs(regular[0][:, : ORDER + 1].T - np.asarray(raw, float))) < 1e-13
    observed_steady = (
        sum(comb(80, i) * regular[1][0, 4 * i] for i in range(81)) / 2.0**80
    )
    assert abs(dc[0] - observed_steady) < 3.5e-9
    window = []
    for z in map(float, DECAYS):
        w = 2 * (1 - z) / (1 + z) * z ** np.arange(N + 1)
        w[0] /= 2
        assert abs(1 - w.sum()) < 1e-14
        window.append(w)
    window = np.array(window)
    for k, row in enumerate(rows):
        static = float(F(row["static"]))
        assert abs(static - dc[k]) < 1e-13
        true, planted = [window @ bank[1][k] / static for bank in (regular, control)]
        assert max(abs(true - np.array(row["predicted"]) / U)) < 1e-10
        row["observed"] = pp(true)
        row["control"] = pp(planted)
        row["held_bills"] = pp(regular[0][k, grid])
        assert max(abs(np.array(row["held_bills"]) - row["forecast_bills"])) <= 2
    live = [score(bank[1][0]) for bank in (regular, control)]
    assert abs(live[0]) < 1e-13 and live[1] > 0.002
    # K(x)≥0.35 on .006–.04, suppressing all ν with cos ν in (1/2,17/18).
    assert (1 - F(8, 100) ** 2 / 2) ** 128 * (
        1 - 1 / (500 * (F(3, 1000) - F(3, 1000) ** 3 / 6)) ** 2
    ) > F(35, 100)
    assert F(127, 162) ** 128 < F(4, 10**14)
    # Error per source mean 1e-8 plus stored rounding. Norm cost at most four.
    assert (F(4, 10**14) + 4 * (F(1, 10**8) + F(1, 2 * U))) / F(35, 100) < F(115, 10**9)
    return dict(
        release=prior["release"],
        seed=prior["seed"],
        level=1,
        archive_sha256=sha,
        manifest_sha256=src.PINS[0],
        prior_sha256=src.digest(prev.FILE),
        unit=U,
        floor=str(price),
        prompt_field=str(prompt_field),
        prompt=str(prompt),
        observed_steady=pp(observed_steady),
        gap=str(gap),
        slope=pp(slope),
        initial_bills=[[round(x * U) for x in y] for y in raw],
        exact_sha256=digest(raw),
        annihilator_sha256=digest(a),
        degree=ORDER,
        lines=nlines,
        last_residual_times_1e50=round(resid * 10**50),
        horizon=N,
        decays=[str(z) for z in DECAYS],
        ages=grid,
        band=[pp(0.006), pp(0.04)],
        cost_error=10**4,
        weight_limit=115000,
        ordinary_score=pp(live[0]),
        control_score=pp(live[1]),
        rows=rows,
    )


def digest(arr):
    return sha256(
        json.dumps(arr, default=str, separators=(",", ":")).encode("ascii")
    ).hexdigest()


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--mounted", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    record = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(record, indent=2) + "\n")
    check(record, json.loads(FILE.read_bytes()), TOL)
    print(record["ordinary_score"], record["control_score"])
    for r in record["rows"]:
        print(
            r["contact"],
            r["half_continue"],
            np.array(r["observed"]) / U,
            np.array(r["control"]) / U,
        )
