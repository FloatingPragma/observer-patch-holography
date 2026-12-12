"""Which changes of stationary strength can external charged swaps distinguish?"""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

import networkx as nx
import numpy as np
from sympy import ZZ
from sympy.polys.matrices import DomainMatrix

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...row_04.equal_visit import acquire
from ...row_13.released_field.complete_sphere import Meter
from ..price_spectrum.coverage import rank_mod, PRIME

HERE = Path(__file__).parent
UNIT = 10**12
HUBS = (1, 10, 66)
TIPS = (12, 19, 45)
OPEN = (9, 37, 78)


def chart(mounted=False):
    a, c, _, d, contacts, digest = acquire.chart(1, mounted)
    assert CHARGE_THIRDS == (0, 1, 1, 1, 0, -3, -3)
    assert tuple(contacts) == ((1, 3), (10, 11), (25, 66))
    for i in range(7):
        for j in range(7):
            for out in (*repair_terms(i, j), swap_term(i, j)):
                assert sorted([CHARGE_THIRDS[i], CHARGE_THIRDS[j]]) == sorted(
                    [CHARGE_THIRDS[out.left], CHARGE_THIRDS[out.right]]
                )
    assert swap_term(1, 4).flux == -1
    g = nx.Graph(a.seams)
    D = d.toarray().astype(int)
    assert np.all(D @ c.toarray() == 0)
    assert max(dict(g.degree()).values()) == 3 and list(a.owners) == list(range(80))
    return g, D @ D.T, digest


def standards(g, m):
    r = m.exact.diagonal()
    H = r[:, None] + r[None, :] - 2 * m.exact
    least, u, v = min((F(H[i, j], m.den), i, j) for i, j in combinations(range(80), 2))
    assert 0 < least < F(2, 3) and (u, v) == OPEN[1:]
    centers = sorted(h for h in g if g.degree(h) == 3)
    winners = []
    for h in centers:
        for x, y in ((u, v), (v, u)):
            if x in g[h] and y not in g[h] and y != h:
                winners.append([h, x, y])
    assert list(OPEN) in winners
    assert sum(H[i, j] == least * m.den for i, j in combinations(range(80), 2)) == 1
    return least, centers, winners


def unit(i):
    a = np.zeros(80, dtype=int)
    a[i] = 1
    return a


def source(h, L):
    if h == -1:
        j, x, y = OPEN
        return unit(y) - unit(x) - L[j]
    return -L[h]


def cases(g, L):
    # First two comparisons use intact standards, third displaces one tip.
    for i, j in [(1, 10), (1, 66), (9, -1)]:
        excluded = (
            set(TIPS)
            | set(np.flatnonzero(source(i, L)))
            | set(np.flatnonzero(source(j, L)))
        )
        for a, b in sorted(tuple(sorted(e)) for e in g.edges):
            if not {a, b} & excluded:
                yield (i, j, a, b)


def acquire_prices(L, m, lines, half):
    # Native, inserted pole and local self-price respectively.
    matrix = half.denominator * L.astype(object) + half.numerator * np.eye(
        80, dtype=object
    )
    N, z = DomainMatrix.from_list(matrix.tolist(), ZZ).inv_den()
    # Fraction requires a Rational denominator even when ZZ uses FLINT integers.
    z = int(z)
    N = np.array(N.to_list(), dtype=object) * half.denominator
    assert np.array_equal(matrix @ N, np.eye(80, dtype=object) * (z * half.denominator))

    def bill(q, a, b):
        assert (q[a], q[b]) == (1, 0) and set(q) == {-3, 0, 1}
        after = q + unit(b) - unit(a)
        n = m.exact @ q
        price = F(m.den - 2 * int(n[a] - n[b]), 18 * m.den)
        # Control acts only on the stationary work. The terminal pulse,
        # including its circulating remainder, is the same in all arms.
        extra = F(int(after @ N @ after - q @ N @ q), 18 * z)
        contact = F(int(after @ after - q @ q), 72)
        assert contact == 0
        return price, price + extra

    def full(h):
        q = source(h, L)
        base = F(int(q @ m.exact @ q), 18 * m.den)
        return (base, base + F(int(q @ N @ q), 18 * z), base + F(int(q @ q), 72))

    energies = {str(h): list(map(str, full(h))) for h in (*HUBS, 9, -1)}
    assert all(F(x[0]) == F(1, 6) for k, x in energies.items() if k != "-1")
    assert F(energies["-1"][0]) == (3 + half) / 18
    readings = []
    for i, j, a, b in lines:
        visitor = unit(a) - 3 * unit(12) + unit(19) + unit(45)
        x, y = (bill(visitor + source(h, L), a, b) for h in [i, j])
        if j != -1:
            assert x[0] == y[0]
        elif (a, b) == (77, 79):
            assert x[0] - y[0] < -F(12, 1000)
        readings.append([round(t * UNIT) for t in (*x, *y)])
    return energies, readings


def exact_span(L, lines, picked):
    # k=2,...,78 for a polynomial of degree at most 78 in L.
    # Its constant and linear terms annihilate every exterior contrast.
    rows = np.zeros((len(lines), 77), dtype=np.int64)
    for hub in HUBS[1:]:
        indices = [i for i, t in enumerate(lines) if t[1] == hub]
        x, y = np.array(lines)[indices, 2:].T
        q = L[hub] - L[1]
        assert not np.any(q[x] - q[y])
        for k in range(77):
            q = L @ q % PRIME
            rows[indices, k] = (q[x] - q[y]) % PRIME
    assert rank_mod(rows[picked]) == 77
    # Cyclicity at a single hub proves distinct owner frequencies.
    v = unit(1)
    bank = []
    for _ in range(80):
        bank.append(v)
        v = L @ v % PRIME
    assert rank_mod(bank) == 80


def decode(L, lines, energy, readings, half):
    k, V = np.linalg.eigh(L)
    k, V = k[1:], V[:, 1:]
    assert np.min(np.diff(k)) > 0.008 and k[0] > 0
    base = source(1, L)
    operator = []
    for i, j, a, b in lines:
        delta = source(i, L) - source(j, L)
        operator.append(-(V[a] - V[b]) * (delta @ V) / (9 * k))
    A = np.array(operator)
    intact = np.array([t[1] != -1 for t in lines])
    held = np.flatnonzero(~intact)
    assert np.all(intact[: sum(intact)])
    assert np.max(abs(A @ k)) < 1e-12
    assert np.max(abs(A[intact].sum(axis=1))) < 1e-12
    # Select by geometry alone. Use one moved-tip bill to set the overall scale.
    # Frozen from pivoted QR on the transposed circuit response.
    # Keep this minor even when BLAS resolves a tied pivot differently.
    pivots = np.array(
        [
            0,
            1,
            2,
            8,
            11,
            15,
            17,
            18,
            22,
            23,
            24,
            25,
            27,
            28,
            30,
            33,
            34,
            42,
            43,
            45,
            46,
            47,
            50,
            51,
            52,
            54,
            59,
            62,
            65,
            66,
            69,
            73,
            76,
            77,
            78,
            82,
            84,
            86,
            87,
            88,
            91,
            96,
            97,
            100,
            102,
            104,
            105,
            106,
            110,
            112,
            113,
            114,
            115,
            117,
            118,
            120,
            121,
            122,
            124,
            126,
            132,
            134,
            136,
            142,
            146,
            148,
            150,
            153,
            154,
            156,
            160,
            163,
            164,
            165,
            167,
            169,
            170,
        ]
    )
    exact_span(L, lines, pivots)
    bright = held[np.argmax(abs(A[held].sum(axis=1)))]
    assert lines[bright] == (9, -1, 77, 79)
    selected = np.append(pivots, bright)
    ref = (base @ V) ** 2 / (18 * k)
    system = np.vstack([A[selected], ref])
    inverse = np.linalg.inv(system)
    maxerr = (
        np.max(np.sum(abs(inverse[:, :-1]), axis=1) * 2 + abs(inverse[:, -1])) * 1e-9
    )
    assert maxerr < 0.0001
    reports = np.array(readings, dtype=float) / UNIT
    prices = reports[:, :2] - reports[:, 2:]
    prices = np.column_stack([prices, prices[:, 0]])
    standard = np.array([float(F(x)) for x in energy["1"]])
    gains = inverse @ np.vstack([prices[selected], standard])
    expected = np.column_stack([np.ones(79), 1 + k / (k + float(half)), 1 + k / 4])
    assert np.max(abs(gains - expected)) < 1e-7
    residual = np.max(abs(A @ gains - prices))
    assert residual < 1e-9
    changed = np.argmax(abs(prices[: sum(intact), 1]))
    # Integer witness shot and pole response on held comparisons.
    others = np.setdiff1d(np.arange(len(lines)), selected)
    check = others[np.argmax(abs(prices[others, 1]))]
    return dict(
        selected=sorted(map(int, selected)),
        lines=len(k),
        held=len(others),
        examples=dict(standard=int(changed), displaced=int(bright), holdout=int(check)),
        rank=[77, 78, 79],
        modulus=PRIME,
        field_modes=len(k),
        gain_uncertainty_upper=float(np.ceil(maxerr * 1e8) / 1e8),
        fit_error_below=1e-7,
        holdout_error_below=1e-9,
        columns=["scale", "law", "inserted_pole", "contact"],
        spectrum=np.column_stack([k, gains]).round(9).tolist(),
    )


def compute(mounted=False):
    g, L, digest = chart(mounted)
    m = Meter(g)
    half, centers, winners = standards(g, m)
    lines = list(cases(g, L))
    energies, readings = acquire_prices(L, m, lines, half)
    result = decode(L, lines, energies, readings, half)
    return dict(
        release=acquire.native.RELEASE,
        level=1,
        seed=2026120113,
        manifest_sha256=acquire.PINS[0],
        archive_sha256=digest,
        unit=UNIT,
        first_centers=centers,
        next_placements=winners,
        resistance=str(half),
        standard_prices=energies,
        counts=[sum(t[1] == h for t in lines) for h in [10, 66, -1]],
        columns=[
            "first",
            "second",
            "a",
            "b",
            "native_1",
            "pole_1",
            "native_2",
            "pole_2",
        ],
        reports=[list(k) + v for k, v in zip(lines, readings, strict=True)],
        analysis=result,
    )


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--mounted", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    r = compute(args.mounted)
    path = HERE / "result.json"
    if args.write:
        path.write_text(json.dumps(r, separators=(",", ":")) + "\n")
    assert json.loads(path.read_text()) == r
    print("Verified both charge floors, static response ranks and held bills.")
