"""Two nested families of colour measurements on one continuing release.

A rational polynomial in the actual sweep prepares a steady reference.
All certificates use integers. Sampling polynomial coefficients was a
search for a witness, not a prescription for the preparation dynamics.
"""

from functools import lru_cache
from itertools import combinations, permutations, product
from math import lcm, log
from pathlib import Path
import json

import numpy as np
import sympy as sp

from . import seven_registration as reg

OUT = Path(__file__).with_suffix(".json")
LABELS = "ABCDEFGHI"
VISITS = ("DG", "GH", "GI", "BC", "CD", "BF", "DE", "AB")
REGIONS = ("GHI", "BFA")
EYE = np.eye(42, dtype=int)
N = 24
DEN = 2 * 16**N
# Constant, then cos(k phase), sin(k phase) for k=1,...,24.
# Solve the nine marked coordinates exactly. The others are in 64ths.
SEED = (
    0,
    -18,
    0,
    14,
    7,
    90,
    0,
    -38,
    45,
    -10,
    56,
    -62,
    6,
    -47,
    0,
    93,
    -27,
    -156,
    0,
    51,
    0,
    17,
    0,
    0,
    -69,
    -47,
    42,
    0,
    19,
    89,
    -28,
    -49,
    34,
    -2,
    9,
    -41,
    0,
    0,
    56,
    123,
    0,
    -203,
    -19,
    7,
    0,
    0,
    -114,
    0,
    -5,
)
PIVOTS = (0, 18, 2, 14, 36, 20, 37, 23, 44)


def partitions(rest):
    if not rest:
        yield ()
        return
    for pair in combinations(rest[1:], 2):
        for tail in partitions([i for i in rest[1:] if i not in pair]):
            yield (rest[0], *pair, *tail)


@lru_cache(None)
def basis():
    """Standard three-column tableaux, with lexicographic leading words."""
    tableau = [
        p for p in partitions(list(range(9))) if all(p[i] < p[i + 3] for i in range(6))
    ]
    assert len(tableau) == 42
    terms = np.array(list(product(range(6), repeat=3)))
    colours = np.array(list(permutations(range(3))))[terms].reshape(-1, 9)
    signs = np.prod(np.array([1, -1, -1, 1, 1, -1])[terms], axis=1)
    power = 3 ** np.arange(8, -1, -1)
    matrix = np.zeros((3**9, 42), dtype=int)
    leads = []
    for j, p in enumerate(tableau):
        codes = colours @ power[list(p)]
        matrix[codes, j] = signs
        leads.append(min(codes))
    codes = np.flatnonzero(np.count_nonzero(matrix, axis=1))
    assert len(codes) == 1680
    words = codes[:, None] // power % 3
    leading = matrix[leads, :]
    inverse = np.rint(np.linalg.inv(leading)).astype(int)
    assert np.array_equal(inverse @ leading, EYE)
    return matrix[codes], words, np.searchsorted(codes, leads), inverse


@lru_cache(None)
def swap(edge):
    """Matrix of a transposition in the nonorthogonal basis."""
    w, words, pivots, inverse = basis()
    i, j = map(LABELS.index, edge)
    power = 3 ** np.arange(8, -1, -1)
    codes = words @ power
    rows = np.searchsorted(
        codes, codes + (words[:, j] - words[:, i]) * (power[i] - power[j])
    )
    out = inverse @ w[rows[pivots]]
    assert np.array_equal(w @ out, w[rows])
    out.flags.writeable = False
    return out


def sweep():
    """Return A,B with F=(A+iB)/16 in the determinant basis."""
    real, imag = EYE, 0 * EYE
    for edge in VISITS:
        s = swap(edge)
        real, imag = real - s @ imag, imag + s @ real
    return real, imag


def multiply(x, y):
    a, b = x
    c, d = y
    return a @ c - b @ d, a @ d + b @ c


def powers():
    """Unscaled ordinary and reversed products. Common final denominator DEN."""
    f = tuple(x.astype(object) for x in sweep())
    unit = EYE.astype(object)
    rev = (unit, 0 * unit)
    for e in reversed(VISITS):
        s = swap(e)
        rev = rev[0] + s @ rev[1], rev[1] - s @ rev[0]
    rr, ri = multiply(f, rev)
    assert np.array_equal(rr, 256 * unit) and not np.any(ri)
    real = [DEN * unit]
    imag = [0 * unit]
    y = z = (unit, 0 * unit)
    for k in range(1, N + 1):
        y, z = multiply(f, y), multiply(rev, z)
        d = 16 ** (N - k)
        real.extend([d * (y[0] + z[0]), d * (y[1] - z[1])])
        imag.extend([d * (y[1] + z[1]), d * (z[0] - y[0])])
    return np.stack(real), np.stack(imag)


def traces(table, op):
    return (table.reshape((len(table), -1)) @ op.T.reshape(-1)).tolist()


def conditions(real, imag):
    """Trace, and the five independent real tests before stationarity per triple."""
    lhs = [traces(real, EYE)]
    rhs = [42]
    for x, y, z in REGIONS:
        xy, yz, zx = swap(x + y), swap(y + z), swap(z + x)
        for op in (xy, yz, zx, xy @ yz):
            lhs.append(traces(real, op))
        lhs.append(traces(imag, xy @ yz))
        rhs.extend([14, 14, 14, sp.Rational(14, 3), 0])
    return sp.Matrix(lhs), DEN * sp.Matrix(rhs)


def coefficients(real, imag):
    lhs, rhs = conditions(real, imag)
    v = sp.Matrix(SEED) / 64
    system = lhs[:, list(PIVOTS)]
    # The trace plus four tests on each end are independent.
    pick = [0, 2, 7, 6, 9, 4, 1, 8, 3]
    ans = system[pick, :].inv() @ (rhs - lhs * v)[pick, :]
    for i, a in zip(PIVOTS, ans, strict=True):
        v[i] = a
    assert lhs * v == rhs
    den = lcm(*(int(x.q) for x in v))
    return np.array([int(x * den) for x in v], dtype=object), den


def positive(a, b):
    """Use floating point to propose an integer congruence, then verify exactly."""
    w = basis()[0]
    g = w.T @ w
    m = np.block([[g @ a, -g @ b], [g @ b, g @ a]])
    assert np.array_equal(m, m.T)
    scale = int(m[0, 0])
    proposal = np.linalg.inv(np.linalg.cholesky(np.asarray(m / scale, dtype=float)))
    v = np.rint(proposal * 2**25).astype(np.int64).astype(object)
    j = v @ m @ v.T
    assert min(2 * np.diag(j) - np.abs(j).sum(axis=1)) > 0


@lru_cache(None)
def preparation():
    """Unnormalized f(F), traceless Y and common integer denominator."""
    real, imag = powers()
    v, den = coefficients(real, imag)
    a, b = (np.tensordot(v, t, axes=1) for t in (real, imag))
    divisor = den * DEN
    unit = EYE.astype(object)
    assert a.trace() == 42 * divisor and b.trace() == 0
    positive(6 * a - divisor * unit, 6 * b)
    # Y=Re F−(73/672)I, as in the text.
    assert real[1].trace() * 16 == 73 * DEN
    factor = lcm(divisor, 672)
    y = (
        real[1] * (factor // DEN) - 73 * (factor // 672) * unit,
        imag[1] * (factor // DEN),
    )
    assert y[0].trace() == y[1].trace() == 0
    return (a * (factor // divisor), b * (factor // divisor)), y, factor


def read(pair, op):
    return tuple(int(np.sum(x * op.T)) for x in pair)


def witness():
    """Propagate the two operators in the actual five layers with integer updates."""
    base, y, factor = preparation()
    sources = (base, y)
    den = 42 * factor
    columns = {name: [] for name in REGIONS}
    rates = []
    pairs = ["".join(e) for e in combinations(LABELS, 2)]
    for count, layer in enumerate(
        ((), ("DG",), ("GH",), ("GI", "BC"), ("CD", "BF"), ("DE", "AB"))
    ):
        for e in layer:
            s = swap(e)
            # (I+iS) X (I−iS)/2. Compute only once on any prepared copy.
            new = []
            for a, b in sources:
                new.append(
                    (a + s @ a @ s + b @ s - s @ b, b + s @ b @ s + s @ a - a @ s)
                )
            sources = tuple(new)
            den *= 2
        for e in pairs:
            assert read(sources[1], swap(e)) == (0, 0)
        for name in REGIONS:
            i, j, k = name
            ops = [swap(e) for e in (i + j, j + k, k + i)]
            for op in ops:
                assert read(sources[0], op) == (den // 3, 0)
            cycle = ops[0] @ ops[1]
            assert read(sources[0], cycle) == (den // 9, 0) and den % 9 == 0
            c, imag = read(sources[1], cycle)
            assert imag == 0
            columns[name].append(sp.Rational(c, den))
        if count == 0:
            for edge in VISITS:
                value, _ = read(base, swap(edge))
                rates.append(
                    [edge, round(float(sp.Rational(den - value, 2 * den)), 10)]
                )
    for after, before in zip(sources, (base, y), strict=True):
        for x, z in zip(after, before, strict=True):
            assert np.array_equal(x, 256 * z)
    assert all(len(set(xs)) == 1 for xs in columns.values())
    return {name: xs[0] for name, xs in columns.items()}, rates


def readings(c):
    # The slopes are with respect to t in (f(F)+tY)/42.
    h = log(32 / 5)
    data = []
    for t in (sp.Rational(-1, 8), sp.S.Zero, sp.Rational(1, 8)):
        p = sp.Rational(1, 27) + c * t / 3
        q = p + sp.Rational(1, 3)
        r = 1 - p - q
        data.append(
            dict(
                drive=str(t),
                all_same=str(3 * q / 10),
                price_change_probability=str(3 * r / 4),
                sector_weights=[str(x) for x in (p, r, q)],
                edge_change_nats=round(-float(t * c) * h / 3, 12),
            )
        )
    return dict(
        cycle_slope=str(c),
        equal_three_slope=str(c / 10),
        switch_slope=str(-c / 2),
        remote_hit_slope=str(3 * c / 20),
        edge_slope_nats=round(-float(c) * h / 3, 12),
        panels=data,
    )


def report():
    c, rates = witness()
    return dict(
        scope="Simulated nine-holder singlet, prepared for a repeated sweep. No inferred proper areas.",
        release=reg.RELEASE,
        manifest_sha256=reg.DIGEST,
        run=reg.RUN,
        holders=dict(zip(LABELS, [*reg.KEYS, 1549354375, 1549354418], strict=True)),
        visit_order=list(VISITS),
        singlet_dimension=42,
        all_pair_marginals_unchanged_per_stop=36,
        initial_odd_on_selected_pairs=rates,
        regions={k: readings(value) for k, value in c.items()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
