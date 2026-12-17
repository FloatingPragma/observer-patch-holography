"""Certify every possible two-visit frequency on the registered six placements."""

from fractions import Fraction as Q
from math import factorial
from itertools import product
import json
import numpy as np
from scipy.linalg import expm
from pathlib import Path
from itertools import combinations

HERE = Path(__file__).resolve().parent
source = json.loads((HERE / "current.json").read_bytes())
profiles = [path["fields"] for path in source["paths"]]
assert all(profile == profiles[0] for profile in profiles)
TESTS = profiles[0]
words = list(combinations(range(4), 2))
X = np.array([[int(k in w) for k in range(4)] for w in words])
permutations = []
for k in range(3):
    col = np.arange(4)
    col[k] = k + 1
    col[k + 1] = k
    indices = [words.index(tuple(sorted(col[list(w)]))) for w in words]
    permutations.append(np.eye(6)[indices])
L, C, R = permutations
D = 108 * 10**16
P = 31415926535897932 * 108
K = 44
DEN = D**K * factorial(K)
IDENTITY = np.eye(6, dtype=int)
RADIUS = D // 10**10


def atan_bounds(x):
    a = sum((-1) ** j * Q(1, (2 * j + 1) * x ** (2 * j + 1)) for j in range(20))
    return a, a + Q(1, 41 * x**41)


# Machin's identity with rigorous alternating sum bounds.
a, b = atan_bounds(5)
c, d = atan_bounds(239)
assert Q(P, D) < 16 * a - 4 * d < 16 * b - 4 * c < Q(P + 108, D)
assert Q(5 ** (K + 1), factorial(K + 1)) * Q(K + 2, K + 2 - 5) < Q(1, 10**22)


def exponential(m):
    """exp(-i m/D) Taylor polynomial. Common denominator DEN."""
    assert m.dtype == object and (m.T == m).all()
    assert all(type(x) is int for x in m.flat)
    assert max(abs(m).sum(1)) < 5 * D
    power = np.eye(len(m), dtype=int).astype(object)
    parts = [power * DEN, power * 0]
    for j in range(1, K + 1):
        power = power @ m
        coeff = DEN // (D**j * factorial(j))
        parts[j % 2] += power * (coeff * (-1) ** ((j + 1) // 2))
    return parts


def mul(left, right):
    a, b = left
    c, d = right
    return a @ c - b @ d, a @ d + b @ c


def matrices(f):
    flux = f + 3 * np.cumsum(X[0] - X, axis=1)[:, :3]
    price = np.diag((flux**2).sum(1)).astype(object) * (D // 108)
    return [
        price + m.astype(int).astype(object) * (P // 4)
        for m in (IDENTITY - C, 2 * IDENTITY - L - R)
    ]


def signed_period(x):
    return (x + P) % (2 * P) - P


def certify(key):
    f = TESTS[key]
    ha, hb = matrices(f)
    # Floating point proposes approximate eigenvectors and angles only.
    U = expm(-1j * hb.astype(float) / D) @ expm(-1j * ha.astype(float) / D)
    vals, V = np.linalg.eig(U)
    cycle = mul(exponential(hb), exponential(ha))
    phases = []
    for val, v in zip(vals, V.T):
        t = round(float(np.angle(val)) * D)
        assert abs(t) < P
        phases.append(t)
        vec = [
            np.array([[round(float(y) * D)] for y in u], dtype=object)
            for u in (v.real, v.imag)
        ]
        assert D**2 // 2 < sum((y * y).sum() for y in vec) < 2 * D**2
        lam = exponential(np.array([[-t]], dtype=object))
        # Bound 2-norm of residual by sum of absolute real and imaginary entries.
        residual = sum(
            abs(a - b * DEN).sum() for a, b in zip(mul(cycle, vec), mul(vec, lam))
        )
        assert residual * 10**12 < DEN**2 * D
    # Six disjoint arcs from residuals give the entire spectrum by normality.
    assert (
        min(abs(signed_period(x - y)) for i, x in enumerate(phases) for y in phases[:i])
        > 3 * RADIUS
    )
    return sorted(phases)


def gaps(phi):
    return [u - v for u, v in product(phi, repeat=2)]


def separate(candidates, target, count):
    # All phase differences below 4 pi and targets below 1 radian.
    assert abs(target) < D and all(abs(g) <= 4 * P for g in candidates)
    delta = min(abs(signed_period(g - target)) for g in candidates)
    # At most two turns, round up the pi error, divide by two for one write.
    lo = max(0, delta - count * RADIUS - 6 * 108)
    return dict(
        nearest=delta / (2 * D), lower_in_1e_9_rad_per_write=lo * 10**9 // (2 * D)
    )


def run():
    names = ["zero", "minus", "plus", "offset_center", "unequal"]
    phase = {k: certify(k) for k in names}
    baseline = gaps(phase["zero"])
    results = {}
    for k, v in phase.items():
        left, _, r = TESTS[k]
        lines = gaps(v)
        target = (3 + left + r) * (D // 9)
        shift = (left + r) * (D // 9)
        results[k] = dict(
            fields=TESTS[k],
            phase_numerators=v,
            parked=separate(lines, target, 2),
            directional=separate(lines, shift, 2),
            difference=separate([x - y for x, y in product(lines, baseline)], shift, 4),
        )
        assert results[k]["parked"]["lower_in_1e_9_rad_per_write"] > 0
        if shift:
            assert results[k]["directional"]["lower_in_1e_9_rad_per_write"] > 0
            assert results[k]["difference"]["lower_in_1e_9_rad_per_write"] > 0
    recorded = json.loads((HERE / "cycle.json").read_bytes())
    assert source["manifest"] == recorded["manifest"]
    for key, row in results.items():
        a = recorded["results"][key]
        for column in ["parked", "directional", "difference"]:
            assert abs(row[column]["nearest"] - a[column]["nearest"]) < 1e-12
        print(key, row["difference"])


if __name__ == "__main__":
    run()
