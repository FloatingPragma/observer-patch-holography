"""Finite nonselective spin check using one smeared regular-patch mode.

At equal planar centres, one leg has radial distribution exp(-r)dr.
The source is a product of linear spin-controlled Weyl phases. Trace
the spin, retaining both output components. Detector normal ordering
is calibrated in the same vacuum. No oscillator truncation.
"""

import json
from collections import defaultdict

from mpmath import mp

C = mp.clone()
C.dps = 60


def inverse(word):
    return [(axis, -v) for axis, v in reversed(word)]


def group(x, y):
    return x + y + inverse(x) + inverse(y)


def gates(power):
    x, y, z = ([(u, 1)] for u in "xyz")
    if power == 2:
        return group(x, y)
    assert power == 4
    return group(group(y, z), group(z, x))


def displacements(word):
    # Each coefficient is a spinor. In the spectral variable Q the
    # finite word is the exact sum of spinors times exp(i*r*m*Q).
    state = {0: (1, 0)}
    for axis, sign in reversed(word):
        row = defaultdict(lambda: (0, 0))
        for m, (u, v) in state.items():
            a, b = {"x": (v, u), "y": (-1j * v, 1j * u), "z": (u, -v)}[axis]
            for eps in [-1, 1]:
                j = m + eps * sign
                l, h = row[j]
                row[j] = (l + (u + eps * a) / 2, h + (v + eps * b) / 2)
        state = {m: w for m, w in row.items() if w != (0, 0)}
    return state


def expectation(word, r, w):
    spin = displacements(word)
    mass = 0
    value = 0
    for j, left in spin.items():
        for k, right in spin.items():
            dot = sum(
                C.mpc(x).conjugate() * C.mpc(y)
                for x, y in zip(left, right, strict=True)
            )
            term = dot * C.exp(-(r**2) * (k - j) ** 2 / 2)
            mass += term
            u = 1j * r * (k * w - j * w.conjugate())
            value += term * (u**2 / C.sqrt(2) + u**4 / C.sqrt(12))
    assert abs(mass - 1) < C.mpf("1e-45") and abs(value.imag) < C.mpf("1e-45")
    return value.real


def estimate(r, w):
    response = []
    for degree, scale in [(2, 2), (4, 8)]:
        word = gates(degree)
        plus = expectation(inverse(word), r, w)
        minus = expectation(word, r, w)
        response.append((plus - minus) / (2 * scale * r**degree))
    return response[0] / C.sqrt(2) + (response[1] - 6 * response[0]) / C.sqrt(12)


def make():
    w = 1 / (1 + C.mpc(0, "0.5"))
    target = -2 * (w**2 + 2 * w**4).imag
    rows = []
    for n in (3, 6, 9, 12, 15):
        r = C.mpf(2) ** (-n)
        predicted = estimate(r, w)
        rows.append([n, C.nstr(predicted, 16), C.nstr(abs(target - predicted), 8)])
    assert abs(target - predicted) < C.mpf(".000002")
    return {
        "domain": "one regular-patch radial test, interval 1/2, same centre",
        "source_gate_counts": [len(gates(i)) for i in [2, 4]],
        "target": C.nstr(target, 16),
        "minus_log2_strength_estimate_error": rows,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
