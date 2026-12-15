"""Local weight needed for a prescribed change of a rare binary answer."""

import json
from math import comb, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from . import gate_ratio, signed_marks as s

OUT = Path(__file__).with_suffix(".json")
N = 10240
INNER = -gate_ratio.clock(gate_ratio.U) / 4


def arms():
    """Same guide lengths, sweep units and centre. Wide, then narrow."""
    data = json.loads(s.OUT.read_bytes())["pulses"]
    b, energy = [], []
    for width in s.p.WIDTHS:
        row = next(r for r in data if (r["sweeps_per_unit"], r["width"]) == (N, width))
        prob = np.array(row["agreement"])
        stamps = s.ORIGIN + np.arange(row["first_stop"], row["last_stop"] + 1) / N
        b.append(1 / row["empty"] - 1)
        energy.append(pi / N * (stamps @ s.read(N, row["empty"], prob)))
    (i, a), (j, c) = (s.shape(w, N) for w in s.p.WIDTHS)
    overlap = pi * (a @ s.gram(i, j, s.blank()) @ c)
    assert abs(overlap.imag) < 1e-13
    return np.array(b), np.array(energy), float(overlap.real**2 / np.prod(b))


def limiting_norm(order=96):
    """b = -∬ h(x) h(y) log|x-y| dx dy, scaling the width to one."""
    x, w = np.polynomial.legendre.leggauss(order)

    def corr(d):
        y = x * (1 - d / 2) - d / 2
        return -2 * (1 - d / 2) * (w @ (s.p.odd(y, 1) * s.p.odd(y + d, 1)))

    return quad(corr, 0, 2, weight="alg-loga", wvar=(0, 0), epsabs=1e-12)[0]


def gain(k, p):
    """Two-packet contribution per unit total load to the fractional slope."""
    return sqrt(2 * (1 - 1 / k) * (1 - p) / p)


def extra(p, amplitude, b, e, overlap2):
    """Probability of yes if any projection misses the blank/narrow subspace."""
    ratio = e[0] * b[1] / (e[1] * b[0])
    return p * (1 + amplitude * (overlap2 - ratio) / (1 - overlap2))


def sequential(k, p):
    """First click reverses all later filter signs. Accept exactly two."""
    q = brentq(
        lambda x: comb(k, 2) * x * x * (1 - x) ** (k - 2) - p, 0, 2 / k, xtol=1e-19
    )
    n = k - 2
    return q, (2 / q + n - n * (2 * k - 3) * q / (3 * (1 - q))) / k


def report():
    b, e, r = arms()
    b0 = limiting_norm()
    fixed = s.p.WIDTHS
    e0 = np.array([s.p.energy(width)[0] / 2 for width in fixed])
    k = 64
    checks = []
    for p in (1e-2, 1e-4, 1e-6):
        g = gain(k, p)
        q, local = sequential(k, p)
        checks.append(
            dict(
                blank=p,
                eta_W_min=INNER * e[1] / (b[1] * (1 + g)),
                wide_correction=extra(p, 1 + g, b, e, r),
                sequential_correction=extra(p, local, b, e, r),
                number_preserving_correction=extra(p, 1, b, e, r),
                sequential_hit=q,
                attained_fraction=local / (1 + g),
            )
        )
    return dict(
        scope="Fixed binary answers on specified guide pairs. Conditional gate targets, no physical survey.",
        N=N,
        widths=list(fixed),
        b=b.tolist(),
        energy=e.tolist(),
        overlap_squared=r,
        count_ratio=b[1] / b[0],
        required_ratio=e[1] / e[0],
        eta_W_min_number_preserving=(INNER * e / b).tolist(),
        limiting_norm=b0,
        limiting_energy=e0.tolist(),
        limiting_eta_W_min_number_preserving=(INNER * e0 / b0).tolist(),
        touched_equal_pairs=k,
        filters=checks,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
