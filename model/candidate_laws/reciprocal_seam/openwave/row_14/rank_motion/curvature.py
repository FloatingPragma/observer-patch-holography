"""A variational certificate on the translation graph, independent of the recoil readout."""

from fractions import Fraction as F
from math import isqrt
import numpy as np
from scipy.sparse import coo_matrix

from .apparatus import D, fibre
from .certify import ratio, scaled, solve, difference

SCALE = 10**12


def flow(base, t, v, error):
    # Gauge phases are arbitrary trials. A least-squares choice improves
    # the bound. The proof uses the rounded trial, never solver accuracy.
    assert np.max(abs(v.imag)) < 1e-12
    u = abs(v.real)
    edges = []
    for a, b in zip(*np.nonzero(np.tril(base, -1))):
        edges.append((a, b, 0, -int(base[a, b])))
    for a, b in zip(*np.nonzero(t)):
        edges.append((a, b, 1, -int(t[a, b])))
    assert all(s > 0 for *_, s in edges)
    j, k, m, w = np.array(edges).T
    e = np.arange(len(j))
    incidence = coo_matrix(
        (np.r_[np.ones(len(j)), -np.ones(len(k))], (np.r_[e, e], np.r_[j, k])),
        shape=(len(j), len(u)),
    ).toarray()
    # Fix one vertex near the centre. Minimize the weighted square of
    # the oriented phase increment plus the selected edge displacement.
    a = incidence[:, 1:]
    x = w * u[j] * u[k]
    g = np.r_[0, np.linalg.solve(a.T @ (x[:, None] * a), -a.T @ (x * m))]
    assert max(abs(g)) < 10
    # Norm error of the positive true vector: at most twice the
    # certified off-line bound plus rounding of the trial vector.
    assert error < 10**9
    trial = [
        round(float(z.real) * 10**30) ** 2 + round(float(z.imag) * 10**30) ** 2
        for z in v
    ]
    norm = sum(trial)
    mass = [isqrt((z * SCALE**2) // norm) + 1 + 24 for z in trial]
    f = [round(float(y) * SCALE) for y in g]
    total = sum(
        2 * s * mass[i] * mass[j] * (f[i] - f[j] + shift * SCALE) ** 2
        for i, j, shift, s in edges
    )
    return F(total, D * SCALE**4), dict(
        edges=len(edges), phase_trial_x1e12=f, amplitude_upper_x1e12=mass
    )


def measure(p, a2, width):
    base, t = fibre(p, a2, width)
    r = base + t + t.T
    v, z, ref = solve(r, np.zeros_like(base), D, True)
    val, trial = flow(base, t, v, ref["off_line_x1e20"])
    # tan(k/2) = 1/1000. The smaller secant divided by (2/1000)^2
    # gives a lower bound, since 0 < k < 2/1000.
    h = 10**6 + 1
    re = base * h + (h - 2) * (t + t.T)
    im = 2000 * (t.T - t)
    _, e, reading = solve(re, im, h * D, True)
    gain = difference(e, z)
    floor = gain[0] * 500000
    assert 0 < floor <= val
    return [floor, val], dict(
        rest=ref,
        near=reading,
        trial=trial,
        gain_x1e28=scaled(gain, 28),
        second_derivative_x1e22=scaled([floor, val], 22),
    )


def pair(a2, width):
    n, y = measure(0, a2, width)
    p, z = measure(1, a2, width)
    return dict(
        curvature_N=y, curvature_P=z, inertia_N_over_P_x1e7=scaled(ratio(p, n), 7)
    )
