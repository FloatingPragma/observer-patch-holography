"""Projection of the electric response at a fixed two-word reference.

The two words differ by the full exchange write. Field variables below use
the first word as their common origin. No branch projection is performed on
the propagating amplitudes.
"""

import json
from math import exp, sqrt

import numpy as np
from scipy.special import roots_hermitenorm

from . import neighbour, sphere_field as sf, sphere_input
from .vacuum import CHI, G, H, J, KAPPA

ID = np.eye(2)
P = np.diag([0.0, 1.0])
S = ID[::-1]


def contact(r, j=J, g=G):
    h = g * (ID - S) + CHI * j * (2 * r + j) * P
    if g == 0:
        return h, P
    _, v = np.linalg.eigh(h)
    return h, (v * np.diag(v.T @ P @ v)) @ v.T


def gate(x, r, j=J, g=G):
    h, d = contact(r, j, g)
    vals, v = np.linalg.eigh(h + 2 * CHI * j * (x - r) * d)
    return (v * np.exp(-1j * vals)) @ v.T


def setup(mounted=False):
    chart, link, y, src = sphere_input.build(mounted)
    a = chart.index[link]
    geom, _ = sf.coordinates(chart, a)
    b = H * geom["curl"] / np.sqrt(geom["area"])
    # The strict archived lower at the first end read E=0. Its reciprocal
    # read the opposite. Verify against the selected chart, independently of y.
    _, electric = sphere_input.archive(False)
    graph, reverse = sphere_input.source.archive(3)[:2]
    u, v = link
    i = int(np.flatnonzero(graph[u] == v).item())
    assert tuple(electric[[u, v], 6]) == (-J, 0)
    r = float(electric[u, i])
    assert r == -electric[v, reverse[u, i]] == 0
    f, d, k = neighbour.pulse(chart, link)
    assert f == 37 and str(k) == "1/9"
    return src, a, y, geom, b, r, d


def incoming(geom):
    # Displaced c5. sym cov(B p,x) = cov(K y,x)/2.
    k = geom["eigenvalues"]
    spectrum = geom["active_sample"] ** 2 * KAPPA / (2 * geom["omega"])
    return float(spectrum.sum()), float(spectrum @ (H**2 * k) / spectrum.sum())


def compare(a, y, b, geom, r, d, tilt, order=32):
    """One lower-at-84 trial, with compensated pulse d."""
    launch = y + d
    m = launch[a]
    Krow = b @ b[a]
    km = Krow @ launch
    bm = tilt * (Krow @ d)
    kk = Krow[a]
    var, beta = incoming(geom)
    x, w = roots_hermitenorm(order)
    w = w / w.sum()
    h, D = contact(r)
    vals = []
    for x0 in x * sqrt(var) + m:
        U = gate(x0, r)
        T = U.conj().T @ P @ U
        sign = U.conj().T @ S @ U
        k = km + beta * (x0 - m)
        p = bm + beta * (x0 - m) / 2
        # Q+ before the final shear minus Q- at the input. Symmetrize the
        # operator products before taking the real part on the first word.
        raw = (
            CHI
            * J
            * (
                (2 * x0 + J) * (T - P)
                + (T + P - 2 * D) * p
                + (D - T) @ (k * ID + J * kk * D)
            )
        )
        before = CHI * J * (D - P) * (2 * (x0 - r) - p)
        after = CHI * J * (D - T) @ ((2 * (x0 - r) + p - k) * ID - J * kk * D)
        vals.append([T[0, 0], sign[0, 0], raw[0, 0], before[0, 0], after[0, 0]])
    tip, swap, field, old, new = map(float, w @ np.real(vals))
    work = -G * swap
    residual = field + work + new - old
    assert abs(residual) < 1e-12
    return dict(
        tip=tip,
        swap=swap,
        field_change=field,
        exchange_change=work,
        correlation_in=old,
        correlation_out=new,
        residual=residual,
    )


def stationary(a, y, b, geom, r):
    """Two exact displaced vacua. Use the same phase origin for both."""
    h, D = contact(r)
    _, v = np.linalg.eigh(h)
    sample = geom["active_sample"]
    k = geom["eigenvalues"]
    nu = geom["omega"]
    f = sample @ (sample / k)
    dip = J * sample / (sqrt(KAPPA) * k)
    offset = dip * (nu - 1j * H * k / 2) / np.sqrt(2 * nu)
    size = float(np.vdot(offset, offset).real)
    theta = 2 * np.arcsin(H * np.sqrt(k) / 2)
    u = []
    for mode in v.T:
        p = float(mode @ P @ mode)
        s = float(mode @ S @ mode)
        # Static price in the physical electric coordinates, without the
        # common base energy. E=y_base + J p e_long + J(P-p) e.
        trans = J**2 * p * (1 - p) * f / (2 * KAPPA)
        static = CHI * p * (2 * J * y[a] + J**2 * (1 - f))
        energy = static + H * trans + G * (1 - s)
        # Alternate calculation from the conditional Hamiltonian.
        cost = CHI * (2 * J * p * y[a] + J**2 * p**2 * (1 - f))
        price = cost + mode @ (h - 2 * CHI * J * r * D - CHI * J**2 * D @ D) @ mode
        assert abs(energy - price) < 1e-13
        u.append(
            dict(
                tip=p,
                swap=s,
                transverse=float(trans),
                static=float(static),
                price=float(energy),
                off_work=G * (s - 1),
            )
        )
    delta = u[1]["price"] - u[0]["price"]
    gap = u[1]["tip"] - u[0]["tip"]
    overlap = exp(-size * gap**2 / 2)
    contrast = 2 * abs(v[1, 0] * v[1, 1]) * overlap
    times = [0, 1, 2, 3, 4, 8, 12, 24, 50]
    # Sharp start, no conditioning on the field. Bound applies for all
    # counts at the exact (not rounded) line spacing.
    assert gap**2 < 0.5
    envelope = 2 * u[0]["tip"] * u[1]["tip"]
    error = envelope * size * abs(gap) / sqrt(1 - gap**2)
    n = abs(offset) ** 2
    # After switching, a conditional displacement of J(P-p) on seam a
    # rotates freely. Before switching it is constant at the zero-stop value.
    traces = []
    for t in times:
        frac = (sample**2 / k) @ (
            np.cos(theta * t) - H * k / (2 * nu) * np.sin(theta * t)
        )
        scale = np.exp(-(gap**2) * (n @ (1 - np.cos(theta * t))))
        phase = t * delta + gap * (n @ np.sin(theta * t))
        tip = envelope * (1 - scale * np.cos(phase))
        assert abs(tip - envelope * (1 - np.cos(t * delta))) <= error
        traces.append(
            dict(
                count=t,
                sharp=float(tip),
                real=(1 + contrast * np.cos(t * delta)) / 2,
                imaginary=(1 + contrast * np.sin(t * delta)) / 2,
                off_excess=float(
                    J**2 * u[0]["tip"] * (1 - u[0]["tip"]) * frac**2 / KAPPA
                ),
            )
        )
    return dict(
        modes=u,
        transverse_fraction=float(f),
        unit_write_quanta=size,
        overlap=overlap,
        beat=delta,
        contrast=float(contrast),
        traces=traces,
        sharp_envelope=float(envelope),
        sharp_error=float(error),
    )


def report(mounted=False):
    src, a, y, geom, b, r, d = setup(mounted)
    drive = geom["curl"][:, 40]
    assert drive[a] == 1
    raw = [
        ("blank", 0 * d, 0),
        ("negative", -d, 1),
        ("positive", d, 1),
        ("left", -drive, 0),
        ("right", drive, 0),
    ]
    trials = {key: compare(a, y, b, geom, r, k, t) for key, k, t in raw}
    return dict(
        source=src,
        reference=r,
        variance=incoming(geom)[0],
        trial=trials,
        balanced={
            key: compare(a, y, b, geom, -J / 2, k, t)["tip"] for key, k, t in raw
        },
        stationary=stationary(a, y, b, geom, r),
    )


if __name__ == "__main__":
    import sys

    print(json.dumps(report("--mounted" in sys.argv), indent=2, allow_nan=False))
