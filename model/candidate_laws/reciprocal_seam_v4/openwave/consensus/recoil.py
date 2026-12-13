"""Relative phases from four sets of local upper detections on the enrolled path."""

from math import asin, pi, sin, sqrt

import numpy as np

from ...dynamics import RATE
from ...research.free_records.box import cli
from ..local_energy import binding


def evolve(v, layers, rate=RATE):
    out = np.array(v, complex, copy=True)
    b = (1 - np.exp(-2j * rate)) / 2
    for group in layers:
        a = np.array(group)
        delta = b * (out[a] - out[a + 1])
        out[a] -= delta
        out[a + 1] += delta
    return out


def modes(priority, rate=RATE):
    n = len(priority) + 1
    j = np.arange(1, n)
    k = j * pi / n
    energy = 2 * (rate - np.arcsin(sin(rate) * np.cos(k)))
    change = np.sign(np.diff(priority))
    assert np.all(abs(change) == 1)
    h = np.cumsum(np.r_[0, change])
    q = np.sin(np.outer(j, k)) * np.exp(-0.5j * np.outer(h, energy))
    v = np.diff(q, axis=0, prepend=0, append=0)
    v /= np.linalg.norm(v, axis=0)
    return k, energy, v


def measure(v, layers, rate=RATE):
    # An observer at each holder reports upper presence. The four probabilities
    # are conditional on the four supplied phase settings at launch.
    u = 1 / sqrt(len(v))
    reports = [
        abs(evolve((u + a * v) / sqrt(2), layers, rate)) ** 2 for a in (1, -1, 1j, -1j)
    ]
    for p in reports:
        np.testing.assert_allclose(p.sum(axis=0), 1, atol=2e-13, rtol=0)
    x, y, z, w = reports
    response = (x - y - 1j * (z - w)) / (2 * u)
    overlap = np.sum(v.conj() * response, axis=0)
    np.testing.assert_allclose(response, v * overlap, atol=2e-13, rtol=0)
    return -np.angle(overlap), reports


def infer(k, e, k2, f):
    mass_energy = ((f / k2) ** 2 - (e / k) ** 2) / (2 * (e / k**2 - f / k2**2))
    return mass_energy, e * (e + 2 * mass_energy) / k**2


def read(mounted=False):
    path = binding.apparatus(mounted)
    n = len(path["sites"])
    layers = path["layers"]
    k, theory, v = modes(path["priority"])
    phase, reports = measure(v, layers)
    np.testing.assert_allclose(phase, theory, atol=2e-13, rtol=0)
    np.testing.assert_allclose(v.conj().T @ v, np.eye(n - 1), atol=2e-12, rtol=0)
    fixed, _ = measure(v, layers, 0)
    assert max(abs(fixed)) < 1e-14
    a, b, c = [n * m // 12 - 1 for m in (2, 3, 4)]
    rest, c2 = infer(k[a], phase[a], k[b], phase[b])
    predicted = sqrt(rest**2 + c2 * k[c] ** 2) - rest
    chosen = [0, a, b, c]
    return dict(
        release=path["release"],
        manifest_sha256=path["manifest_sha256"],
        sites=n,
        counts=len(layers),
        nonuniform_modes=n - 1,
        per_frequency_error=1e-9,
        phase_bound=asin(sqrt(2) * n * 1e-9),
        max_phase_error=float(max(abs(phase - theory))),
        frozen_error=float(max(abs(fixed))),
        readings=[
            dict(
                mode=i + 1,
                k=float(k[i]),
                phase=float(phase[i]),
                inertia_per_count=float(len(layers) * k[i] ** 2 / (2 * phase[i])),
                example_sites=path["sites"][:3],
                reports=[p[:3, i].tolist() for p in reports],
            )
            for i in chosen
        ],
        two_mode_fit=dict(
            rest_phase=float(rest),
            speed_squared=float(c2),
            held_prediction=float(predicted),
            held_residual=float(phase[c] - predicted),
        ),
    )


if __name__ == "__main__":
    cli(read, __file__)
