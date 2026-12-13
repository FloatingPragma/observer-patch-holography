"""A local difference equation and a relative frequency from terminal load counts."""

from math import asin, cos, pi, sin, sqrt

import numpy as np

from ...research.free_records.box import cli
from ..local_energy import binding
from . import recoil


def four(x, y):
    return (x[:, None] + y[:, None] * np.array([1, -1, 1j, -1j])) / sqrt(2)


def cross(v):
    a, b, c, d = (abs(v) ** 2).T
    return (a - b - 1j * (c - d)) / 2


def beats(x, y, layers, rate):
    source = four(x, y)
    start = cross(source)
    end = cross(recoil.evolve(source, layers, rate))
    contrast = np.sum(end * start.conj() / np.abs(start).clip(min=1e-25))
    visibility = np.sum(abs(start))
    ratio = contrast / visibility
    np.testing.assert_allclose(end, ratio * start, atol=3e-13, rtol=0)
    return float(-np.angle(ratio)), float(visibility)


def calibrate(n, layers, rate):
    # Only the first visit of edge 0 is required, with neutral occupancy
    # read on the right and the next edge still unvisited.
    assert 0 in layers[0] and 1 not in layers[0]
    x = np.eye(1, n)[0]
    p = float(abs(recoil.evolve(x, layers[:1], rate)[1]) ** 2)
    u = np.ones(n) / sqrt(n)
    v = four(u, (x - 1 / n) / np.linalg.norm(x - 1 / n))
    before = cross(v)
    for group in layers:
        if 1 in group:
            break
        v = recoil.evolve(v, [group], rate)
    after = cross(v)
    coeff = (after[1] - after[2]) / (before[0] - before[1])
    assert abs(p - abs(coeff) ** 2) < 1e-12
    return p, coeff


def stencil(priority, layers, rate, origin, periods=16, coefficient=None):
    n = len(priority) + 1
    ref = np.ones(n) / sqrt(n)
    mark = np.eye(1, n, origin)[0] - 1 / n
    v = four(ref, mark / np.linalg.norm(mark))
    logs = []
    for _ in range(periods):
        q = np.empty(n - 1, complex)
        for group in layers:
            # A fresh run stopped just before this visit. The reconstruction
            # never supplies the measured locations to a subsequent gate.
            measured = cross(v) * sqrt(n)
            q[group] = (measured[:-1] - measured[1:])[group]
            v = recoil.evolve(v, [group], rate)
        logs.append(q)
    h = np.cumsum(np.r_[0, np.sign(np.diff(priority))])
    time = 2 * np.arange(periods)[:, None] + h
    if coefficient is None:
        coefficient = (1 - np.exp(-2j * rate)) / 2
    gain = abs(coefficient)
    phi = np.array(logs) * np.exp(-1j * np.angle(coefficient) * time)
    neighbors = np.zeros_like(phi[:-1])
    for i, r in enumerate(priority):
        for j in [i - 1, i + 1]:
            if 0 <= j < n - 1:
                neighbors[:, i] += phi[:-1, j] if priority[j] > r else phi[1:, j]
    total = phi[1:] + phi[:-1]
    residual = total - gain * neighbors
    scale = np.vdot(neighbors, neighbors).real
    observed = np.vdot(neighbors, total) / scale
    assert abs(observed.imag) < 1e-12
    assert np.max(abs(residual)) < 1e-12
    # This Euler equation uses the two-step time grid. Endpoints have a
    # single intermediate neighbor. Include the exact finite boundary terms.
    curvature = phi[2:] - 2 * phi[1:-1] + phi[:-2]
    aa = np.zeros_like(curvature)
    for i in range(n - 1):
        for j in (i - 1, i + 1):
            if 0 <= j < n - 1:
                for k in (j - 1, j + 1):
                    if 0 <= k < n - 1:
                        begin = 1 + (h[i] - h[k]) // 2
                        aa[:, i] += phi[begin : begin + periods - 2, k]
    grad = curvature + 4 * phi[1:-1] - gain**2 * aa
    assert np.max(abs(grad)) < 1e-12
    return dict(
        source=origin,
        shared_labels=[int(h.max()), int(2 * (periods - 1) + h.min())],
        action_residual=float(np.max(abs(grad))),
        nonzero_neighbors=int(np.sum(abs(neighbors) > 1e-10)),
        windows=int(residual.size),
        gain=float(observed.real),
        largest_residual=float(np.max(abs(residual))),
        massless_residual=float(np.max(abs(total - neighbors))),
    )


def read(mounted=False):
    d = binding.apparatus(mounted)
    n = len(d["sites"])
    rows = []
    for g in (pi / 4, pi / 6, pi / 2):
        p, coeff = calibrate(n, d["layers"], g)
        k, e, v = recoil.modes(d["priority"], g)
        b = []
        for j in (1, 76, 114, 152):
            a = j - 1
            phase, visibility = beats(v[:, a], v[:, -j], d["layers"], g)
            delta = float(e[-j] - e[a])
            assert abs(np.exp(1j * (phase - delta)) - 1) < 1e-12
            unwrapped = phase + 2 * pi if phase < 0 else phase
            s = sin(unwrapped / 4) / cos(k[a])
            assert abs(s - sqrt(p)) < 1e-12
            b.append(
                dict(
                    mode=j,
                    mirror=n - j,
                    wrapped_beat=phase,
                    visibility=visibility,
                    inferred_gain=s,
                )
            )
        records = [
            stencil(d["priority"], d["layers"], g, o, coefficient=coeff)
            for o in [0, n // 2, n - 1]
        ]
        rows.append(
            dict(
                rate=g,
                first_transfer=p,
                inferred_b=[float(coeff.real), float(coeff.imag)],
                staggered_coefficient=2 * (1 - sin(g)),
                action_coefficient=4 * (1 - p),
                edge_limit=pi - 2 * g,
                beats=b,
                launches=records,
            )
        )
    s = rows[0]["beats"][0]["inferred_gain"]
    for b in rows[0]["beats"][1:]:
        prediction = 4 * asin(s * cos(b["mode"] * pi / n))
        assert abs(b["wrapped_beat"] - prediction) < 1e-12
    return dict(release=d["release"], manifest_sha256=d["manifest_sha256"], cases=rows)


if __name__ == "__main__":
    cli(read, __file__)
