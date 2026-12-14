"""Recover the momentum origin and rim change without differentiating noisy data."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import speed_area as area
from ..row_27 import cell_current

OUT = Path(__file__).with_suffix(".json")


def intervals(k, angular, means):
    """means gives the interval averages of 3t−2j, k ordered by pitch."""
    width = np.diff(k)
    assert len(width) == 2 and min(width) > 0
    m = np.diff(angular) / width
    f = np.asarray(means) - np.diff(k * angular) / width
    return m, f


def decode(k, angular, means):
    m, f = intervals(k, angular, means)
    if abs(m[0] - m[1]) < 1e-10:
        raise ValueError("angular secants do not resolve a momentum origin")
    offset = (f[0] - f[1]) / (m[0] - m[1])
    return float(offset), float((f[0] - offset * m[0]) / 3)


def forward(k, alpha, params):
    # Synthetic signals on a band whose momentum is k+alpha.
    w = np.arccos((1 + np.cos(k)) / 2)
    v = np.sin(k) / (2 * np.sin(w))
    p = k + alpha
    d = p * (1 / np.tan(k) - v / np.tan(w))
    B, h, n, z = params
    q = (w * n + z) / (p * v)
    return B - 3 * q, B + h - n + (d - 2) * q


def simulate(bands, alpha, params):
    k = np.array([c["k"] for c in bands])
    endpoints, _ = forward(k, alpha, params)
    x, weights = np.polynomial.legendre.leggauss(24)
    nodes = k[:-1, None] + np.diff(k)[:, None] * (x + 1) / 2
    js, ts = forward(nodes, alpha, params)
    means = (3 * ts - 2 * js) @ weights / 2
    m, f = intervals(k, endpoints, means)
    out = dict(
        angular=endpoints.tolist(),
        pooled=means.tolist(),
        secants=m.tolist(),
        intercepts=f.tolist(),
    )
    if abs(m[0] - m[1]) < 1e-10:
        return dict(**out, origin=None)
    origin, h = decode(k, endpoints, means)
    # This inversion uses measured frequencies and speeds but no speed derivative.
    a = np.array(
        [
            [
                1,
                -3 * r["omega"] / ((r["k"] + origin) * r["speed"]),
                -3 / ((r["k"] + origin) * r["speed"]),
            ]
            for r in bands
        ]
    )
    B, n, z = np.linalg.solve(a, endpoints).tolist()
    return dict(
        **out,
        origin=origin,
        radius_slope=h,
        shape=B,
        volume=B + 3 * h,
        lapse=n,
        offset_term=z,
    )


def volume_check(bands, chart):
    """Calibrate frequencies and currents on the material. No ray flight."""
    probe = area.probe
    gates = probe.visits(chart)
    raw = probe.readings(gates, probe.s.EYE * 0, np.pi / 4)
    k0, w0 = probe.invert(raw)
    extra = probe.stencil(k0, float(abs(gates[0][1, 2]) ** 2))
    assert abs(w0 - extra["omega"]) < 1e-10
    probes = [raw] + [probe.readings(gates, probe.s.EYE * 0, c["k"]) for c in bands]
    k, w = np.array([probe.invert(row) for row in probes]).T
    currents = np.array([cell_current.tomography(gates, p)["positive"] for p in k])
    v = currents.mean(axis=1)
    assert np.max(abs(currents - v[:, None])) < 1e-9
    assert np.max(abs(v - np.array([r["speed"] for r in [extra, *bands]]))) < 1e-9
    inverse = np.linalg.inv(
        np.column_stack(
            (
                np.ones(3),
                -3 * np.diff(w / v) / np.diff(k),
                -3 * np.diff(1 / v) / np.diff(k),
            )
        )
    )
    return dict(
        extra_launch=raw,
        extra_calibration=extra,
        knots=k.tolist(),
        frequencies=w.tolist(),
        currents=currents.tolist(),
        inverse=inverse.tolist(),
        error_gains=abs(inverse).sum(axis=1).tolist(),
    )


def read():
    source = json.loads(area.OUT.read_bytes())
    bands = sorted(source["wave_settings"], key=lambda c: c["k"])
    samples = {}
    for name in ("fixed_volume", "same_with_offset", "flat_moving_rim"):
        params = source["synthetic"][name]["input"]
        samples[name] = dict(
            envelope=simulate(bands, 0, params), carrier=simulate(bands, np.pi, params)
        )
    return dict(
        survey_sha256=sha256(area.OUT.read_bytes()).hexdigest(),
        pitches=[b["k"] for b in bands],
        synthetic=samples,
        volume=volume_check(bands, source["chart"]),
        measured_rim=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
