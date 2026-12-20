"""Angular onsets, explicit optical fits, and independent stationary clock tests."""

import json
from math import sqrt, cos, sin, pi, asin, ceil
import numpy as np
from scipy.integrate import quad
from . import runs, support, read

X, R = sqrt(3) / 2, 0.95
A, B = R / X, 0.5
Q = 1 / (2 * B + sqrt(3 + B * B))


def factor(degrees, x):
    z = sin(degrees * pi / 360)
    return 2 * asin(x * z) / x if x else 2 * z


def values(t, chi, q, eta):
    u = cos(chi)
    w = (1 - u) * (u - B) ** 2
    return 1 + q * (u - B) + eta * (t / 18) * w


def tensor(t, chi, q, eta):
    """Covariant orthonormal Einstein components in units of 1/A²."""
    f = values(t, chi, q, eta)
    u, s = cos(chi), sin(chi)
    w = (1 - u) * (u - B) ** 2
    dw = 2 * (1 - u) * (u - B) - (u - B) ** 2
    ddw = 2 * (1 - u) - 4 * (u - B)
    fu = q + eta * t / 18 * dw
    radial = -s * fu
    tangential = -u * fu
    second = tangential + s * s * eta * t / 18 * ddw
    mixed = -s * eta * dw / 18
    d = 3 * ((A * eta * w / 18) ** 2 - radial**2)
    return np.array(
        [
            3 * f * f + 2 * f * (second + 2 * tangential) + d,
            -f * f - 4 * f * tangential - d,
            -f * f - 2 * f * (second + tangential) - d,
            2 * A * f * mixed,
        ]
    )


def size(t, q, eta):
    def scale(chi):
        return A / values(t, chi, q, eta)

    return dict(
        radius=quad(scale, 0, pi / 3)[0],
        volume=4 * pi * quad(lambda c: sin(c) ** 2 * scale(c) ** 3, 0, pi / 3)[0],
    )


def clocks():
    # No reading of hidden state. Test mutual previous-root imports on the delivered graph.
    counts = []
    for _, (i, t, h) in runs.load():
        for a, b in ((1, 5), (5, 1)):
            if b not in i["neighbors"][a] or not np.all(
                (t["lab"][:36, a] == b).sum(1) == 1
            ):
                raise ValueError("missing adjacent station")
        if len(h) < 36 or i["stop_flags"][:36] != [3] * 36:
            raise ValueError("missing active interval")
        counts.append(len(h))
    return dict(runs=len(counts), minimum=min(counts), used=36, max_ratio=35 / 33)


def report():
    provenance, faces, delta, h, _ = support.histories()
    v, g, u, err = support.recover(delta)
    mid = support.distances(faces, v, g)["midpoint"][support.EDGES]
    # Match to exact round angles only within tolerance on their cosines.
    candidates = np.array([0, 36, 60, 72, 90, 108, 120, 144, 180])
    residual = abs((1 - mid**2 / 2)[:, :, None] - np.cos(np.deg2rad(candidates)))
    angles = candidates[residual.argmin(2)]
    if residual.min(2).max() > 1e-9:
        raise ValueError("non-round angles")
    lag = support.first(h, read.TOL) - 1
    np.testing.assert_array_equal(lag, support.first(h, 1e-6) - 1)
    np.testing.assert_array_equal(lag, support.first(h, 1e-10) - 1)
    rows = []
    for a in candidates:
        hits = lag[angles == a]
        (d,) = np.unique(hits)
        cap = R * factor(a, X)
        sphere = 0.90 * a * pi / 180
        flat = 1.15 * factor(a, 0) - 0.16
        if d > 0 and any(ceil(k) != d for k in (cap, sphere, flat)):
            raise ValueError("missed response")
        rows.append(
            dict(
                angle=int(a),
                n=len(hits),
                lag=None if d < 0 else int(d),
                cap=cap,
                round=sphere,
                flat_advance=flat,
            )
        )
    j = support.EDGES.index(0)
    if (angles[j, 3], lag[j, 3], angles[j, 10], lag[j, 10]) != (60, 1, 144, 3):
        raise ValueError("witness")
    # Hold the angular chart and rule fixed when reading the echo experiments.
    radar = json.loads((runs.HERE / "read.json").read_bytes())
    if radar["receipt"] != read.packet.digest(runs.BOOK):
        raise ValueError("return calibration")
    predictions = []
    for site, (_, a, b) in runs.OPTIONS.items():
        phi = [int(angles[j, e]) for e in (a, b)]
        (d,) = set(ceil(R * factor(deg, X)) for deg in phi)
        comparisons = [r for r in radar["controls"] if r["site"] == site]
        out = (
            min(
                r["opportunity"]
                for r in comparisons
                if r["sign"] == 1 and r["choice"] == a
            )
            - 2
        )
        (back,) = set(r["first"] - r["opportunity"] for r in comparisons)
        if (out, back) != (d, d):
            raise ValueError("reply")
        predictions.append(dict(site=site, angles=phi, front=d, out=out, back=back))
    x0 = sqrt((3 - sqrt(5)) / 2)
    b0 = sqrt(1 - x0 * x0)
    return dict(
        archive=provenance,
        angular_error=err,
        midpoint_cos_error=float(residual.min(2).max()),
        low_band_speed=u,
        rows=rows,
        echoes=predictions,
        controls=clocks(),
        cutoff=x0,
        radius_limits=[2 / factor(144, 1), 1 / factor(60, x0)],
        centre_period_floor=1 + (1 - b0) / (2 * b0 + sqrt(b0 * b0 + 3)),
        example=dict(
            x=X,
            R=R,
            radial_optical=A * pi / 3,
            q=Q,
            compactness=X**2 * ((1 - B * Q) ** 2 - Q**2),
            centre_period=1 + Q * (1 - B),
            star=[size(t, Q, 0.01) for t in (-18, 0, 18)],
            equal_clocks=[size(t, 0, 0.01) for t in (-18, 0, 18)],
        ),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
