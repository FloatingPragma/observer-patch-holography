"""Guarded two-site recoil and the independent phase comparison of a sharp pulse."""

from math import asin, atan, hypot, pi, sin, sqrt, tan

import numpy as np

from . import force
from ...research.free_records.box import cli

SITES = np.eye(7)
GUARDS = [0, 6]


def observe(advance, x, t):
    v = advance(x, t)
    assert not np.any(v[GUARDS])
    np.testing.assert_allclose(np.vdot(v, v), 1.0, rtol=0, atol=1e-14)
    return v


def launch(sign):
    return (SITES[2] + sign * SITES[3]) / sqrt(2)


def distribution(advance, sign):
    states = [launch(sign)] if sign else [SITES[2], SITES[3]]
    return np.mean([abs(observe(advance, x, 2)) ** 2 for x in states], axis=0)


def invert(p):
    # First positive field, coherent plus input. No contact or force constant.
    transfer = float(p[1] + p[4])
    bias = float(p[1] + p[2] - 0.5)
    if not (transfer > 0 and bias > 0):
        raise ValueError("The positive recoil contrast is required")
    ratio = bias / transfer
    scale = hypot(1, ratio)
    g = asin(sqrt(transfer) * scale) / scale
    return dict(
        transfer=transfer,
        bias=bias,
        g=g,
        chi=g * ratio / 4,
        inertia=2 / tan(g),
        gap=4 * g,
    )


def interval(fit, eps):
    tau, q = fit["transfer"], fit["bias"]
    lo, hi = tau - 2 * eps, tau + 2 * eps
    if min(lo, q - 2 * eps) <= 0:
        raise ValueError("Recoil sign or transfer unresolved")
    a, b = (q - 2 * eps) / hi, (q + 2 * eps) / lo
    x, y = hypot(1, a), hypot(1, b)
    if sqrt(hi) * y >= 1:
        raise ValueError("First branch bound unavailable")
    lower, upper = asin(sqrt(lo) * x) / y, asin(sqrt(hi) * y) / x
    return dict(
        frequency_error=eps,
        g=[lower, upper],
        chi=[lower * a / 4, upper * b / 4],
        inertia=[2 / tan(upper), 2 / tan(lower)],
        gap=[4 * lower, 4 * upper],
        relative_phase_error=2 * asin(8 * sqrt(2) * eps),
    )


def predict(fit, offset, sign):
    g, d = fit["g"], 4 * fit["chi"] * offset
    w = hypot(g, d)
    tau = (g * sin(w) / w) ** 2
    q = sign * d * tau / g
    a, b = 0.5 + q, 0.5 - q
    return [0, tau * a, (1 - tau) * a, (1 - tau) * b, tau * b, 0, 0]


def pulse(free, site, phase=0):
    # Same four-site receiver on fresh launches at all three stops.
    rows = []
    for t in range(3):
        v = observe(free, SITES[site], t)
        y = v[1:5]
        total = y.sum() / 2
        alternating = np.exp(1j * phase) * (y @ [-1, 1, -1, 1]) / 2
        ports = force.ports([total, alternating], 0, 1)
        cross = force.cross(ports)
        np.testing.assert_allclose(abs(cross), 0.25, rtol=0, atol=1e-14)
        if t == 0:
            reference = cross
        relative = cross / reference
        rows.append(
            dict(
                count=t,
                location=(abs(v) ** 2).tolist(),
                projections=ports,
                relative=[float(relative.real), float(relative.imag)],
            )
        )
    return rows


def trial(chart, rate):
    data = []
    base = distribution(force.apparatus(chart, 1, rate), 1)
    fit = invert(base)
    for offset in (1, -1, 2, -2, 0):
        advance = force.apparatus(chart, offset, rate)
        for sign in (1, -1, 0):
            p = distribution(advance, sign)
            np.testing.assert_allclose(
                p, predict(fit, offset, sign), rtol=0, atol=1e-13
            )
            data.append(
                dict(
                    offset=offset,
                    coherence=sign,
                    location=p.tolist(),
                    displacement=float(p @ np.arange(7) - 2.5),
                )
            )
    free = force.apparatus(chart, 0, rate)
    sharp = [pulse(free, j) for j in (2, 3)]
    for series in sharp:
        for i, row in enumerate(series):
            z = complex(*row["relative"])
            assert abs(z - np.exp(-2j * i * fit["g"])) < 1e-13
    p = sharp[0][2]["location"]
    free_mass = 2 * (p[2] / p[4]) ** 0.25
    assert abs(free_mass - fit["inertia"]) < 1e-13
    assert abs(4 * atan(2 / free_mass) - fit["gap"]) < 1e-13
    return dict(
        fit=fit,
        resolution=interval(fit, 1e-5),
        releases=data,
        sharp=sharp,
        free_inertia=free_mass,
    )


def read(mounted=False):
    chart = force.wiring(mounted)
    native = trial(chart, force.RATE)
    # Compare after inferring both coefficients solely from the four locations.
    g, chi, source = force.calibration()
    assert abs(g - native["fit"]["g"]) < 1e-13
    assert abs(chi - native["fit"]["chi"]) < 1e-13
    return dict(
        **chart,
        release="20261203-electric-seams-v1",
        calibration_sha256=source,
        native=native,
        changed_contact=trial(chart, pi / 6),
    )


if __name__ == "__main__":
    cli(read, __file__)
