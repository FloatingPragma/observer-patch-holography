"""Infer the free curvature and the folded price from six sharp frequencies."""

import numpy as np
from mpmath.ctx_iv import MPIntervalContext
from scipy.linalg import schur

from . import step

IV = MPIntervalContext()
IV.dps = 35
ERROR = "0.000001"


def band(x):
    # Round away from the enclosure when converting its endpoints to binary64.
    return [
        float(np.nextafter(float(y), z)) for y, z in ((x.a, -np.inf), (x.b, np.inf))
    ]


def frequencies(values, error):
    slack = IV.mpf(error) * IV.mpf([-1, 1])
    return [IV.mpf(z) + slack for z in values]


def wave(end):
    p, q, r = end
    if not p > q:
        raise ValueError("Unresolved endpoint or outside the positive branch")
    x2 = (2 + (q - r) / (p - q)) / 4
    if not 0 < x2 < 1:
        raise ValueError("No resolved propagating wave")
    return IV.sqrt(x2)


def angle(t):
    if not 0 < t < 1:
        raise ValueError("Unresolved sine")
    return IV.atan2(t, IV.sqrt(1 - t**2))


def decode(left, right, error="0"):
    # The left end alone fixes the curvature. The right end supplies refraction.
    a = frequencies(left, error)
    x = wave(a)
    contrast = (a[0] - a[1]) / a[0]
    c2 = (contrast / (4 * x)) ** 2 / (1 - x**2 - contrast / 2)
    if not 0 < c2 < 1:
        raise ValueError("Unresolved curvature")
    s = IV.sqrt(1 - c2)
    y = wave(frequencies(right, error))
    return dict(
        left_cos=x,
        right_cos=y,
        mass=2 * IV.sqrt(c2 / (1 - c2)),
        exchange=angle(s),
        step=2 * (angle(s * y) - angle(s * x)),
    )


def predict(fit, left, error="0"):
    # A second integer winding, hence twice the fitted phase modulo full turns.
    x = wave(frequencies(left, error))
    c, s = IV.cos(fit["exchange"]), IV.sin(fit["exchange"])
    b = angle(s * x) + fit["step"]
    if not 0 < b < fit["exchange"]:
        raise ValueError("No open positive branch at the second setting")
    y = IV.sin(b) / s
    return 1 - 4 * y * c * (IV.cos(b) - c * y)


def calibrate(ports, error="0"):
    p, even, quarter = frequencies(ports, error)
    if not p > 0:
        raise ValueError("Dark visit")
    ratio = (even - 0.5) / p
    h = IV.sqrt(1 + ratio**2)
    g = IV.atan2(h, (quarter - 0.5) / p) / h
    return dict(exchange=g, price=2 * g * ratio)


def launch(layers, f, g, index):
    u = step.sweep(layers, f, g)
    t, q = schur(u, output="complex")
    order = np.argsort((-np.angle(t.diagonal()) + 0.01) % (2 * np.pi))
    v = q[:, order[index]]
    out = v[:, None]
    for layer in layers:
        out = step.visit(out, layer, f, g)
    out = out[:, 0]
    assert np.linalg.norm(out - np.vdot(v, out) * v) < 2e-13
    roots = np.array(t.diagonal())
    distance = abs(roots[:, None] - roots) + 3 * np.eye(len(roots))
    return out, float(distance.min())


def trial(layers, winding, g, index):
    f = winding * 2 / 27
    v, gap = launch(layers, f, g, index)
    p = abs(v) ** 2
    left, right = p[:3].tolist(), p[-1:-4:-1].tolist()
    fit = decode(left, right)
    # Separate sharp launch. At the second count it has just crossed the cut.
    w = np.zeros((step.N, 1), complex)
    w[step.CUT] = 1
    for layer in layers[:2]:
        w = step.visit(w, layer, f, g)
    a, b = w[step.CUT : step.R + 1, 0]
    assert abs(abs(a) ** 2 + abs(b) ** 2 - 1) < 1e-14

    def rate(x, y):
        return float(abs(x) ** 2 / (abs(x) ** 2 + abs(y) ** 2))

    ports = [rate(b, a), rate(a + b, a - b), rate(a - 1j * b, a + 1j * b)]
    cut = calibrate(ports)
    residual = len(layers) * cut["price"] - fit["step"]
    return dict(
        winding=winding,
        line=index,
        diagnostic_min_spacing=gap,
        left=left,
        right=right,
        inferred={k: float(z.mid) for k, z in fit.items()},
        visit=ports,
        local={k: float(z.mid) for k, z in cut.items()},
        turns=float((residual / (2 * IV.pi)).mid),
    )


def read(mounted=False):
    chart = step.wire(mounted)
    layers = chart["layers"]
    cases = [
        trial(layers, u, step.G, i)
        for u, i in ((1, 45), (2, 65), (0, 45), (-1, 45), (17, 45))
    ]
    changed = trial(layers, 1, np.pi / 6, 45)
    start, test = cases[:2]
    fit = decode(start["left"], start["right"])
    bounds = decode(start["left"], start["right"], ERROR)
    ratio = test["right"][1] / test["right"][0]
    predicted = float(predict(fit, test["left"]).mid)
    assert abs(predicted - ratio) < 1e-11
    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        archive_sha256=chart["archive_sha256"],
        ends=[step.SITES[:3], step.SITES[-1:-4:-1]],
        cut=step.SITES[step.CUT : step.R + 1],
        counts=len(layers),
        registered=cases,
        changed_angle=changed,
        held_ratio=ratio,
        predicted=predicted,
        error=float(ERROR),
        inference_bounds={k: band(z) for k, z in bounds.items()},
        calibration_bounds={
            k: band(z) for k, z in calibrate(start["visit"], ERROR).items()
        },
        prediction_bounds=band(predict(bounds, test["left"], ERROR)),
    )


if __name__ == "__main__":
    step.cli(read, __file__)
