"""Finite incident bandwidth in the collision fringe. Fit two phases only."""

from hashlib import sha256
from pathlib import Path
import json

import numpy as np

from . import decode_passage as decoder, passage as p

ERROR = 0.0001
RADIUS = 0.001


def grid(d, width=p.WIDTH, target_order=None):
    s = 0.5 + d + width * p.RAYS
    t = 0.5 + width * p.RAYS
    prob = np.exp(-(p.RAYS**2) / 2)
    g = prob.copy()
    if target_order is not None:
        g /= p.q(target_order, t)
    w = np.outer(g, prob / p.q(1, s))
    return (s[None, :] - t[:, None]).ravel(), (w / w.sum()).ravel()


def model(ab, grid):
    d, w = grid
    r = ab[0] - ab[1] * d * d
    den = r - 1j * d
    z = w @ ((r + 1j * d) / den)
    diff = -2j * d / den**2
    return z, np.array([w @ diff, -w @ (diff * d * d)])


def fit(z, fields):
    guess = np.asarray(
        [d * zj.imag / (abs(zj) - zj.real) for d, zj in zip((0.4, 1.0), z, strict=True)]
    )
    # Start with the monochromatic fit, retaining both free parameters.
    b = (guess[0] - guess[1]) / 0.84
    ab = np.array([guess[0] + 0.16 * b, b])
    for _ in range(6):
        v, dv = map(np.asarray, zip(*(model(ab, row) for row in fields), strict=True))
        f = (v * z.conj()).imag
        jac = (dv * z.conj()[:, None]).imag
        if np.max(abs(f)) < 1e-12 and min((v * z.conj()).real) > 0.8:
            return ab, jac, f
        ab -= np.linalg.solve(jac, f)
    raise ValueError("Unresolved phase branch")


def enclosure(center, jac, residual, fields):
    # Sup-norm derivative bounds on the parameter square. Absolute errors on
    # each probe probability are independent, without a shared phase error.
    err = 2 * np.sqrt(2) * ERROR
    lookup = []
    for d, w in fields:
        u = 1 + d * d
        r = abs(center[0] - center[1] * d * d)
        stamp = np.hypot(np.maximum(0, r - RADIUS * u), d)
        first = w @ (2 * abs(d) * u / stamp**2)
        second = w @ (4 * abs(d) * u**2 / stamp**3)
        lookup.append((first, second))
    g, h = np.max(lookup, axis=0)
    inv = np.linalg.norm(np.linalg.inv(jac), np.inf)
    contraction = inv * (RADIUS * h + err * g)
    if contraction >= 1:
        raise ValueError("No local inversion bound")
    radius = inv * (err + max(abs(residual))) / (1 - contraction)
    if radius >= RADIUS or g * RADIUS + err > 0.1:
        raise ValueError("No local fit guarantee")
    return dict(
        gradient=float(g),
        hessian=float(h),
        inverse=float(inv),
        contraction=float(contraction),
        radius=float(radius),
        phase_interval=[float(4 * np.arctan(center[1] + e * radius)) for e in (-1, 1)],
    )


def calibrate(train):
    inputs = np.array([decoder.angular(r["fringe"]) for r in train])
    keys = [r["d"] for r in train]
    if keys != [0.4, 1.0]:
        raise ValueError("Training requires the two nominated settings")
    fields = [grid(d) for d in keys]
    ab, jac, residual = fit(inputs, fields)
    a, b = ab
    weighted = fit(inputs, [grid(d, target_order=1 / b) for d in keys])[0]
    bounds = enclosure(ab, jac, residual, fields)
    return dict(
        intercept=float(a),
        slope=float(-b),
        order=float(1 / b),
        angle=float(4 * np.arctan(b)),
        weighted_angle=float(4 * np.arctan(weighted[1])),
        uncertainty=bounds,
    )


def forecast(result, d):
    z = model([result["intercept"], -result["slope"]], grid(d))[0]
    return [float(z.real), float(z.imag)]


def read(mounted=False):
    wire = p.step.wire(mounted)
    raw = Path(p.__file__).with_suffix(".json").read_bytes()
    receipt = json.loads(raw)
    assert receipt["manifest_sha256"] == wire["manifest_sha256"]
    bank = {
        r["d"]: r for r in receipt["trials"] if r["target_size"] == 2 and not r["split"]
    }
    result = calibrate([bank[0.4], bank[1.0]])
    checks = []
    for d in (0.7, 0.58, 0.86):
        z = forecast(result, d)
        obs = decoder.angular(bank[d]["fringe"])
        error = abs(obs - complex(*z))
        checks.append(dict(d=d, expected=z, measured=[obs.real, obs.imag], error=error))
    return dict(
        source=sha256(raw).hexdigest(),
        manifest=receipt["manifest_sha256"],
        fit=result,
        checks=checks,
        # Direct forward prediction for the specified compact launch.
        source_errors=[
            dict(
                d=d,
                error=float(
                    abs(
                        model((3 / 8, 1 / 2), grid(d))[0]
                        - decoder.angular(bank[d]["fringe"])
                    )
                ),
            )
            for d in sorted(bank)
        ],
    )


if __name__ == "__main__":
    p.cli(read, __file__)
