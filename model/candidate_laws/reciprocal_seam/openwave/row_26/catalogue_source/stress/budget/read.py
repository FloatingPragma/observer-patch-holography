"""Finite signed-contact receiver and an independent frozen history decoder."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from scipy.special import ndtr

from ..blank import response as r

HERE = Path(__file__).resolve().parent
COUNT = 2**15
UNITS = 204


def source(x, means=None):
    if means is None:
        means, _, _ = r.inputs()
    # Retain the parked copies and distinguish a serviced idle from a parked idle.
    yield 0, 1 - r.EPS, Q(0)
    for i, t in enumerate(x):
        a, b = means[2 * i : 2 * i + 2]
        yield a, r.EPS / 6, Q(-t)
        yield a, r.EPS / 12, Q(t, 2)
        yield b, r.EPS / 12, Q(t, 2)


def reference(x, means=None):
    means, p, d = zip(*source(x, means), strict=True)
    assert sum(p) == 1 and sum(d) == 0
    assert all(
        sum(v for v, w in zip(d, p, strict=True) if w == weight) == 0 for weight in p
    )
    # p is unconditional. d is dp/dt divided by the common active fraction.
    assert all((UNITS * u).denominator == 1 for u in means)
    return (
        np.array([int(u * UNITS) for u in means]),
        np.array(p, float),
        np.array(d, float),
    )


def folded(variance):
    # Reflection avoids subtracting nearly equal probabilities in the far tail.
    t = np.arange(COUNT // 2 + 1) / (UNITS * np.sqrt(variance))
    a = -np.diff(ndtr(-t))
    half = t[-1]
    a += np.diff(ndtr(t - 2 * half))
    return np.r_[a[::-1], a]


def evaluate(variance, x, means=None):
    shifts, p, d = reference(x, means)
    blank = folded(variance)
    assert np.all(blank > 0) and abs(blank.sum() - 1) < 1e-14
    likelihood = np.array([np.roll(blank, j) for j in shifts])
    marginal = p @ likelihood
    decoder = (p[:, None] * likelihood) / marginal
    # Read the voltage channel and the held history scores independently.
    h = (d @ likelihood) @ (-np.log(marginal))
    conditional = d @ np.sum(likelihood * (-np.log(decoder)), axis=1)
    assert abs(h + conditional) < 1e-12
    shuffled = d @ (-np.log(p))
    assert abs(shuffled) < 1e-13
    hit = Q(r.response(*r.inputs()[:2], x)["work"])
    limit = (18 if means is None else 2 / 5) * float(hit) / variance
    assert abs(h - limit) < 0.00011
    return dict(
        variance=variance,
        readout=round(float(h), 11),
        decoder=round(float(conditional), 11),
        independent_decoder=0,
        blank_prediction=round(limit, 11),
    )


def run():
    other = (r.HERE / "readings.json").read_bytes()
    calibrated = json.loads(other)
    assert json.loads(json.dumps(r.run())) == calibrated
    result = {}
    assert COUNT // 2 > 80 * UNITS
    for label, rule in calibrated["slopes_per_active_fraction"].items():
        x = rule["x"]
        width = sum(map(abs, x)) * Q(1, UNITS**2 * 3**2 * 8)
        error = Q(rule["error"]) + width + Q(1, 10**80)
        assert error < Q(11, 100000)
        result[label] = dict(
            x=x,
            uniform_error_per_active=str(error),
            examples=[evaluate(s, x) for s in [6, 8, 10]],
        )
    return dict(
        manifest_sha256=r.PIN,
        reference_sha256=sha256(other).hexdigest(),
        bin_width=str(Q(1, UNITS)),
        bins=COUNT,
        active=str(r.EPS),
        directions=result,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep checks enabled")
    print(json.dumps(run(), indent=2))
