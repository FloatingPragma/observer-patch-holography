"""Three common cuts of a displaced ball, normalized by its angular aperture."""

import json
from math import asin, cos, pi, sqrt
from pathlib import Path

import numpy as np

from ..scatter import path, phase, radii
from ..sky import sky
from . import experiment, panel

ETA = np.diag([-1.0, 1, 1, 1, 1])
SOUTH = np.eye(5)[-1]
C = 16 / (3 * pi)


def response(x, p):
    """Ambient representative of the intrinsic tensor in units of C."""
    d = p @ ETA @ p
    b = p @ x
    s = x[-1]
    lower = ETA @ x
    g = ETA - np.outer(lower, lower)
    q = p - b * lower
    e = SOUTH - s * lower
    cross = np.outer(e, q)
    return s * np.outer(q, q) + b * (cross + cross.T) + s * (6 * b**2 - d) * g


def divergence(x, p):
    """Ambient complex-step derivative, pulled back and contracted intrinsically."""
    h = 1e-20
    deriv = np.array([response(x + 1j * h * a, p).imag / h for a in np.eye(5)])
    one = np.einsum("ij,ijk->k", ETA - np.outer(x, x), deriv)
    return one - (one @ x) * (ETA @ x)


def pilot():
    """An actual odd DB pilot in the transverse plane, with both orientations."""
    xturn = path.move(0, 2) + path.move(1, 3)
    zturn = path.phase(2) + path.phase(3)
    plus = np.array([0.0, 0.5, 0.5])
    for name, sign in (("plus", 1), ("minus", -1)):
        word = radii.BALANCED[name] + xturn * 3 + zturn * 3
        state = phase.raw(word) @ path.BASIS[:, :2]
        for target, axis in zip(sign * plus, sky.AXES, strict=True):
            p = abs(phase.raw(path.analyze(axis)) @ state) ** 2
            np.testing.assert_allclose(
                p[:4].sum(0) - p[4:].sum(0), target, atol=1e-12, rtol=0
            )
    return plus


def contrast(x, sine, v, w, green):
    """Single displaced ball. Keep the dipole noise even though its mean vanishes."""
    pos, neg = panel.probe(np.stack([x, -x]), v, w, green) / float(panel.ATTENUATION)
    even = (pos + neg) / 2
    odd = (pos - neg) / 2
    return (24 * even + 10 * odd / sqrt(1 - sine**2)) / C


def area_integral(x, sine, v, w, green):
    """Direct variation of the rim and enclosed volume on the first ball."""
    a = asin(sine)
    s = sqrt(1 - x @ x)
    center = np.r_[x, s]
    basis = np.column_stack([np.eye(3) - np.outer(x, x) / (1 + s), -x])
    tips = np.vstack([basis, -basis])
    roots, weights = np.polynomial.legendre.leggauss(16)
    theta = np.r_[a * (1 + roots) / 2, a]
    rays = np.cos(theta)[:, None, None] * center + np.sin(theta)[:, None, None] * tips
    rays = rays.reshape(-1, 4)
    assert np.min(rays[:, -1]) > 0
    full = panel.probe(rays[:, :3], v, w, green) * rays[:, 3, None]
    means = full.reshape(len(theta), 6, len(v)).mean(axis=1)
    bulk = (weights * np.sin(theta[:-1]) ** 2) @ means[:-1] * a / 2
    fixed_volume = 3 * cos(a) / sine * bulk - sine**2 * means[-1]
    return fixed_volume * 30 / (C * s * cos(a) * sine**4 * float(panel.ATTENUATION))


def check():
    receipt = json.loads(Path(__file__).with_name("receipt.json").read_text())
    assert receipt["manifest"] == sky.registration()["manifest"]
    x = pilot()
    v, w, _ = panel.design()
    green = panel.visit(v, w)
    coefs = []
    for sine in (1 / 8, 1 / 16):
        coeff = contrast(x, sine, v, w, green)
        coefs.append(coeff)
        numerical = area_integral(x, sine, v, w, green)
        np.testing.assert_allclose(numerical, coeff, atol=3e-11, rtol=0)
    s = sqrt(1 - x @ x)
    event = np.r_[0, x, s]
    result = {}
    for name, u in (("ray", [0.6, 0.8, 0]), ("mixture", [0, 0, 0])):
        fields = []
        p = np.array([1, *u, 0])
        frames = receipt[name]["frames"][:3]
        for frame, f in zip(frames, panel.settings()[:3], strict=True):
            assert frame["normal"] == list(map(str, f.normal))
            n = np.r_[np.array(f.normal, float), 0.0]
            assert abs(n @ ETA @ event) < 1e-14
            predicted = n @ response(event, p) @ n / s
            gain = float(f.gain)
            _, signs = panel.observe(f, name == "mixture")
            signed = (v @ (signs / gain)) ** 2
            copies = frame["trials_per_cell"]
            slope = experiment.slope(np.array(frame["second_bank"]), copies, gain)
            for coeff in coefs:
                assert abs(predicted - coeff @ (w @ signed - signed)) < 2e-12
                observed = coeff @ slope
                width = experiment.bound(f, coeff, copies)
                assert abs(predicted - observed) < width
                fields.append((float(observed), float(width), float(predicted)))
        result[name] = fields
    return result


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
