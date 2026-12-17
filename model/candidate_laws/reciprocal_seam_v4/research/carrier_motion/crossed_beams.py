"""Six initially parallel pencils on the fifth-write calibration.

This is a prediction per unit coupling for the recorded source contrast.
The apparatus has no recorded light or volume response. In particular
the integrals below test the implication, never supply the premise.
"""

import json

import numpy as np
from scipy.integrate import quad

from . import beam_patch as beam
from .registration import HERE, digest
from .six_cuts import MANIFEST, PIN

W = np.array([1, -2, 1])
OFFSETS = np.arange(-1, 2)


def grid(t, h):
    i, j = np.meshgrid(OFFSETS, OFFSETS, indexing="ij")
    return t + (i + j) * h, (i - j) * h


def combination(t, plus, minus):
    return float(W @ ((t / t[1, 1]) * (plus - minus)) @ W)


def parallel(t, ricci):
    # Initial Jacobi matrix I with zero derivative, affine parameter
    # -1/t. Use the linearized determinant for a parallel pencil.
    first = t[0]

    def answer(last):
        def integrand(a):
            u = -1 / a
            return (a + 1 / last) * u**4 * ricci(u)

        return quad(integrand, -1 / first, -1 / last, epsabs=1e-14)[0]

    return np.array([answer(z) for z in t])


def controls(t):
    # Arbitrary common change of local area units. Each pencil also
    # admits an independent offset and drift in affine parameter.
    rng = np.random.default_rng(2026121561)
    common = rng.normal(size=(3, 3))
    a, b, c, d = rng.normal(size=(4, 3))
    plus = common + a + b / t
    minus = common + c[:, None] + d[:, None] / t
    null = combination(t, plus, minus)
    assert abs(null) < 1e-13
    plus[1, 1] += 0.01
    changed = combination(t, plus, minus)
    assert abs(changed - 0.04) < 1e-13
    return {"common_area": null, "one_sided": changed}


def make():
    p = HERE / "beam_patch.json"
    raw = json.loads(p.read_bytes())
    assert digest(MANIFEST) == PIN == raw["manifest_sha256"]
    assert raw["sha256"] == {s.name: digest(s) for s in beam.FILES}
    cal = json.loads(beam.FILES[2].read_bytes())
    source = json.loads(beam.FILES[3].read_bytes())
    assert cal["group"] == source["group"] == raw["group"]
    rest = next(arm for arm in source["arms"] if not arm["speed"])
    strength = -rest["profiles"][-1]["contrast"][0][1] / (2 * rest["flat_radius"] ** 2)
    gain = np.array(cal["gain_coefficients"])
    star = float(gain @ cal["point"])
    h = star / 8
    t, x = grid(star, h)
    frame = np.array(cal["flat_frame"])
    delta = (t - star)[:, :, None] * frame[0] + x[:, :, None] * frame[1]
    assert np.max(abs(delta @ gain - (t - star))) < 1e-12
    reach = np.max(abs(delta[:, :, 0]) + np.linalg.norm(delta[:, :, 1:], axis=-1))
    assert reach < 0.25
    plus = np.stack([parallel(col, lambda u: 0) for col in t.T], axis=1)
    minus = np.stack([parallel(row, lambda u: 4 * strength * u**2) for row in t])
    b = combination(t, plus, minus)
    rho = star**4 * strength
    assert abs(b - 24 * strength * h**4) < 1e-14
    c = rho / 8
    assert abs(c - raw["per_coupling"]["diamond_difference"]) < 1e-13
    return {
        "scope": "Conditional first variations per unit coupling. Optical and volume responses are predictions.",
        "manifest_sha256": PIN,
        "group": raw["group"],
        "beam_sha256": digest(p),
        "central_delay": star,
        "spacing": h,
        "reach": reach,
        "rho": rho,
        "settings": (delta + cal["point"]).tolist(),
        "times": t.tolist(),
        "positions": x.tolist(),
        "weights": (np.outer(W, W) * t / star).tolist(),
        "log_area_plus": plus.tolist(),
        "log_area_minus": minus.tolist(),
        "predicted_contrast": b,
        "volume_difference": c,
        "ratio": b / c,
        "controls": controls(t),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
