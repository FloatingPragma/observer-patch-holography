"""A null-cone modular comparison from the deposited v4 guide responses.

No optical response is used. The cuts, vacuum modular law and conversion
to angular area are hypotheses. Only the source side is evaluated here.
"""

import json
from math import pi

import numpy as np

from ...openwave.row_26 import null_beam as pulse
from . import beam_patch as source
from .registration import HERE, digest
from .six_cuts import MANIFEST, PIN

W = np.array([1, -2, 1])
ANGLES = (1.0, 4095 / 4096, 1023 / 1024)
GRID = HERE / "crossed_beams.json"


def cap(sign, c):
    """Normalize by the background solid angle. c=1 means a single ray."""
    if c == 1:
        yield 1.0, np.array([sign, 0.0, 0.0])
        return
    a, w = np.polynomial.legendre.leggauss(3)
    for mu, wt in zip(1 - (1 - c) * (1 - a) / 2, w, strict=True):
        r = np.sqrt(1 - mu**2)
        for angle in 2 * pi * np.arange(5) / 5:
            yield wt / 10, np.array([sign * mu, r * np.cos(angle), r * np.sin(angle)])


def tent(f, a, h):
    """Integrate the local modular weight using quadratic launch profiles.

    Around a, fit f=A+Bz+Cz². The affine null derivative is taken
    along the flat generator. Sum the signed canonical and improvement
    terms before integration. The latter vanish on the prepared beam.
    """
    A = f[1]
    B = (f[2] - f[0]) / (2 * h)
    C = (f[2] + f[0] - 2 * A) / (2 * h * h)

    def pair(x, y):
        return float((x * pulse.SIGN) @ y)

    stress = np.array([pair(B, B), 4 * pair(B, C), 4 * pair(C, C)])
    diag = np.array(
        [
            pair(A, A),
            2 * pair(A, B),
            pair(B, B) + 2 * pair(A, C),
            2 * pair(B, C),
            pair(C, C),
        ]
    )
    imp = -diag[2:] * np.array([2, 6, 12]) / 6
    # Integrals of z^i (a+z)^3 (h-|z|) dz over |z|<h.
    moments = np.array(
        [
            a**3 * h**2 + a * h**4 / 2,
            a * a * h**4 / 2 + h**6 / 15,
            a**3 * h**4 / 6 + a * h**6 / 5,
        ]
    )
    return 2 * pi * (stress + imp) @ moments, float(abs(diag) @ h ** np.arange(5))


def settings(frame, point, star, a, h, sign, n):
    # Each of the six central lines has its own apex at t=0.
    offset = -sign * (2 * a - star)
    spatial = (a + h * np.arange(-1, 2))[:, None] * n
    spatial[:, 0] += offset
    dt = a - star + h * np.arange(-1, 2)
    return point + np.column_stack((dt, spatial)) @ frame


def compare(model, grid, nsteps, c, probe=False):
    point = np.array(model["point"])
    frame = np.array(model["flat_frame"])
    gain = np.array(model["gain_coefficients"])
    star = float(gain @ point)
    h = star / 8
    assert abs(h - grid["spacing"]) < 1e-14
    tape = np.array(model["sweeps_0_to_4_XY"])
    response = 2 * pulse.GUIDE.ordered(tape).imag
    assert np.allclose(response, model["h"], rtol=0, atol=1e-15)
    lines = np.zeros((2, 3))
    residual = 0
    reach = 0
    for k, sign in enumerate((1, -1)):
        for j, a in enumerate(star + h * np.arange(-1, 2)):
            for weight, direction in cap(sign, c):
                coords = settings(frame, point, star, a, h, sign, direction)
                if c == 1:
                    gridpoints = np.array(grid["settings"])
                    check = gridpoints[:, j] if k == 0 else gridpoints[j]
                    assert np.max(abs(coords - check)) < 1e-13
                extent = abs(coords[:, 0] - 0.5) + np.linalg.norm(coords[:, 1:], axis=1)
                reach = max(reach, float(extent.max()))
                f = np.array(
                    [
                        pulse.displacement(gain, frame[1, 1:], response, nsteps, z)
                        for z in coords
                    ]
                )
                if probe:
                    # Change only the first of three displacement waveforms,
                    # adding y(t-x) in the same local coordinates.
                    local = (coords - point) @ np.linalg.inv(frame)
                    f[:, 0] += 20 * local[:, 2] * (star + local[:, 0] - local[:, 1])
                cost, err = tent(f, a, h)
                residual = max(residual, err)
                lines[k, j] += weight * cost
    contrast = float((lines[0] - lines[1]) @ W / star)
    return {
        "plus": lines[0].tolist(),
        "minus": lines[1].tolist(),
        "weighted_modular": contrast,
        "coincidence_bound": residual,
        "max_sample_delay_offset": reach,
    }


def noise(h, star, e):
    # Lagrange value, first derivative and second derivative errors.
    A, B, C = 1.25 * e, 5 * e / h, 4 * e / h**2
    err = 2 * B * (4 + B) + 4 * A + (1 + A) * C
    a = star + np.arange(-1, 2) * h
    return float(err * 4 * pi * (abs(W) @ (a**3 * h**2 + a * h**4 / 2)) / star)


def reversal():
    # Possible upper-bound deficits on two separately prepared arms.
    # Exact saturation at zero does not force a stationary contrast.
    out = []
    for s in (1 / 16, 1 / 64, 1 / 256):
        a, b = -3 * s, -s
        low = 0.25 * a + 0.75 * b
        high = 0.75 * a + 0.25 * b
        out.append(
            {
                "drive": s,
                "secants": [low, (a + b) / 2, high],
                "slope_per_drive": 2 * (high - low) / s,
            }
        )
    return out


def make():
    receipt = json.loads(MANIFEST.read_bytes())
    grid = json.loads(GRID.read_bytes())
    model = json.loads(source.FILES[2].read_bytes())
    prior = json.loads(source.FILES[3].read_bytes())
    assert (
        digest(MANIFEST)
        == grid["manifest_sha256"]
        == prior["manifest_sha256"]
        == model["manifest_sha256"]
        == PIN
    )
    assert grid["group"] == model["group"] == prior["group"] == 4077605815
    assert model["calibration_sha256"] == digest(source.FILES[1])
    assert grid["beam_sha256"] == digest(HERE / "beam_patch.json")
    arm = next(m for m in prior["arms"] if m["speed"] == 0)
    strength = -arm["profiles"][-1]["contrast"][0][1] / (2 * arm["flat_radius"] ** 2)
    h = grid["spacing"]
    target = -48 * pi * strength * h**4
    rows = []
    for c in ANGLES:
        local = compare(model, grid, 2048, c)
        expected = target * (1 + c) / 2
        assert abs(local["weighted_modular"] - expected) < 1e-11
        assert local["coincidence_bound"] < 1e-11
        rows.append(dict(cosine=c, forecast_from_rest=expected, **local))
    # Entire aperture stays inside the registered pulse plateau,
    # including the half grid step, interpolation and guide stencil.
    width = np.sqrt(2 * (1 - min(ANGLES)))
    drift = np.linalg.norm(np.array(model["flat_frame"])[1:, 0]) + np.linalg.norm(
        np.array(model["flat_frame"])[1:, 1:], 2
    )
    bound = grid["reach"] + max(map(max, grid["times"])) * width * drift + 5.5 / 2048
    assert bound < 0.25
    changed = [compare(model, grid, 2048, c, True) for c in [1, min(ANGLES)]]
    assert abs(changed[0]["weighted_modular"] - rows[0]["weighted_modular"]) < 1e-12
    assert abs(changed[1]["weighted_modular"] - rows[-1]["weighted_modular"]) > 1e-7
    return {
        "scope": "Source on prepared guide comparisons. Cone modular weight supplied. No measured optical response.",
        **{name: receipt[name] for name in ("run", "release", "seed")},
        "manifest_sha256": PIN,
        "group": model["group"],
        "input_sha256": {p.name: digest(p) for p in [GRID, *source.FILES[1:4]]},
        "spacing": h,
        "sweeps_per_delay": 2048,
        "aperture_domain_bound": float(bound),
        "cuts": rows,
        "profile_error_1e_minus_6": noise(h, grid["central_delay"], 1e-6),
        "midpoint_control": reversal(),
        "changed_waveform_control": changed,
        "required_eta_times_B": -rows[0]["weighted_modular"],
        "fixed_ruler_balance_residual": rows[0]["weighted_modular"],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
