"""Can the calibrated scalar patch respond to the prepared null beam?

Compare the two guide readouts on a common trigger, then work backwards
from the proposed response. The resulting light and shape readings are
forecasts, never inputs to the scalar reader.
"""

import json
from math import sqrt

import numpy as np
import sympy as sp

from ...openwave.row_28 import pair_chart
from . import six_cuts as cuts
from .registration import HERE, digest

D = HERE.parents[1] / "openwave"
FILES = [
    HERE / "six_cuts.json",
    D / "row_26/two_tails.json",
    D / "row_26/harmonic_stress.json",
    D / "row_26/null_beam.json",
    D / "row_27/beam_optics.json",
]


def calibrate():
    data, tails, model, source, optics = [json.loads(f.read_bytes()) for f in FILES]
    assert digest(cuts.MANIFEST) == cuts.PIN
    for row in (data, tails, model, source, optics):
        assert row["group"] == 4077605815 and row["manifest_sha256"] == cuts.PIN
    assert model["calibration_sha256"] == digest(FILES[1])
    arm = data["panels"]["0"]
    raw = np.array(arm["input_words_and_calibration"])
    effect = pair_chart.taps(cuts.KEY, 0, 5)["24"][5]
    norm = sqrt(tails["reference_determinant"])
    rate = np.array(
        [pair_chart.prob(effect, cuts.sky.c.t.prepare(x)) for x in cuts.settings()]
    )
    # Replace the two independent six-return triggers by the two independent
    # fifth-write triggers on the same preparations. Keep the guide unchanged.
    scale = rate / norm
    gap = abs(scale - raw[:, 4:8] @ model["gain_coefficients"]).max()
    assert gap < 5e-10
    i, j = np.triu_indices(8, 1)
    factor = scale / (2 * raw[:, 8])
    w = np.array(arm["real_upper_triangle"]) * factor[i] * factor[j]
    d = np.zeros((8, 8))
    d[i, j] = d[j, i] = 1 / w
    inferred = cuts.infer(d)
    centre = float(np.dot(model["gain_coefficients"], model["point"]))
    # Take the measured rest contrast, with the other two frames held back.
    rest = next(r for r in source["arms"] if r["speed"] == 0)
    strength = -rest["profiles"][-1]["contrast"][0][1] / (2 * rest["flat_radius"] ** 2)
    rho = strength * centre**4
    assert abs(rho - optics["central_source"]) < 1e-14
    return {
        "homes": data["homes"],
        "fifth_write_hit": rate.tolist(),
        "detector_check": float(gap),
        "determinant_unit": norm,
        "reciprocal_pairs": (1 / w).tolist(),
        "curvature": float(inferred["curvature"]),
        "unused_pair": float(d[5, 6]),
        "predicted_pair": [
            float(b["held_chord_prediction"]) for b in inferred["frames"]
        ],
        "central_delay": centre,
        "contrast_strength": strength,
        "rho": rho,
    }


def verify():
    # Direct first variations in longitudinal and transverse conformal
    # coordinates. Coefficients of one unit of coupling times beam strength.
    t, x, c = sp.symbols("t x c", real=True)
    u = t**4 / 10 - x * t**3 / 4
    v = -3 * t**4 / 20 + x * t**3 / 4

    def box(f):
        return f.diff(x, 2) - f.diff(t, 2)

    def Dn(f, direction):
        return f.diff(t) + direction * f.diff(x)

    def field(a, b):
        w = -box(a) - 2 * (a.diff(t) + b.diff(t)) / t - 6 * a / t**2
        return tuple(
            sp.simplify(q)
            for q in (
                -2 * b.diff(t, 2) - 4 * a.diff(t) / t - w,
                -2 * (b.diff(t, x) + a.diff(x) / t),
                -2 * b.diff(x, 2) + w,
                -box(b) - 4 * b.diff(t) / t - 6 * a / t**2,
            )
        )

    assert field(u, v) == (t**2, -(t**2), t**2, 0)
    # Adding this vacuum solution changes the central shape but cancels
    # in the two-centre observable.
    assert field(-(t**3), t**3) == (0, 0, 0, 0)
    a = sp.Function("u")(t, x)
    b = sp.Function("v")(t, x)
    _, tx, xx, yy = field(a, b)
    assert (
        sp.simplify(
            box(b - a).diff(x) - (xx - 3 * yy).diff(x) + tx.diff(t) - 5 * tx / t
        )
        == 0
    )
    f = -(1 - c**2) * (x * t**4 / 8 - (c + 2) * t**5 / 40)
    assert sp.simplify(Dn(f, c) + (1 - c**2) * (v - u)) == 0
    # The directional label alone does not change an axial arrival.
    assert all(sp.expand(f.subs(c, k)) == 0 for k in (-1, 1))
    shape = t**2 * box(v - u) / 6
    assert sp.simplify(t * shape.diff(x) + t**4 / 2) == 0
    return {
        "longitudinal": str(u),
        "transverse": str(v),
        "cut_shift": str(f),
        "shape_at_right_angle": str(sp.factor(shape)),
    }


def make():
    common = calibrate()
    rho = common["rho"]
    # Proper separation at fixed t in background units. Equal launch angles.
    sep = 1 / 16
    return {
        "scope": "Five-write calibration on the original signs. The linear gravity equation sets conditional forecasts only.",
        "group": 4077605815,
        "manifest_sha256": cuts.PIN,
        "sha256": {f.name: digest(f) for f in FILES},
        "calibration": common,
        "per_coupling_and_strength": verify(),
        "per_coupling": {
            "opposite_ricci": 4 * rho,
            "parallel_ricci": 0,
            "shape_gradient": -rho / 2,
            "proper_gap": sep,
            "difference": -sep * rho / 2,
            "diamond_difference": rho / 8,
            "difference_divided_by_diamond_contrast": -4 * sep,
        },
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
