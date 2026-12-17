"""Received-tag gates and one radial selector. No new guide simulation.

The source and the dark return control come from the same released-pulse
protocol. All geometric responses below are conditional apparatus tests.
"""

import json
from hashlib import sha256
from math import atanh, exp, log, sinh, sqrt, tanh
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from ...openwave.row_26 import three_deadlines as td

INNER, HOME, OUTER = 1 / 4, 3 / 8, 1 / 2
Z = 0.01
RIMS = HOME, OUTER
ROWS = Path(td.__file__).parent


def q(r):
    return sqrt(1 - r * r)


def c(r):
    return 1 / (r * (1 - r * r))


def radial(r):
    """Coefficients for (U,S,A) in the signed displayed radar address."""
    x = atanh(r) - atanh(HOME)
    return np.array(
        [2 * log(r * q(HOME) / (HOME * q(r))), -x, 1 / q(r) ** 2 - 1 / q(HOME) ** 2]
    )


def column(r, z):
    """Elementary antiderivative of the received-window price."""
    a = tanh(z)
    return 4 / r - 4 * atanh(a / r) / a


def gates(r):
    """Rows mapping (U,S) to log slopes of second/first and third/first."""
    cols = np.array([[column(r, j * Z), 2 * j * Z / tanh(j * Z)] for j in (1, 2, 3)])
    return cols[1:] - cols[0]


def fit(x_home, x_outer, y_inner):
    """Two contrasts and a single half-trip. Nothing from the third windows."""
    h, b = gates(HOME)[0]
    k = gates(OUTER)[0, 0]
    u = (x_home - x_outer) / (h - k)
    s = (x_home - h * u) / b
    ell, neg_x, f = radial(INNER)
    a = (y_inner - u * ell - s * neg_x) / f
    return np.array([u, s, a])


def fractional(r):
    terms = radial(r)
    return terms / (-terms[1])


def ratio_fit(inter_rim, ratio):
    """Use only two differences with no clock column."""
    l, _, f = fractional(OUTER) - fractional(INNER)
    u = inter_rim / (gates(HOME)[0, 0] - gates(OUTER)[0, 0])
    a = (ratio - l * u) / f
    return np.array([a, 2 * u - a])


def volume(a, b):
    return (1 / q(OUTER) - 1 / q(INNER)) * (a + (b - a) * q(INNER) * q(OUTER))


def displayed(r, a, b, d):
    """Independent path integral including fractional emitter drift d."""

    def drift(y):
        mass = b + (a - b) * y**2
        return (mass * c(y) - a * (c(HOME) - c(y)) + d) / q(y) ** 2

    return quad(drift, HOME, r)[0]


def selection(a, b):
    """mark_volume score density at a fixed radar address plus moving limits."""

    def edge(r):
        return r * r * q(r) * displayed(r, a, b, 0.0)

    def density(r):
        j = displayed(r, a, b, 0.0)
        z = a * (c(HOME) - c(r)) + r * j
        g = 2 * (a * (c(HOME) - c(r)) + j / r)
        return r * r / q(r) * (3 * z - g)

    frozen = quad(density, INNER, OUTER)[0]
    return {
        "frozen": frozen,
        "endpoints": edge(OUTER) - edge(INNER),
        "selected": frozen + edge(OUTER) - edge(INNER),
    }


def log_slopes(r, a, b, d, eff):
    """Proper-window law, followed by the actual received spacing."""
    prob = td.probabilities(r, Z)
    n = a * (c(HOME) - c(r))
    out = []
    for j, p in enumerate(prob, 1):
        w = j * Z / tanh(j * Z)
        out.append(
            (a + b) * td.forecast(r, j * Z) / (2 * p)
            + (a - b) * c(r) * (w - 1)
            + 2 * w * (n - d)
            + eff
        )
    return np.array(out)


def compare(rates, inner, outer):
    x, y = (row[1:] - row[0] for row in rates)
    u, s, a = fit(x[0], y[0], inner)
    b = 2 * u - a
    predicted = np.array(
        [*(gates(r)[1] @ [u, s] for r in RIMS), radial(OUTER) @ [u, s, a]]
    )
    actual = np.array([x[1], y[1], outer])
    ratio = inner / radial(INNER)[1] - outer / radial(OUTER)[1]
    return {
        "input": [x[0], y[0], inner],
        "alternate_two_differences": [x[0] - y[0], ratio],
        "alternate_A_B": ratio_fit(x[0] - y[0], ratio).tolist(),
        "solution_A_B_d": [a, b, a * c(HOME) - s],
        "held_X3_home_X3_outer_Y_outer": actual.tolist(),
        "forecast": predicted.tolist(),
        "observed_minus_forecast": (actual - predicted).tolist(),
        "conditional_volume_over_4pi": volume(a, b),
        "conditional_release_strength": [
            a + 2 * (b - a) * r * r for r in (INNER, HOME, OUTER)
        ],
    }


def synthetic(a, b, d):
    eff = [0.034, -0.15]
    rates = [log_slopes(r, a, b, d, g) for r, g in zip(RIMS, eff, strict=True)]
    return dict(
        prepared_A_B_d=[a, b, d],
        efficiency_slopes=eff,
        **compare(rates, displayed(INNER, a, b, d), displayed(OUTER, a, b, d)),
        volume_selection=selection(a, b),
    )


def translations(sky, energy):
    """Read fixed-label source comparisons and check the domain path by path."""
    data = []
    for jump in (-30, 30):
        centre = 360 + jump
        bins = [centre + i for i in range(-12, 13)]
        assert [centre - j for j in bins] == list(range(12, -13, -1))
        estimates = [
            x["marked"]["calibrated"] * x["radius"]
            for x in sky["translated"]
            if x["shift"] == jump / 960
            and x["N"] == 960
            and x["width"] == 1 / 80
            and x["epoch"] == 0.5
        ]
        truth = energy * (1 + 2 * jump / 960)
        assert len(estimates) == 5 and max(abs(e - truth) for e in estimates) < 1e-8
        data.append(
            {
                "centre": centre,
                "measured_at_five_radii": estimates,
                "source_prediction": truth,
                "conditional_equal_eta_one": synthetic(truth / 4, truth / 4, 0.13)[
                    "alternate_two_differences"
                ],
            }
        )
    assert min(td.lowest(r, 3 * Z) for r in RIMS) > 0.37
    chosen = {}
    for tag, start, finish, low, high in (
        ("received_tags", -0.195, -0.195 - radial(OUTER)[1] + 16 * Z, 0.37, OUTER),
        ("outer", -0.195, -0.195 - 2 * radial(OUTER)[1], HOME, OUTER),
        ("inner", -0.16, -0.16 + 2 * radial(INNER)[1], INNER, HOME),
    ):
        minus = [0.5 * exp(start - atanh(high)), 0.5 * exp(finish - atanh(low))]
        plus = [0.5 * exp(start + atanh(low)), 0.5 * exp(finish + atanh(high))]
        assert 0.01 < minus[0] < minus[1] < 0.5 - 1 / 32 - 1 / 80
        assert 0.5 + 1 / 32 + 1 / 80 < plus[0] < plus[1] < 0.99
        chosen[tag] = {
            "start": start,
            "end": finish,
            "low": low,
            "high": high,
            "m_minus_abs_X": minus,
            "m_plus_abs_X": plus,
        }
    return {
        "arms": data,
        "translated_lag_range": [-12, 12],
        "conditional_blank_paths": chosen,
    }


def receipt():
    paths = [ROWS / name for name in ("sky_clock.json", "mark_returns.json")]
    sky, guide = (json.loads(p.read_text()) for p in paths)
    w = guide["width"]
    rows = [
        x
        for x in sky["observations"]
        if x["N"] == 960
        and x["epoch"] == 0.5
        and x["width"] == w
        and x["shift"] == 0
        and x["radius"] in RIMS
    ]
    energy = guide["weight_one_E"]
    assert len(rows) == 2 and all(
        abs(x["radius"] * x["marked"]["calibrated"] - energy) < 1e-8 for x in rows
    )
    assert (guide["sender"], guide["centre"], w) == (1545, 360, 1 / 80)
    monitors = {m["monitor"]: m for m in guide["monitors"]}
    prompt = np.array(monitors["corrected prompt"]["slope"])
    branch = 16 * monitors["corrected plus nearest at five"]["slope"][1]

    def dark(z):
        return np.array([0.0, *(branch * (sinh(z) / sinh(j * z)) ** 2 for j in (2, 3))])

    ref = monitors["hyperbolic lottery plus nearest at five"]
    np.testing.assert_allclose(
        dark(2 / 75),
        np.array(ref["slope"]) / np.array(ref["blank"], float),
        atol=1e-15,
        rtol=0,
    )
    spread = 2 * round(960 * w)
    pulse = [1542 - spread, 1545 + spread]
    distant = [1641 - 11, 1641 + 12]
    assert pulse[-1] < distant[0] and distant[-1] < 3088
    blank = np.zeros(3)
    delta = 0.4
    gain_residual = max(
        abs(log_slopes(r, delta, -delta, delta * c(HOME), 2 * delta * c(r))).max()
        for r in RIMS
    )
    transform = np.array([fit(*v) for v in np.eye(3)]).T
    strength = energy / 4
    return {
        "inputs": {p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
        "source": {
            "N": 960,
            "mark_width": w,
            "E_per_unit_load": energy,
            "signed_estimates": [
                [x["radius"], x["radius"] * x["marked"]["calibrated"]] for x in rows
            ],
        },
        "translated_source": translations(sky, energy),
        "guide_control_only": {
            "pulse_bound_D": pulse,
            "other_cone_D": distant,
            "scope": "Reweighted guide readouts used as mock rims. No measured areal anchors.",
            "nearest_excess": branch,
            "reenacted_blank_scales": [(q(r) * sinh(4 * Z) / r) ** 2 for r in RIMS],
            "third_to_second_guide": dark(Z)[2] / dark(Z)[1],
            "third_to_second_geometry": (gates(HOME)[1, 0] - gates(OUTER)[1, 0])
            / (gates(HOME)[0, 0] - gates(OUTER)[0, 0]),
            "prompt": compare([prompt, blank], 0.0, 0.0),
            "nearest_added": compare([dark(Z), blank], 0.0, 0.0),
        },
        "conditional_design": {
            "z": Z,
            "last_blank_tag_and_reply": -0.195 - radial(OUTER)[1] + 16 * Z,
            "last_blank_radial": -0.195 - 2 * radial(OUTER)[1],
            "H_b": [gates(r).tolist() for r in RIMS],
            "radial_rows": [radial(r).tolist() for r in (INNER, OUTER)],
            "ratio_row": (fractional(OUTER) - fractional(INNER)).tolist(),
            "alternate_error_gains_A_B": np.abs([ratio_fit(*v) for v in np.eye(2)])
            .sum(axis=0)
            .tolist(),
            "max_error_gains_U_S_A": np.abs(transform).sum(axis=1).tolist(),
            "max_residual_gains": (
                1
                + np.abs(
                    np.array(
                        [[*gates(r)[1], 0.0] for r in RIMS] + [radial(OUTER).tolist()]
                    )
                    @ transform
                ).sum(axis=1)
            ).tolist(),
            "hidden_change": {
                "max_log_rate_slope": gain_residual,
                "inner": displayed(INNER, delta, -delta, delta * c(HOME)),
                "volume_over_4pi": volume(delta, -delta),
            },
            "equal_eta_one_supplied": synthetic(strength, strength, 0.13),
            "unequal_supplied": synthetic(0.43, -0.2, -0.02),
        },
    }


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2, allow_nan=False))
