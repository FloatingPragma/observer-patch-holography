"""Independent D pair signs predict the nuisance term in a return centroid.

Consumes ideal guide readings. No interaction, display delay or metric is
added to the law. Delayed and attenuated displays are analytical controls.
"""

import json
from hashlib import sha256
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ...openwave.row_26 import mark_returns as replies
from . import beam_rim as shell

HERE = Path(__file__).parent
SOURCE = Path(replies.__file__).parent / "sky_clock.json"
RAW = HERE / "beam_tag_returns.json"
PIN = "9e5eb9406d0260adf51b4caa0dc48326399a65bafced7bdff1cec857c3903942"
CLOCK = (330, 360, 361, 391)
PROMPT = 1 / 64
MENU = {
    "early": (1, 0, 0),
    "central": (0, 1, 0),
    "late": (0, 0, 1),
    "balanced": (0.5, 0, 0.5),
    "mixed": (0.125, 0.25, 0.625),
}


def phase(record):
    """Relative complex transfer, common emitter and reader gains drop out."""
    kicks = np.array(record)
    x, y = np.moveaxis((kicks[0] - kicks[1]) / 2, -1, 0)
    return -y + 1j * x


def odds(t):
    q = -t[0, 1] * t[1, 0] / (t[0, 0] * t[1, 1])
    root = np.sqrt(q)
    y = -abs(root.imag)
    tan = np.sqrt((abs(q) - y) / (1 - y))
    z = abs((tan - root) / (tan + root))
    return 2 * z / (1 + 2 * z), float(np.arctan(tan))


def echo_operator():
    """Check exact dyadic identities on every local guide column."""
    a = replies.effects(-1, True)
    np.testing.assert_array_equal(a[:2], 0)
    np.testing.assert_array_equal(a[2], PROMPT * np.eye(25))
    np.testing.assert_array_equal(a[3], a[2])
    k = a[4] - a[3]
    np.testing.assert_array_equal(k, k.conj().T)
    np.testing.assert_array_equal(k[0], 0)
    np.testing.assert_array_equal(np.rint(k * 16384), k * 16384)
    j = 2048 * k
    np.testing.assert_array_equal(j @ j @ j + 84 * j, 19 * j @ j)
    assert np.trace(j) == 19 and np.trace(j @ j) == 193
    sel = np.flatnonzero(np.any(k, axis=1))
    return sel - 1 - replies.SENDER, k[np.ix_(sel, sel)]


def signals(observed):
    """Parse ten frequencies and ninety local products on fresh copies."""
    freq = np.array(observed["two"])
    signs = np.array(observed["XX_YX"])
    rows = np.triu_indices(len(freq), 1)
    rho = np.zeros((len(freq), len(freq)), complex)
    rho[rows] = (signs[:, 0] + 1j * signs[:, 1]) / 2
    return rho + rho.conj().T + np.diag(freq)


def radar(hist, f):
    """Residual of the calibrated 3,5 template in units of D1545's writes."""
    h = np.array(hist)
    a = f / (PROMPT + f)
    mean = h @ (3 + 2 * np.arange(len(h))) / h.sum()
    delay = mean - (3 + 2 * a)
    return np.array([mean, delay, h[2] / h.sum() - a * delay / 2])


def deconvolve(hist, f):
    """Recover a finite display law in single writes, including the trailing bins.

    The caller retains all bins. Negative or nonzero excess entries are
    diagnostics and must not be clipped or discarded.
    """
    h = np.array(hist, float)
    if not 0 <= f <= 12 / 2048 or h.ndim != 1 or np.min(h) < 0 or h.sum() <= 0:
        raise ValueError("need an allowed late rate and nonempty nonnegative histogram")
    a = f / (PROMPT + f)
    d = h / h.sum()
    for j in range(len(d)):
        d[j] = (d[j] - (a * d[j - 2] if j >= 2 else 0)) / (1 - a)
    return d


def sources(sky):
    def read(row):
        return row["radius"] * row["marked"]["calibrated"]

    rows = [
        x
        for x in sky["translated"] + sky["observations"]
        if x["width"] == 1 / 80
        and x["N"] == 960
        and x["radius"] == 0.375
        and x["epoch"] == 0.5
    ]
    rows.sort(key=lambda x: x["shift"])
    assert [x["shift"] for x in rows] == [-1 / 32, 0, 1 / 32]
    assert np.ptp([x["blank"] for x in rows]) < 1e-14
    return np.array([read(x) for x in rows]), rows[1]["blank"]


def optical(empty):
    """Predictions conditional on a common canonical signal, in reference units."""
    n = 960
    a, b = 3 / 8, 5 / 8
    r = (b - a) / (b + a)
    assert r == shell.INNER
    a2, b2 = 5 / 16, 3 / 4
    r2 = (b2 - a2) / (b2 + a2)
    assert a * b == a2 * b2 and r2 == 7 / 17 and abs(log(2 * sqrt(a * b))) < 0.05
    nu = 1 / empty - 1
    zbound = 64 * n * n * a * b * nu / n**4
    optical_coefficient = shell.gates(shell.HOME)[0, 0] - shell.gates(shell.OUTER)[0, 0]
    fractional = shell.fractional(shell.OUTER) - shell.fractional(shell.INNER)

    def scenario(A, B):
        U = (A + B) / 2
        return {
            "A_B": [A, B],
            "central_Z": (1 - r * r) * (A + B) / r**3,
            "held_Z": (1 - r2 * r2) * (A + B) / r2**3,
            "inner_D": A + 2 * (B - A) * r * r,
            "outer_D": A + 2 * (B - A) * shell.OUTER**2,
            "two_rim_gate_difference": optical_coefficient * U,
            "fractional_radar_difference": fractional @ [U, 0.0, A],
            "volume_over_4pi": shell.volume(A, B),
        }

    return {
        "scope": "Conditional common geometry. Bound for N^4 equally loaded independent channels, no large run.",
        "marks": [a, b],
        "sweeps": [int(n * (t - 1 / 8)) for t in (a, b)],
        "held_marks": [a2, b2],
        "held_sweeps": [int(n * (t - 1 / 8)) for t in (a2, b2)],
        "held_radius": r2,
        "common_T": log(2 * sqrt(a * b)),
        "occupied_norm_squared": nu,
        "point_current_slope_bound": zbound,
        "outer_D_if_exact_transfer": zbound / 120,
        "gate_bound_if_exact_transfer": zbound * abs(optical_coefficient) / 120,
        "controls": [scenario(1, 1), scenario(0.4, -0.4), scenario(-0.4, 0.4)],
    }


def make():
    assert sha256(RAW.read_bytes()).hexdigest() == PIN
    data = json.loads(RAW.read_text())
    arms = [data["launches"][str(c)] for c in (330, 360, 390)]
    assert all(tuple(x["sweep"] for x in arm) == CLOCK for arm in arms)
    energy, empty = sources(json.loads(SOURCE.read_text()))
    shifts = np.stack([[phase(obs["B_kicks"]) for obs in arm] for arm in arms])
    high, low = [odds(t)[0] for t in shifts[0, [0, 3]]]
    gap = high - low
    assert gap > 0.00255
    offsets, k = echo_operator()
    sign_gain = np.triu(abs(k.real) + abs(k.imag)).sum()
    assert all(
        np.array_equal(arm[1]["source_pairs"]["offsets"], offsets) for arm in arms
    )
    signs = np.stack([signals(arm[1]["source_pairs"]) for arm in arms])
    direct = np.array([arm[1]["left"] for arm in arms])
    np.testing.assert_allclose(direct[:, :2], PROMPT, atol=1e-15, rtol=0)
    trials = {}
    for key, weights in MENU.items():
        w = np.array(weights)
        # D marks at 330 and 391 only. Keep the interior pair for verification.
        contacts = np.einsum("a,anij->nij", w, shifts)
        p, angle = np.array([odds(t) for t in contacts]).T
        asym = (p[3] - p[0]) / gap
        inferred = energy[1] * (1 + asym / 16)
        rho = np.einsum("a,aij->ij", w, signs)
        predicted = float(np.trace(k @ rho).real)
        missing_pairs = float(np.diag(k).real @ np.diag(rho).real)
        # Read the return only after forming both independent predictions.
        measured = w @ direct
        late = measured[2] - measured[1]
        base = [measured[0], late, 0.0]
        records = {}
        displays = {}
        for arm, gain, d in (
            ("registered", 1, 0),
            ("attenuated", 0.75, 0),
            ("late_display", 0.75, 0.25),
        ):
            hist = gain * np.convolve(base[:2], [1 - d, d])
            records[arm] = radar(hist, predicted).tolist()
            displays[arm] = deconvolve(
                [hist[0], 0, hist[1], 0, hist[2]], predicted
            ).tolist()
        a = late / (PROMPT + late)
        trials[key] = {
            "mixture": weights,
            "fixed_contact_odd": p.tolist(),
            "max_angle_error": float(abs(angle - pi / 4).max()),
            "late_minus_early": asym,
            "energy_forecast": inferred,
            "independent_weighted_signs": w @ energy,
            "fixed_360": {
                "source_pair_forecast": predicted,
                "diagonal_only": missing_pairs,
                "direct_late": late,
                "prompt": measured[0],
                "change_at_four": measured[1] - measured[0],
                "centroid_slope_at_blank": 2 * late / (empty * PROMPT),
                "unresolved_delay_twin": a,
                "mean_residual_seventh_error": records,
                "independent_display_by_write": displays,
            },
        }
    return {
        "source_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
        "tap_sha256": PIN,
        "scope": "Ideal prepared D returns. Last two display cases are supplied controls.",
        "settings": {
            "sweeps": CLOCK,
            "centres": [330, 360, 390],
            "blank_weight": empty,
            "odd_gap": gap,
            "energy_error_gain_for_two_odd_rates": energy[1] / (8 * gap),
            "D_homes_for_signs": (1545 + offsets).tolist(),
            "late_error_gain_for_local_means": sign_gain,
            "centroid_error_gain_for_local_means": 2 * sign_gain / PROMPT,
            "max_late_share": 12 / (32 + 12),
            "max_inverse_gain_L1": (32 + 12) / (32 - 12),
            "separate_pulse_support": [
                1542 - 2 * data["largest_lag"],
                1545 + 2 * data["largest_lag"],
            ],
            "untouched_cone": [
                data["untouched_sender"] - 11,
                data["untouched_sender"] + 12,
            ],
        },
        "trials": trials,
        "conditional_optics": optical(empty),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, allow_nan=False))
