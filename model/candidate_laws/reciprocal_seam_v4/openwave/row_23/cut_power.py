"""Stationary comparison of electric transfer and signed response on one cut."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import dwell_kick as guide

OUT = Path(__file__).with_suffix(".json")
LEVELS = (0, 3, 4)
WEIGHT = np.array([12, -3, 4])
AGES = (1, 2, 3, 4)


def branches(f, z):
    # Each column is one sharp launch. Keep both outputs of the timing comparison.
    n = len(f)
    return np.array([(np.eye(n) + sign * z * f) / (2 * np.sqrt(n)) for sign in (1, -1)])


def read(f, field, z):
    paths = branches(f, z)
    rates = np.sum(abs(paths) ** 2, axis=(1, 2))
    rows = []
    for n in AGES:
        u = np.linalg.matrix_power(f, n)
        changes, signed = [], []
        for value in LEVELS:
            yes = field == value
            # Read the same binary question twice. Never resolve the alternatives
            # inside 'no'. Record mismatches before dividing by the sign rate.
            pres = u @ (paths * yes[:, None])
            absent = u @ (paths * (~yes)[:, None])
            changes.append(
                np.sum(abs(pres[:, ~yes]) ** 2, axis=(1, 2))
                + np.sum(abs(absent[:, yes]) ** 2, axis=(1, 2))
            )
            # New trials. Interfere the two alternatives, no initial readout.
            signed.append(
                [
                    np.sum(abs(absent[:, yes] + phase * pres[:, yes]) ** 2, axis=(1, 2))
                    for phase in (1j, -1j)
                ]
            )
        rows.append(
            dict(
                sweeps=n,
                changes=np.array(changes).round(13).tolist(),
                kicked_yes=np.array(signed).round(13).tolist(),
            )
        )
    return dict(sign=rates.round(13).tolist(), visits=rows)


def powers(data):
    return np.array([WEIGHT @ row["changes"] for row in data["visits"]])


def response(data):
    def rate(row):
        probes = np.asarray(row["kicked_yes"])
        return WEIGHT @ (probes[:, 0] - probes[:, 1]) / 2

    return np.array([rate(row) for row in data["visits"]])


def calibrate(panels):
    def quadratures(x, y):
        return (x[..., 0] - x[..., 1]) - 1j * (y[..., 0] - y[..., 1])

    a, b = panels
    mean = powers(a).sum(axis=1)
    tr = quadratures(np.array(a["sign"]), np.array(b["sign"]))
    weighted = quadratures(powers(a), powers(b))
    offset = weighted[0] - mean[0] * tr
    if abs(offset) < 1e-7:
        raise ValueError("no resolved angle calibration")
    z = -1j * np.conj(offset) / abs(offset)
    return z, tr, weighted, mean


def predict(weighted, z):
    # Difference of cyclic traces from the measured sum and its predecessor.
    prev = 0j
    result = []
    for c in weighted:
        value = (1j * z * (c - 2 * prev)).real / 2
        result.append([value, -value])
        prev = c - prev
    return np.array(result)


def launch():
    s, words, _ = guide.pd.guide(guide.pd.k.c.waves.wiring(False), 1)
    idx = s.edges.index(guide.pd.k.EDGES[0])
    e = np.array(s.fluxes)[:, idx]
    assert np.all(e == np.choose(words[:, 0], [3, 4, 4, 4, 3, 0]))
    return s, e


def upper_band(mean, variance):
    """Lower bound on centred spectral weight above pi/3 radians per sweep."""
    moments = 1 - mean / (2 * variance)
    return (11 + np.array([-15, -2, 3, 3]) @ moments) / 24


def bands(d, joint, eps):
    """One-sided certificates from mismatch and joint plus-port tolerances."""
    err = 38 * eps  # both ports, each with absolute weights 12 + 3 + 4
    # Polynomial averages times d1, as linear combinations of d1 through d4.
    slow = np.array([-5 / 36, -1 / 90, -1 / 60, 1 / 8])
    fast = np.array([0.516, -0.48125, 0.325, -0.125])

    def floor(coeff, maximum, remove=0):
        score = coeff @ d - err * sum(abs(coeff))
        return (score / maximum - remove) / (d[0] + err)

    a, b, c = joint[:3]
    r = 19 * eps
    if min(a - r, d[0] - err) <= 0:
        raise ValueError("unresolved denominator")
    variation = np.sqrt((d[0] + err) * (d[1] + err)) / 4
    spread = (a + c - 2 * r) / 4 - (abs(b) + r) ** 2 / (4 * (a - r))
    width = 2 * np.sqrt(max(0, 2 * spread / (variation + a + r)))
    return dict(
        absolute_rate_error=eps,
        power_between_005_and_acos_04_lower=float(
            floor(slow, 5 / 3, 0.05**2 * 29 / 36)
        ),
        power_above_acos_minus_06_lower=float(floor(fast, 0.841)),
        signed_variation_upper=float(variation),
        signed_spread_lower=float(spread),
        response_separation_lower=float(width),
    )


def report():
    s, e = launch()
    f = guide.sweep(s)
    inputs = [read(f, e, z) for z in (1, 1j)]
    z, tr, c, mean = calibrate(inputs)
    held = read(f, e, z)
    conditioned = np.asarray(held["sign"])
    return dict(
        manifest=guide.pd.k.c.waves.step.PIN,
        source_sha256=sha256(guide.OUT.read_bytes()).hexdigest(),
        first_cut=guide.pd.k.EDGES[0],
        levels=LEVELS,
        distribution=np.array([(e == i).mean() for i in LEVELS]).round(13).tolist(),
        inputs=inputs,
        held_angle=round(float(np.angle(z)), 13),
        held=held,
        mean_power=mean.round(10).tolist(),
        above_pi_over_three_at_least=round(float(upper_band(mean, e.var())) - 1e-8, 8),
        temporal=bands(mean, response(held)[:, 0], 1e-7),
        first_by_sign=(powers(held)[0] / conditioned).round(10).tolist(),
        response_by_sign=(response(held) / conditioned).round(10).tolist(),
        predicted_signs=((1 + np.array([1, -1]) * (z * tr).real) / 2)
        .round(10)
        .tolist(),
        forecast_joint=predict(c, z).round(10).tolist(),
        observed_joint=response(held).round(10).tolist(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
