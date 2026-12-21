"""Calibrate the stable-face filtering from three native all-ready probabilities."""

from copy import deepcopy
from itertools import product
import json
from math import comb, sqrt
from pathlib import Path

import numpy as np

from ..quantum.instrument import Branch
from ..receipts import same
from .. import candidate as law
from . import moving_dial, phase_lapse

RECEIPT = Path(__file__).with_suffix(".json")


def check(a, b, tolerance=1e-11):
    np.testing.assert_allclose(a, b, atol=tolerance, rtol=0)


def face_word(sim, face, word):
    """Read only 6's answers. The other replies are summed on stable faces."""
    trial = deepcopy(sim)
    axis = trial.actors(face).index(6)
    mass = 1.0
    for mark in word:
        key = [0] * 5
        key[axis] = int(mark == "W")
        row, reports = trial.compare(face, Branch(key))
        assert row["before"] == row["after"]
        assert row["outcome"] == ("stable" if mark == "R" else "waiting")
        mass *= reports[axis]["probabilities"][key[axis]]
    return mass


def fit_two(m):
    one, two, three = m[1:4]
    variance = two - one**2
    if variance < 1e-12:
        return None
    s = (three - one * two) / variance
    t = s * one - two
    p = (s - sqrt(s * s - 4 * t)) / 2
    q = (s + sqrt(s * s - 4 * t)) / 2
    a = (q - one) / (q - p)
    assert 0 < p < q < 1 and 0 < a < 1
    return p, q, a


def moments(rates, weights, n):
    return np.array([np.dot(weights, rates**k) for k in range(n + 1)])


def squared_residual(m, p, q):
    s, t = p + q, p * q
    return float(
        m[4] - 2 * s * m[3] + (s * s + 2 * t) * m[2] - 2 * s * t * m[1] + t * t * m[0]
    )


def refund(p, q, a, d, delta):
    b = 1 - a
    z = sqrt((1 - p) * (1 - q)) + sqrt(p * q) * np.exp(-1j * delta)
    base = q * (a * p + b * q) + (p - q) * (a * a * p + b * b * q)
    cross = 2 * (p - q) * a * b * sqrt(p * q) * np.exp(-1j * delta)
    values = [float(d**2 * (base + (cross * z**n).real)) for n in range(7)]
    return dict(
        angle=float(abs(np.angle(z))),
        visibility=float(abs(z)),
        values=values,
        erased=float(d**2 * base),
    )


def contamination(sim, face, m, p, q, a, d):
    epsilon = 0.001
    # A third measured rate, plus two otherwise unrestricted rates, can
    # reproduce all three calibration moments. This is a reader ambiguity.
    adjusted = (m[:4] - epsilon * d ** np.arange(4)) / (1 - epsilon)
    lo, hi, w = fit_two(adjusted)
    rates = np.array([lo, hi, d])
    weights = np.array([(1 - epsilon) * w, (1 - epsilon) * (1 - w), epsilon])
    alt = moments(rates, weights, 4)
    check(alt[:4], m[:4])
    residual = squared_residual(alt, p, q)
    check(residual, alt[4] - m[4])
    determinant = float(
        np.prod(weights)
        * ((rates[1] - rates[0]) * (rates[2] - rates[1]) * (rates[2] - rates[0])) ** 2
    )
    assert determinant > 0 and alt[4] > m[4] + 1e-7
    # A genuine native D contamination at the same price and rates cannot
    # evade even the second moment after matching the first.
    high = (m[1] - epsilon * d - (1 - epsilon) * p) / (q - p)
    low = 1 - epsilon - high
    assert min(low, high) > 0
    native = deepcopy(sim)
    native.hands[6] = np.array([sqrt(low), sqrt(high), 0, 0, sqrt(epsilon)])
    native_m = [face_word(native, face, "R" * k) for k in range(1, 5)]
    check(native_m[0], m[1])
    check(native_m[1] - m[2], epsilon * (d - p) * (d - q))
    upper = deepcopy(sim)
    upper.hands[6] = np.eye(5)[4]
    upper_m = [1.0] + [face_word(upper, face, "R" * k) for k in range(1, 4)]
    assert fit_two(upper_m) is None
    return dict(
        unrestricted=dict(
            rates=rates.tolist(),
            weights=weights.tolist(),
            moments=alt.tolist(),
            held_fourth_difference=float(alt[4] - m[4]),
            hankel_determinant=determinant,
            squared_residual=residual,
        ),
        native=dict(weights=[low, high, epsilon], moments=[1.0, *native_m]),
        upper=upper_m,
    )


def erased_control(sim, face, op, a, predicted):
    """Same inferred populations, independently erase the prepared coherence."""
    values = {}
    for n in (0, 6):
        value = 0.0
        for which, weight in enumerate((a, 1 - a)):
            altered = deepcopy(sim)
            ray = altered.hands[6].copy()
            if which == 0:
                ray[1:] = 0
            else:
                ray[0] = 0
            altered.hands[6] = ray / np.linalg.norm(ray)
            value += weight * sum(
                comb(n, k) * phase_lapse.pair_of_moves(altered, face, op, n, k)
                for k in range(n + 1)
            )
        check(value, predicted)
        values[str(n)] = value
    return values


def panel(graph, sign, price2, delta):
    sim, op, launch = phase_lapse.launch(graph, sign, price2)
    face, d = phase_lapse.faces(sim)
    m = np.array([1.0] + [face_word(sim, face, "R" * k) for k in range(1, 5)])
    # Only m[1:4] enter calibration. The fourth and refunds are held readings.
    p, q, a = fit_two(m[:4])
    held_fourth = (p + q) * m[3] - p * q * m[2]
    check(held_fourth, m[4])
    rank_residual = squared_residual(m, p, q)
    check(rank_residual, 0)
    words = {}
    for word in ["".join(bits) for bits in product("RW", repeat=4)] + ["WRRWWRR"]:
        n, k = len(word), word.count("R")
        expected = a * p**k * (1 - p) ** (n - k) + (1 - a) * q**k * (1 - q) ** (n - k)
        actual = face_word(sim, face, word)
        check(expected, actual)
        words[word] = dict(predicted=expected, native=actual)
    forecast = refund(p, q, a, d, delta)
    no_phase = refund(p, q, a, d, 0.0)
    assert abs(forecast["values"][6] - no_phase["values"][6]) > 1e-5
    return dict(
        sign=sign,
        price=price2 / 2,
        launch=launch,
        moments=m.tolist(),
        joint_moments=[float(launch * (0.2**k) * m[k]) for k in range(1, 5)],
        normalized=[float(m[k] / m[1] ** k) for k in range(2, 4)],
        rates=[p, q],
        lower_weight=a,
        peer_ready=d,
        held_fourth=held_fourth,
        squared_residual=rank_residual,
        face_words=words,
        phase_forecast=forecast,
        phase_disabled=no_phase,
        coherence_erased=erased_control(sim, face, op, a, forecast["erased"]),
        third_rate=contamination(sim, face, m, p, q, a, d),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = law.graph()
    dial = moving_dial.verify()
    delta = abs(dial["panels"][0]["inferred"]["angle"])
    check(abs(dial["panels"][1]["inferred"]["angle"]), delta)
    panels = [
        panel(graph, sign, price2, delta) for sign in (1, -1) for price2 in (6, 7)
    ]
    held = phase_lapse.verify()
    for run, reference in zip(panels, held["panels"], strict=True):
        actual = [row["given_settings"] for row in reference["readings"]]
        check(run["phase_forecast"]["values"], actual)
        expected_joint = [
            run["launch"] * (0.2**n) * (13 / 250) ** 2 * value
            for n, value in enumerate(run["phase_forecast"]["values"])
        ]
        check(
            np.array(expected_joint) / [row["joint"] for row in reference["readings"]],
            1,
        )
        check(run["phase_forecast"]["angle"], reference["per_question_formula"])
        run["native_refunds"] = actual
        run["predicted_joint_refunds"] = expected_joint
        run["max_refund_error"] = float(
            max(abs(np.array(actual) - run["phase_forecast"]["values"]))
        )
    check(panels[0]["normalized"], panels[1]["normalized"])
    rate_ratios = np.array(panels[1]["rates"]) / panels[0]["rates"]
    peer_ratio = panels[1]["peer_ready"] / panels[0]["peer_ready"]
    check(rate_ratios, peer_ratio)
    phase_ratio = (
        panels[1]["phase_forecast"]["angle"] / panels[0]["phase_forecast"]["angle"]
    )
    assert 0.00051084 < peer_ratio - phase_ratio < 0.00051085
    return dict(
        phase_magnitude=delta,
        panels=panels,
        rate_ratios=rate_ratios.tolist(),
        peer_ratio=peer_ratio,
        phase_ratio=phase_ratio,
    )


def comparison(report):
    """Compare the two fitted populations in the coordinates of the readings."""
    data = deepcopy(report)
    for panel in data["panels"]:
        # The inverse divides by a small variance, then by the rate gap.
        # A last-bit change in a moment can move a weight by 2e-11.
        # At distinct rates the sum and first moment determine both weights.
        for name in ("native", "unrestricted"):
            arm = panel["third_rate"][name]
            p, q = panel["rates"] if name == "native" else arm["rates"][:2]
            d = panel["peer_ready"]
            low, high, epsilon = arm["weights"]
            if not (0 < p < q < 1 and epsilon == 0.001 and min(low, high) > 0):
                raise ValueError("Invalid third-rate mixture")
            expected = (panel["moments"][1] - epsilon * d - (1 - epsilon) * p) / (q - p)
            if not same(arm["weights"], [1 - epsilon - expected, expected, epsilon]):
                raise ValueError("Third-rate weights disagree with the first moment")
            arm["weights"] = [low + high, low * p + high * q, epsilon]
    return data


def verify():
    result = collect()
    if not same(comparison(result), comparison(json.loads(RECEIPT.read_text()))):
        raise ValueError("Face moment calibration changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
