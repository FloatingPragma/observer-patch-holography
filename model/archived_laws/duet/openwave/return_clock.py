"""Weigh and time the first returning single using different native records.

No incoming hand has coherence between scores. The first swap and its
ordinary analyser make the clock. Integrate all future offers until the
first reverse swap or strict cancellation. See RETURN_CLOCK.md.
"""

import json
from math import acos, atan2, cos, exp, log, pi, sin, sqrt
from pathlib import Path
import numpy as np

from .. import candidate as duet
from ..receipts import same
from .release import opening, touch

RECEIPT = Path(__file__).with_suffix(".json")
EYE = np.eye(5, dtype=complex)


def run(law, event, *answers):
    return law.compare(event, recorded_choices=[{"answer": a} for a in answers])


def begin(graph, outcome, arm=3):
    law = opening(graph)
    law.hands[1] = EYE[arm]
    edge = law.mesh.pair.tolist().index([0, 1])
    step = duet.Opportunity("load", edge, 1)
    row, reports = run(law, step, "ready", "ready", 3, outcome)
    assert row["outcome"] == "odd" and row["after"]["load"] == [1, 0]
    assert row["port"] == 1 and row["after"]["electric"] == [1]
    assert reports[2]["home"] == reports[3]["home"] == 0 and reports[3]["analyser"] == "native"
    return law, reports


def channel(operator):
    return np.kron(operator, operator.conj())


def operator_maps(graph, *, turns=True, waits=True, upper=None):
    law, reports = begin(graph, 0)
    t = float(touch(law, {0}))
    x = duet.OFFER_WEIGHTS[0] / 60
    birth = (
        x * reports[0]["probabilities"][0] * reports[1]["probabilities"][0] / float(touch(law, {0, 1}))
    )
    # Equal mixture at 1, retaining all native outcomes. The two arms
    # have the same chance of the initiating event.
    other = begin(graph, 0, 4)[1]
    np.testing.assert_allclose(
        other[1]["probabilities"], reports[1]["probabilities"], rtol=0, atol=1e-12
    )
    weights = (np.array(reports[3]["probabilities"]) + other[3]["probabilities"]) / 2
    np.testing.assert_allclose(weights, [0.25, 0, 0, 0.25, 0.5], atol=1e-12, rtol=0)
    np.testing.assert_allclose(weights[[1, 2]], 0, rtol=0, atol=1e-12)
    np.testing.assert_allclose(weights[0], weights[3], rtol=0, atol=1e-12)
    rates, (ready, wait) = law.readiness_amplitudes(law.store_levels(0))
    if upper is not None:
        # Predict every upper-block magnitude and phase from the work
        # reading and the independently specified lower response.
        probability, angle = upper
        rates[3:] = probability
        ready[3:] = np.sqrt(rates[3:]) * np.exp(1j * (np.angle(ready[0]) - angle))
        wait[3:] = np.sqrt(1 - rates[3:])
    p = rates[3]
    a = x * p
    death = 2 * x * p * p
    r = channel(np.diag(ready))
    # All proposals omitting 0 except strict cancellation act as identity.
    # A wait at 0 multiplies element ij by w_i w_j. Sum the geometric series.
    denominator = (t + death) * np.ones((5, 5))
    if waits:
        denominator -= t * np.outer(wait, wait)
    summed = np.diag(1 / denominator.ravel())
    offered = (t - 6 * a) * np.eye(25, dtype=complex)
    if turns:
        for port in [1, 0, 5]:
            for sign in [-1, 1]:
                if (port, sign) != (1, -1):
                    offered += a * channel(duet.pulse(port, sign * pi / 6))
    link = np.diag(np.exp(1j * np.array([1 / 3] * 3 + [-1 / 2] * 2) / 3))
    arriving = link @ duet.pulse(1, -pi / 6)
    move = a * channel(arriving) @ r @ summed
    stay = offered @ r @ summed
    effects = []
    for k in duet.LEVELS:
        effects.append(np.diag(np.sqrt((1 - duet.STRENGTH) / 3 + duet.STRENGTH * (duet.GROUP == k))))
    analyser = duet.basis(1)
    # One row per noisy work answer and per phase answer, in that order.
    joint = np.array(
        [
            np.outer(op @ vector, (op @ vector).conj()).T.ravel()
            for op in effects
            for vector in analyser.T
        ]
    )
    returns = joint @ move
    lost = death * EYE.ravel() @ summed
    if turns and waits:
        np.testing.assert_allclose(
            EYE.ravel() @ stay + returns.sum(axis=0) + lost, EYE.ravel(), atol=1e-12, rtol=0
        )
    starts = np.column_stack([np.outer(ray, ray.conj()).ravel() for ray in duet.basis(0).T])
    return birth, weights, starts, stay, returns, lost


def records(maps, n=12):
    birth, weights, starts, stay, returns, lost = maps
    current = starts * weights
    rows = []
    sign = np.array([1, 0, 0, -1, 0])
    for tick in range(1, n + 1):
        values = returns @ current
        assert abs(values.imag).max() < 1e-12 and values.real.min() > -1e-12
        joint = values.real.reshape((3, 5, 5))
        work = joint.sum(axis=(1, 2))
        correlation = sign @ joint.sum(axis=0) @ sign
        rows.append(
            dict(
                age=tick,
                returned=float(work.sum()),
                signed=float(correlation),
                work3_given_return=float(work[2] / work.sum()),
            )
        )
        current = stay @ current
    total = np.linalg.solve(np.eye(25) - stay, starts @ weights)
    success = float((returns @ total).real.sum())
    death = float((lost @ total).real)
    return rows, success, death


def work_gap(row, floor):
    f = row["work3_given_return"]
    return log((f - floor) / (1 - 2 * floor - f) / 3)


def recurrence(series):
    y = np.array([r["signed"] for r in series])
    first = np.column_stack((y[1:3], y[:2]))
    a, b = np.linalg.solve(first, y[2:4])
    predictions = a * y[3:-1] + b * y[2:-2]
    error = float(np.max(abs(y[4:] - predictions)))
    return float(a), float(b), error


def native_check(graph, maps):
    """Recompute the immediate return by the executable, without the compressed kernel."""
    # Samples are not drawn. Sum the instrument branches before hiding labels.
    _, weights, starts, _, returns, _ = maps
    joint = np.zeros((3, 5, 5))
    denominator = 0.0
    for arm in [3, 4]:
        for first_work in duet.LEVELS:
            for sign in [0, 3, 4]:
                for k, work in enumerate(duet.LEVELS):
                    law = opening(graph)
                    law.hands[1] = EYE[arm]
                    i = law.mesh.pair.tolist().index([0, 1])
                    _, first = run(
                        law, duet.Opportunity("load", i, 1), "ready", "ready", first_work, sign
                    )
                    prior = (
                        first[2]["probabilities"][duet.LEVELS.index(first_work)]
                        * first[3]["probabilities"][sign]
                        / 2
                    )
                    row, replies = run(law, duet.Opportunity("load", i, 0), "ready", "ready", work, 4)
                    assert row["outcome"] == "odd" and replies[2]["home"] == replies[3]["home"] == 1
                    route = prior * replies[0]["probabilities"][0] * replies[1]["probabilities"][0]
                    probability = route * replies[2]["probabilities"][k]
                    joint[k, :, sign] += probability * np.array(replies[3]["probabilities"])
                    denominator += probability
    exact = (returns @ (starts * weights)).reshape(3, 5, 5)
    np.testing.assert_allclose(joint / denominator, exact / exact.sum(), rtol=0, atol=1e-12)
    return float(joint[2].sum() / denominator), float(first[2]["probabilities"][0])


def compact(row):
    return {k: float(f"{v:.11g}") if type(v) is float else v for k, v in row.items()}


def phase_fit(graph, rows):
    """Infer the upper phase without the work answers or a supplied phase slope."""
    # Calibrate only the magnitudes at floor prices. The two analyser
    # quadratures below are coefficient calculations on the native records.
    law = opening(graph)
    rates, _ = law.readiness_amplitudes(law.store_levels(2))
    birth, weights, starts, stay, returns, lost = operator_maps(graph, upper=(rates[3], 0.0))
    cosine = records((birth, weights, starts, stay, returns, lost), 40)[0]
    quadrature = channel(np.diag([1, 1, 1, -1j, -1j]))
    sine = records((birth, weights, quadrature @ starts, stay, returns, lost), 40)[0]
    a, b = cosine[0]["signed"], sine[0]["signed"]
    phi = atan2(b, a)
    offset = acos(rows[0]["signed"] / sqrt(a * a + b * b))
    candidates = [(phi + x) % (2 * pi) for x in (offset, -offset)]

    def residual(theta, i):
        arg = (i + 1) * theta
        predicted = cosine[i]["signed"] * cos(arg) + sine[i]["signed"] * sin(arg)
        return abs(predicted - rows[i]["signed"])

    best, other = sorted(candidates, key=lambda y: residual(y, 1))
    assert residual(best, 1) < 1e-12 and residual(other, 1) > 0.005
    assert max(residual(best, i) for i in range(2, 40)) < 1e-12
    return dict(
        selected=round(best, 12),
        other=round(other, 12),
        alternative_age_two_error=round(residual(other, 1), 12),
        held_ages=[3, 40],
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    strict = operator_maps(graph, turns=False, waits=False)
    measured, floor = native_check(graph, strict)
    delta = work_gap({"work3_given_return": measured}, floor)
    law = opening(graph)
    low, _ = law.readiness_amplitudes(law.store_levels(2))
    probability = low[0] * exp(delta)
    out = {
        "birth_probability": round(strict[0], 12),
        "work_floor": round(floor, 12),
        "immediate_work3": round(measured, 12),
        "work_log_odds_shift": round(delta, 12),
    }
    for name, turns, waits in [
        ("matched", False, False),
        ("with_waits", False, True),
        ("all", True, True),
    ]:
        settings = dict(turns=turns, waits=waits)
        maps = operator_maps(graph, **settings)
        rows, returned, cancelled = records(maps, 40)
        predicted = records(operator_maps(graph, **settings, upper=(probability, delta)), 40)[0]
        muted = records(operator_maps(graph, **settings, upper=(probability, 0.0)), 40)[0]
        for row, pred, control in zip(rows, predicted, muted, strict=True):
            for k in ("signed", "returned", "work3_given_return"):
                np.testing.assert_allclose(row[k], pred[k], atol=1e-12, rtol=0)
                if k != "signed":
                    np.testing.assert_allclose(row[k], control[k], atol=1e-12, rtol=0)
        assert abs(muted[1]["signed"] - rows[1]["signed"]) > 0.001
        a, b, error = recurrence(rows)
        gap = work_gap(rows[1], floor) - work_gap(rows[0], floor)
        block = dict(
            return_probability=round(returned, 12),
            work_log_odds_increment=round(gap, 12),
            initial_recurrence=[round(a, 12), round(b, 12)],
            held_failure=error > 1e-10,
            max_held_error=float(f"{error:.6g}") if error > 1e-12 else 0,
            muted_age_2_signed=round(muted[1]["signed"], 12),
            ages=[compact(rows[i - 1]) for i in (1, 2, 3, 4, 5, 8, 16, 24, 32, 40)],
        )
        if not turns:
            angle = acos(a / (2 * sqrt(-b)))
            assert error < 1e-12 and abs(angle - delta) < 1e-11
            block["phase_frequency_magnitude"] = round(angle, 12)
            if not waits:
                assert abs(delta - gap) < 1e-12
        else:
            assert abs(returned + cancelled - 1) < 1e-12 and error > 1e-7
            block["cancellation_probability"] = round(cancelled, 12)
            block["phase_fit"] = phase_fit(graph, rows)
            assert abs(block["phase_fit"]["selected"] - delta) < 1e-11
        out[name] = block
    return out


def verify():
    out = collect()
    if not same(out, json.loads(RECEIPT.read_text())):
        raise ValueError("Return-clock receipt changed")
    return out


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
