"""Extract clock and link angles from native contrasts and a same-port blank."""

from copy import deepcopy
from fractions import Fraction as F
import json
from math import acos, atan2, cos, exp, log, sin, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import return_link as link
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")


def blank(graph, j, s, tag):
    loads = np.ones(20, int)
    loads[j], loads[13] = 1 + s, 1 - s
    sim = d.ExponentialRepair(loads, *graph)
    sim.reserve2[:] = 6
    sim.reserve2[[0, j]] = 7
    sim.hands[j] = np.eye(5)[3]
    sim.hands[0] = d.basis(0)[:, tag]
    sim.energy2 = sim.total()
    sim.check()
    return sim, event(sim, (0, j), int(s > 0))


def readings(graph, j, s, tag, returning):
    if returning:
        start = link.opening(graph, s)
        link.fund(start, j)
        sim, op = link.launch(start, j, s, tag)
        watched = {0}
    else:
        sim, op = blank(graph, j, s, tag)
        watched = {0, j}
    watched_mass = touch(sim, watched)
    faces = [i for i, homes in enumerate(sim.face_homes) if 0 in homes]
    assert len(faces) == 3 and all(abs(sim.cycles[:, i] @ sim.electric) <= 1 for i in faces)
    f = float(F(1, 16) / watched_mass)
    w = float(F(13, 1200) / watched_mass)
    hits, contrasts = [], []
    exposure = w
    for k in range(5):
        outcome = np.zeros(5)
        for work in range(3):
            trial = deepcopy(sim)
            record, answers = trial.compare(op, Branch((0, 0, work)))
            assert record["outcome"] == "odd" and answers[-1]["home"] == j
            debit = (sum(record["before"]["reserve2"]) - sum(record["after"]["reserve2"])) / 2
            assert debit == (-1 if returning else 1)
            p = np.prod([a["probabilities"][b] for a, b in zip(answers[:3], (0, 0, work), strict=True)])
            outcome += exposure * p * np.array(answers[-1]["probabilities"])
        hits.append(float(sum(outcome)))
        contrasts.append(float(outcome[tag] - outcome[3 - tag]))
        # Any stable face containing 0 gives this marginal. Other answers sum to one.
        face = d.Opportunity("face", faces[k % 3], k)
        row, replies = sim.compare(face, Branch((0,) * 5))
        assert row["outcome"] == "stable" and row["before"] == row["after"]
        exposure *= f * next(a for a in replies if a["home"] == 0)["probabilities"][0]
    return dict(face_weight=f, move_weight=w, hits=hits, contrasts=contrasts)


def infer(values):
    """Only input is four signed detector means. Choose the positive frequency."""
    x0, x1, x2, x3 = values
    a, b = np.linalg.solve([[x1, -x0], [x2, -x1]], [x2, x3])
    r = sqrt(b)
    delta = acos(a / (2 * r))
    z = complex(x0, (x1 / r - x0 * cos(delta)) / sin(delta))
    return r, delta, z


def observed(graph, j, s, returning):
    data = readings(graph, j, s, 0, returning)
    mirrored = readings(graph, j, s, 3, returning)
    for key in ("hits", "contrasts"):
        np.testing.assert_allclose(data[key], mirrored[key], atol=1e-12, rtol=0)
    x = data["contrasts"]
    r, delta, z = infer(x[:4])
    held = float((z * (r * np.exp(-1j * delta)) ** 4).real)
    np.testing.assert_allclose(held, x[4], atol=1e-12, rtol=0)
    return data | dict(decay=r, step=delta, predicted_at_four=held), z


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = d.graph()
    panels = []
    # Use only the positive orientation at 1 for the contrast, clock and price calibration.
    for s in (1, -1):
        for j in link.ARMS:
            off, z0 = observed(graph, j, s, False)
            on, z1 = observed(graph, j, s, True)
            if not panels:
                step = off["step"]
                a0 = off["decay"] / off["face_weight"]
                ratio = on["decay"] / (a0 * on["face_weight"])
                angle = atan2((z1 / z0).imag, (z1 / z0).real)
                beta = 2 * log(ratio)
            expected = []
            for data, a in ((off, a0), (on, a0 * ratio)):
                p0, pd = a * exp(-step / 2), a * exp(step / 2)
                w, f = data["move_weight"], data["face_weight"]
                hits = [w * f**k * pd * (p0 ** (k + 1) + pd ** (k + 1)) / 2 for k in range(5)]
                np.testing.assert_allclose(hits, data["hits"], atol=1e-11, rtol=0)
                np.testing.assert_allclose(data["step"], step, atol=1e-11, rtol=0)
            # The same turn and final detector enter the measured blank and the return.
            scale = on["move_weight"] / off["move_weight"] * ratio**2
            z = scale * z0 * np.exp(1j * s * angle)
            for k in range(5):
                expected.append(
                    float((z * (a0 * ratio * on["face_weight"] * np.exp(-1j * step)) ** k).real)
                )
            np.testing.assert_allclose(on["contrasts"], expected, atol=1e-11, rtol=0)
            panels.append(dict(sign=s, receiver=j, blank=off, refund=on, predicted_refund=expected))
    np.testing.assert_allclose(
        [angle, step, beta], [link.THETA, d.BETA * d.GAMMA, d.BETA], atol=1e-11, rtol=0
    )
    return dict(angle=angle, clock_step=step, inverse_price=beta, readiness_ratio=ratio, panels=panels)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Return calibration receipt changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
