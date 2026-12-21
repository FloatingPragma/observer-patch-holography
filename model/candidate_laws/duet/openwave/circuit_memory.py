"""Dimension of the surviving vacancy memory at a shared Duet comparison."""

from itertools import product
import json
from math import log10
from pathlib import Path

import numpy as np
from mpmath import mp

from .. import candidate as law
from ..quantum.instrument import event
from ..receipts import same
from . import circuit_clock as clocks, current
from .ring_locality import addresses

RECEIPT = Path(__file__).with_suffix(".json")
# Fixed once by pivoted QR on the suffix effects, without the prefix readings.
CALIBRATION = (16, 14, 5, 8, 15, 0, 1, 19, 9, 6)


def factors(words):
    """Interval calculation of the two spans, without tiny lottery factors."""
    turns, source, ready, _ = current.frame()
    iv = ready[0, 0].ctx
    f = np.diag([ready[i, i] / ready[3, 3] for i in range(3)])
    steps = {}
    for sign, sequence in clocks.PORTS.items():
        a = np.eye(3, dtype=object)
        for port in sequence:
            a = f @ a
            if port is not None:
                a = turns[port, 1][:3, :3] @ a
        steps[sign] = a
        clocks.check(current.as_complex(a), clocks.matrices()[1][sign][:3, :3])

    def adjoint(x):
        return np.vectorize(lambda v: iv.mpc(v.real, -v.imag), otypes=[object])(x.T)

    def row(mat, upper):
        off = mat[np.triu_indices(3, 1)]
        return (
            [z.real for z in mat.diagonal()]
            + [z.real for z in off]
            + [z.imag for z in off]
            + [iv.mpf(upper)]
        )

    states, effects = [], []
    for word in words:
        m = np.eye(3, dtype=object)
        for sign in word:
            m = steps[sign] @ m
        v = (m @ source[:3]).reshape(3, 1)
        states.append(row(v @ adjoint(v), 0.5))
        effects.append(row(adjoint(m) @ m, 1))
    current.certify_span(states)
    current.certify_span([effects[i] for i in CALIBRATION])
    mid = np.vectorize(current.midpoint, otypes=[float])
    return mid(states), mid(effects) * np.array([1] * 3 + [2] * 6 + [1])


def lottery(graph):
    """Each closing face involves every ring home. Count one interval at a time."""
    sim = clocks.opening(graph, law.OPENING, listeners=False)
    strict = event(sim, (0, 1), 0)
    clocks.visit(sim, strict, True)
    initial = (13 / 1200) / (3 / 8)
    out = {}
    for sign, orders in zip("+-", (6, 2), strict=True):
        ops = [law.Opportunity(*s) for s in clocks.circuit(sim, sign)["steps"]]
        out[sign] = addresses(sim, ops)
        ordered = (1 / 600) ** 10 * (13 / 1200) ** 7 * (1 / 240) ** 2 / (3 / 8) ** 19
        clocks.check(out[sign] / ordered, orders)
        clocks.check(addresses(sim, [strict] + ops) / out[sign], initial)
    return initial, out


def native(graph, w, ray, settings):
    sim = clocks.opening(graph, ray, listeners=False)
    _, prob = clocks.visit(sim, event(sim, (0, 1), 0), True)
    first, loops = settings
    weight = log10(prob * first)
    for s in w:
        r = clocks.circuit(sim, s)
        weight += log10(r["probability"]) + log10(loops[s])
    return weight


def ratio(graph, word, settings):
    live = native(graph, word, law.OPENING, settings)
    control = native(graph, word, clocks.BASIS[4], settings)
    return float(10 ** (live - control)), live


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    words = ["".join(w) for w in product("+-", repeat=6) if w.count("+") == 3]
    assert len(words) == 20
    left, right = factors(words)
    # Divide joint probabilities by a common upper-block control.
    table = left @ right.T
    ic = np.array(CALIBRATION)
    held = 2
    assert held not in ic
    probe = 0
    ctx = mp.clone()
    ctx.dps = 50
    weights = np.array(
        [
            float(w)
            for w in ctx.lu_solve(
                ctx.matrix(right[ic].T.tolist()), ctx.matrix(right[held].tolist())
            )
        ]
    )
    np.testing.assert_allclose(
        table[:, ic] @ weights, table[:, held], atol=1e-13, rtol=0
    )
    settings = lottery(graph)
    calibration = np.array(
        [ratio(graph, words[probe] + words[j], settings)[0] for j in ic]
    )
    np.testing.assert_allclose(calibration, table[probe, ic], rtol=2e-11, atol=1e-13)
    forecast = float(calibration @ weights)
    measured, support = ratio(graph, words[probe] + words[held], settings)
    np.testing.assert_allclose(forecast, measured, rtol=2e-11, atol=1e-13)
    assert np.all(table > 0.5)
    return dict(
        words=words,
        prefix_rank=10,
        suffix_rank=10,
        ticks_per_half=72,
        dimension=4,
        ratios=table.tolist(),
        calibration=ic.tolist(),
        held=held,
        probe=probe,
        coefficients=weights.tolist(),
        readings=calibration.tolist(),
        forecast=forecast,
        replay=measured,
        log10_local_match=support,
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Survivor memory changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
