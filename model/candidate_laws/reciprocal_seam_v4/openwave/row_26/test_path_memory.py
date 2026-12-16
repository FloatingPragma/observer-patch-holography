"""Cross-check the Markov reduction on all neutral inputs and the omitted stop."""

import json
from itertools import product
import numpy as np
from scipy.linalg import expm

from . import path_memory as pm

pv = pm.pv


def test_all_position_effects():
    sheet = pv.guide.registration()["1235"]
    first, t, _ = pm.responses(sheet)
    full, _, _ = pv.readout(sheet)
    history = np.array(list(product(range(7), repeat=5)))
    prob = t[history[:, :-1], history[:, 1:]].prod(axis=1)
    hull, time = pv.volumes(pv.coordinates(sheet), history)
    reduced = np.zeros_like(full)
    ok = prob > 0
    np.add.at(
        reduced, (hull[ok], time[ok]), prob[ok, None, None] * first[history[ok, 0]]
    )
    np.testing.assert_allclose(reduced, full, rtol=0, atol=1e-13)


def test_monitored_vs_unobserved():
    sheet = pv.guide.registration()["1235"]
    sector, _, start, loc = pv.guide.open_guide(sheet, [3], [1])
    # Exponentiate the full registered generator of each simultaneous layer.
    u = np.eye(140, dtype=complex)
    for layer in sector.layers:
        u = expm(-1j * sector._generator(layer)) @ u
    at57 = np.linalg.matrix_power(u, 19) @ start
    X = loc[:, 6] == 1
    pre = at57 * X[:, None]
    at60 = u @ pre
    joint = (u @ at60)[X]
    saved = json.loads(pm.OUT.read_text())
    r = pm.report()
    assert r["manifest"] == saved["manifest"]
    for name in ["transition", "cancellations", "remaining", "monitored_return"]:
        np.testing.assert_allclose(r[name], saved[name], rtol=0, atol=1e-12)
    d = pm.variations()
    w = d[-1] - np.tensordot(saved["cancellations"], d[:-1], axes=1)
    predicted = []
    for key, sign in (("skip_plus", 1), ("skip_minus", -1)):
        arm = pm.n.ID / 20 + sign * w / 40
        assert np.linalg.eigvalsh(arm).min() > 0

        def chance(m):
            return (m @ arm @ m.conj().T).trace().real

        marginal = [chance(at57[mask]) for mask in (loc == 1).T]
        np.testing.assert_allclose(marginal, saved[key]["first"], atol=1e-12, rtol=0)
        pred = chance(joint)
        assert abs(pred - saved[key]["joint"]) < 1e-12
        predicted.append(pred / marginal[-1])
        assert abs(predicted[-1] - saved[key]["conditional"]) < 1e-12
        monitored = sum(
            chance((u @ (at60 * mask[:, None]))[X]) for mask in (loc == 1).T
        )
        assert abs(monitored / marginal[-1] - saved["monitored_return"]) < 1e-12
    assert predicted[0] - predicted[1] > 0.00456
