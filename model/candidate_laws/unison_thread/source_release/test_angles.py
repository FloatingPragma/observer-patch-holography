"""Check the calibrated box and the likelihood scan independently."""

import json
from itertools import permutations
import math

import numpy as np
from scipy.optimize import brentq
from . import angle_bound as proof, paired as p


def test_angle_bands_and_port_gates():
    values = proof.bounds()
    assert values == json.loads((p.r.HERE / "bounds.json").read_bytes())
    minima = values["lower_in_units_of_1e_minus4"]
    assert min(minima.values()) >= 499
    for j in (5, 1, 0):
        np.testing.assert_allclose(
            np.array(proof.generator(j).tolist(), complex), p.ports.H[j], atol=1e-13
        )
    np.testing.assert_allclose(
        np.array(proof.turn().tolist(), complex), p.spindle.STEP, atol=1e-13
    )
    for q in (-1, 1):
        for order in permutations(range(3)):
            allp = []
            for s in (-1, 1):
                end = (0, 2, 1) if q * s > 0 else (1, 2, 0)
                labels = np.array(p.r.TOWARD)[[order, order, end]]
                z = q * math.pi * np.array([[0] * 3, [0.25] * 3, [0.5] * 3])
                allp.append(p.probability(p.amplitudes(z, labels), 1))
            assert (
                allp[0] - allp[1] > minima[f"{q}:" + "".join(map(str, order))] / 10000
            )


def test_rate_screen():
    c, y = [], []
    e = p.r.chart()[2][0, 4]
    for (_, _, s, _, bits), _, data in p.windows():
        if bits is not None or s != np.sign(data["lo"][0, e] + data["hi"][0, e]):
            continue
        c.append(p.amplitudes(p.pulse(data), data["lab"][:, 12]))
        y.append(data["hand"][2, 12])
    c, y = np.stack(c), np.array(y)
    assert len(y) == 384
    info = p.confidence(c, y)
    [(lo, hi)] = info["outer"]

    def loglike(t):
        prob = abs(c @ np.exp(-1j * t * p.THETA * p.spindle.FREQUENCIES)) ** 2
        return np.log(np.where(y > 0, prob, 1 - prob)).sum()

    def root(t):
        return loglike(1) - loglike(t) - math.log(1000)

    f1 = brentq(root, 0.5, 1)
    f2 = brentq(root, 1, 1.8)
    assert lo <= f1 <= lo + 0.002 and hi - 0.002 <= f2 <= hi
    for t in np.linspace(0, 2, 1001):
        assert lo <= t <= hi or root(t) > 0
    a = 2 * np.abs(c).sum(1) * (np.abs(c) @ p.spindle.FREQUENCIES) * p.THETA
    assert a.max() < 3
    assert 0 < info["max_tv"] < 0.079
