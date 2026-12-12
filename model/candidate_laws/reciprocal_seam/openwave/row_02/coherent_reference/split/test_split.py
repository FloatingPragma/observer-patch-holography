"""Exact phase cancellation and tests on the deposited five-word apparatus."""

import cmath
import json
from math import cos, pi
import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.coherent_reference.split import (
    measure as m,
)


def test_reference_and_service():
    data, _, _, _, _ = m.apparatus()
    assert m.run() == json.loads(m.OUT.read_bytes())
    contacts = {x["peer"][0]: x for x in data["native"]["contacts"]}
    assert [contacts[v]["rank"] for v in (m.H, m.B)] == [4, 5]
    # Both neighbours would reopen the restored double, neither can open a single.
    for neighbour in (m.H, m.B):
        v = data["native"]["initial"][str(neighbour)]
        assert len(m.native.repair_terms(6, v)) == 4
        for x in (4, 5):
            (t,) = m.native.repair_terms(x, v)
            assert (t.left, t.right, t.flux, t.amplitude) == (x, v, 0, 1)


def test_exact_contraction():
    # In the symmetric coin basis allow arbitrary phase on the unused direction,
    # and independent phases on each direction of the matched b <-> plus swap.
    b, s, u = [sp.eye(3)[:, j] for j in range(3)]
    plus, minus = (s + u) / sp.sqrt(2), (s - u) / sp.sqrt(2)
    a, c, d, z, w = sp.symbols("a c d z w", nonzero=True)
    j = a * b * plus.T + c * plus * b.T + d * minus * minus.T
    adj = j.T.subs({a: 1 / a, c: 1 / c, d: 1 / d})
    assert (j * adj).applyfunc(sp.simplify) == sp.eye(3)
    contrast = s * s.T - u * u.T
    total = 0
    for h, ket in [(1, s), (-1, u)]:
        for proj in (sp.diag(1, 1, 0), sp.diag(0, 0, 1)):
            back = adj * ket
            v = j * sp.diag(1, z, w) * proj * back
            dual = v.T.subs({a: 1 / a, c: 1 / c, d: 1 / d, z: 1 / z, w: 1 / w})
            total += h * (dual * contrast * v)[0] / 2
    assert sp.simplify(total - (z + 1 / z) / 4) == 0


def test_probabilities_and_offsets():
    _, _, j, labels, pulses = m.apparatus()
    for rate in (-0.8, 0, 1 / 36):
        for delay, error in [(0, 0), (4, 0.37), (2, -7.1)]:
            scores = []
            for n in range(3):
                lag = (n + delay) * rate + 2 * error
                trial = []
                for sign, p in zip((1, -1), pulses, strict=True):
                    bins = m.counts(j, labels, p, lag, moved=cmath.exp(1.43j))
                    for i, h in enumerate((1, -1)):
                        t = h * cos(lag + sign * pi / 6) / 8
                        np.testing.assert_allclose(
                            bins[i],
                            [
                                [1 / 16, 5 / 32 + t, 5 / 32 - t],
                                [1 / 16, 1 / 32, 1 / 32],
                            ],
                            rtol=0,
                            atol=2e-15,
                        )
                    trial.append(m.score(bins))
                scores.append(trial)
            assert abs(m.decode(scores) - rate) < 1e-11
    cases = m.run()["cases"]
    assert all(
        cases[k]["radians_per_record"] is None
        for k in ("blank_copied", "one_extra_wait")
    )
    assert abs(m.decode(cases["both"]["scores"]) - 1 / 36) < 1e-11


def test_drift_is_unresolved():
    _, _, j, labels, pulses = m.apparatus()
    # A phase on the collar for every wait duplicates the proposed material lag.
    for n in range(3):
        extra = np.where(labels == m.native.V, 1, cmath.exp(-1j * n / 36))
        for p in pulses:
            a = m.counts(j, labels, p, n / 36)
            b = m.counts(j, labels, p * extra, 0)
            np.testing.assert_allclose(a, b, rtol=0, atol=2e-15)


def test_setting_specific_pulse_offsets():
    # Even with independent fixed phase errors on each word the second difference
    # gives the unsigned rate where the middle reading is nonzero.
    _, _, j, labels, pulses = m.apparatus()
    rate = 0.38
    for phase, word in zip((1.25, -0.27), pulses, strict=True):
        x, y, z = [
            m.score(m.counts(j, labels, word, rate * n + 2 * phase)) for n in (0, 1, 2)
        ]
        assert abs(y) > 0.1
        assert abs((x + z) / (2 * y) - cos(rate)) < 1e-13
