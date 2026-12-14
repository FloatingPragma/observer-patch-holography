"""Check the work and the obstruction on independent observer measurements."""

import json
from fractions import Fraction as F
import numpy as np
from . import pulse_balance as b

c = b.c


def test_independent_local_meters():
    assert b.read() == json.loads(b.OUT.read_bytes())
    # Simulate every setting, including no pulse and all first answers.
    d = -c.J / 6
    e = 1 / np.sqrt(27)
    pooled = np.zeros((6, 6), complex)
    initial = c.s.scores(d, 1)
    first = np.zeros((4, 2))
    for i, settings in enumerate(c.PAIRS):
        for fire, chance in [(True, 1 / 9), (False, 8 / 9)]:
            op = c.pulse((settings[0] if fire else 0, settings[1]))
            x = op @ d @ op.conj().T
            for observed, target in zip(c.s.scores(x, 1), initial, strict=True):
                np.testing.assert_allclose(observed, target, atol=1e-14)
            u = c.visit(7)
            x = u @ x @ u.conj().T
            for answers in c.PAIRS:
                k = np.ones(6)
                for j, bit in enumerate(answers):
                    k *= (1 + bit * e * (2 * c.s.EYE[j] - 1)) / np.sqrt(2 * (1 + e * e))
                branch = k[:, None] * x * k[None, :]
                first[i] += chance * branch.trace().real * (np.array(answers) > 0)
                pooled += chance * branch / 4
    np.testing.assert_allclose(pooled, b.comparison(), atol=1e-14)
    hit = np.array([np.array(c.PAIRS)[:, i] @ first[:, 1 - i] / 2 for i in (0, 1)])
    gain = 3 * np.sqrt(3) / 14
    np.testing.assert_allclose(hit, [-gain / 192, -3 * gain / 64], atol=1e-15)
    q = c.s.scores(pooled, 0)[0]
    assert abs(q.sum() - 1 / 3) < 1e-14
    assert (
        abs(q[4] + (1 - np.sqrt(3) / 2) * (16 * hit[0] + 42 * hit[1]) / (36 * gain))
        < 1e-15
    )
    assert F(3, 64) - F(537, 1000) * (1 - F(866, 1000) + F(1, 7)) / 6 > F(22, 1000)


def test_mirror_readout_and_price():
    # Use separate raw 4-basis equality effects for the rate on 45 and
    # on 34 after just the 45 half-turn. The complement is colour 1.
    from ..row_26 import one_visit

    eye = np.eye(6)
    letters = np.stack([np.eye(3)[(z == 1).astype(int)] for z in eye])

    def rate(i, x):
        prob = 0
        for f in one_visit.bases():
            # Gram matrix of the other four letters.
            gram = np.ones((6, 6))
            for k in range(6):
                if k not in (i, i + 1):
                    gram *= letters[:, k] @ letters[:, k].T
            amp = (letters[:, i] @ f.conj()) * (letters[:, i + 1] @ f.conj())
            prob += np.einsum("ij,ij,ia,ja->", x, gram, amp, amp.conj()).real / 4
        return np.trace(x).real - 2 * prob

    for i in (0, 1):
        x = np.zeros((6, 6))
        x[i, 5 - i] = x[5 - i, i] = 1
        u = c.visit(7)
        x = u @ x @ u.conj().T
        for h in [0, 1 / 14, 1]:
            v = b.transient(x, [0, 1], h)
            t = c.s.T[4]
            q = rate(4, v) + 2 * rate(3, t @ v @ t.conj().T)
            assert abs(128 * q - [16, 42][i]) < 1e-11
    assert b.budget() == [[-68, -78, -46], [-22, 39, -5]]
    assert abs(c.s.scores(b.comparison((1, 1)), 0)[0].sum() - 1 / 3) > 0.001
