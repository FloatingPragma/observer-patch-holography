"""Check the pressure calibration, local ambiguity and actual parity records."""

from fractions import Fraction
import json

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import neutral_response as nr

n = nr.n


def test_rank_and_nonzero_solution():
    got = nr.receipt()
    assert got == json.loads(nr.OUT.read_text())
    assert got["locality"]["rank_at_least"] == 343
    q, flow, h = [
        np.stack(x) for x in zip(*(nr.stress.frame(k) for k in range(2)), strict=True)
    ]
    tests, j = nr.balances(q, h)
    assert not tests.any() and not q.sum(axis=-1).any()
    assert not h.sum(axis=-1).any() and q.any()
    np.testing.assert_array_equal(flow, j)
    # A uniform energy minimum alone leaves this local improvement free.
    phi = nr.stress.letter(3) - n.ID / 2
    dq = np.zeros_like(q)
    dq[:, 1] = dq[:, 3] = phi
    dq[:, 2] = -2 * phi
    dh = np.zeros_like(h)
    for k, gate in enumerate(nr.GATES):
        dh[k, 2] = n.pull(gate, phi) + n.pull(nr.GATES[1 - k].conj().T, phi) - 2 * phi
    bad, moving = nr.balances(dq, dh)
    assert not bad.any() and moving.any()
    assert not dq.sum(axis=1).any() and not dq.sum(axis=(-2, -1)).any()
    assert dq.sum(axis=-1).any()


def test_response_is_the_derivative_at_every_site():
    for k, gate in enumerate(nr.GATES):
        q, _, h = nr.stress.frame(k)
        for i in range(1, 6 - 1):
            a, b = (i - 1, i) if (i - 1) % 2 == k else (i, i - 1)
            read = [n.pull(np.linalg.matrix_power(n.T[b], s), n.P[a]) for s in range(4)]
            pressure = read[2] - read[1] + read[3]
            np.testing.assert_array_equal(h[i], pressure)
            np.testing.assert_array_equal(q[i], pressure + read[0] + n.P[b])
            # All active odd analyzers commute with the native visit.
            np.testing.assert_array_equal(n.pull(gate, read[0]), read[0])


def test_native_histograms_probe_and_withheld_visit():
    homes = [1370901816, 1370901768, 1370899716, 1370899719, 1370899718, 1370899724]
    bonds = [(homes[i], homes[i + 1]) for i in (1, 3, 0, 2, 4)]
    guide = Sector(bonds, dict(zip(homes, (0, 4) * 3, strict=True)), [-1] * 5)
    assert guide.layers == ((0, 1), (2, 3, 4))
    assert np.ptp(guide.electric) == 0

    def ket(word):
        labels = dict(zip(homes, map(int, word), strict=True))
        return np.eye(20)[guide.words.index(tuple(labels[x] for x in guide.owners))]

    # Terminal simultaneous projective answers including the even branch.
    def law(psi, active):
        branches = [psi]
        for edge in active:
            branches = [
                (v + s * v[guide.swaps[edge]]) / 2 for v in branches for s in (1, -1)
            ]
        return np.array([np.vdot(v, v).real for v in branches])

    a = expm(-1j * guide._generator(guide.layers[1]))
    pulse = guide._generator((3,))
    x, y, z = map(ket, nr.WORDS)
    hist = []
    for sign, name in [(1, "positive_i"), (-1, "negative_i")]:
        psi = (x - y + sign * 1j * z) / np.sqrt(3)
        record = nr.held()[name]
        a0 = law(a.conj().T @ psi, guide.layers[1])
        visits = [guide.evolve(t, psi) for t in range(4)]
        hist.append(
            np.concatenate(
                [a0] + [law(v, guide.layers[t % 2]) for t, v in enumerate(visits[:3])]
            )
        )

        def read(delta):
            return law(expm(-1j * delta * pulse / (np.pi / 2)) @ psi, [1])[1]

        expected = [float(Fraction(c)) for c in record["p45_after_extra_34"]]
        np.testing.assert_allclose(
            [read(j * np.pi / 2) for j in range(4)], expected, atol=1e-13, rtol=0
        )
        step = 1e-5
        np.testing.assert_allclose(
            (read(step) - read(-step)) / (2 * step), -sign / 6, atol=2e-10, rtol=0
        )
        held = law(visits[3], [2])[1]
        np.testing.assert_allclose(
            held, float(Fraction(record["predicted_12"])), atol=1e-13, rtol=0
        )
        np.testing.assert_allclose(held, 1 / 3 + sign / 6, atol=1e-13, rtol=0)
    np.testing.assert_allclose(*hist, atol=1e-13, rtol=0)
