"""Independent path sum, unread-label controls, source swaps and calibration."""

from math import pi

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.material import (
    read as m,
)


def test_committed():
    assert m.r.m.matches(m.HERE / "readings.json", m.run())


def exchange(t):
    words = np.full((4, 4), 1)
    np.fill_diagonal(words, 5)
    writes = np.vstack([np.zeros(3), 4 * np.eye(3)])
    H = np.zeros((4, 4))
    for j, labels in enumerate(words):
        for k in range(1, 4):
            word = labels.copy()
            op = m.r.swap_term(int(word[0]), int(word[k]))
            word[0], word[k] = op.left, op.right
            i = int(np.flatnonzero(word == 5)[0])
            assert np.array_equal(word, words[i])
            np.testing.assert_array_equal(
                writes[i] - writes[j], np.eye(3)[k - 1] * op.flux
            )
            H[j, j] += 0.5
            H[i, j] -= 0.5
    return expm(-1j * t * H), writes


def counts(U, w, V, angle):
    # First exposure, free seam pricing, second exposure, no sorting on exits.
    incoming = np.array([1, -1, 0]) * angle / m.GAIN - 1
    phase = np.exp(-1j * np.sum((w + incoming) ** 2, axis=1) / 108)
    x = U[:, 0] * phase
    rho = np.outer(x, x.conj()) * V
    out = []
    for copies in ((), (1,), (2,), (1, 2)):
        v = rho.copy()
        for i in copies:
            v[i, :] = v[:, i] = 0
            v[i, i] = rho[i, i]
        y = (U @ v @ U.conj().T).diagonal().real
        assert abs(sum(y) - 1) < 1e-14
        out.append([y[0], y[1] - y[2]])
    return np.array(out)


def split(readings):
    full, x, y, both = readings
    return np.array([x + y - 2 * both, full - x - y + both])


def test_transfer_from_two_local_contrasts():
    rng = np.random.default_rng(7501)
    for d, p, C, f, g, ls, arms in m.r.panels():
        center, *_ = m.PANELS[d["face"][0]]
        edges, rows, (s, b) = m.star(
            p, C, center, m.r.send.step(p, arms[1]), m.r.send.step(p, arms[0])
        )
        pilot, source = map(lambda z: m.GAIN * float(z), (b, s))
        lower, upper, _ = m.intervals(p, rows)
        # Independent spectral check on a principal compression. It need
        # not give the physical spectrum of the unknown continuation.
        H = (C * (6 / np.array(p["corners"]))) @ C.T
        ev, B = np.linalg.eigh(H)
        assert ev[-1] < 9 + 1e-10
        _, w = exchange(2)
        lift = np.array([sign * B[i] for i, sign, _ in edges])
        x = (
            (w @ lift)
            * np.power(np.where(ev > 1e-10, ev, 0) / (1 - ev / 36), 0.25)
            * 3
            / 54
        )
        V = np.exp(-np.sum((x[:, None] - x[None, :]) ** 2, axis=2) / 2)
        assert (V >= lower - 1e-12).all() and (V <= upper + 1e-12).all()
        for t in (2, 2 + 2 * pi, rng.uniform(0.5, 3)):
            U, w = exchange(t)
            clean = counts(U, w, V, 0)[:, 0]
            direct = (counts(U, w, V, pilot) - counts(U, w, V, -pilot))[:, 1] / 2
            k, j = split(clean), split(direct)
            calc = m.transfer(t, V, source, pilot, 0, 1)
            np.testing.assert_allclose(k, calc["central_off"], atol=1e-14, rtol=0)
            np.testing.assert_allclose(j, calc["signed_off"], atol=1e-14, rtol=0)
            # Arbitrary symmetric mixtures, including a large pulse.
            for law in ([(source, 1)], [(source, 0.4), (1.375, 0.3), (0, 0.3)]):

                def bank(q):
                    return sum(
                        p * counts(U, w, V, q + h * ang) / 2
                        for ang, p in law
                        for h in (-1, 1)
                    )

                loaded = bank(0)[:, 0]
                signed = (bank(pilot) - bank(-pilot))[:, 1] / 2
                expected = 4 * sum(j * (split(loaded) / k - 1))
                assert abs(expected - 4 * (signed[0] - direct[0])) < 1e-14
                assert abs(signed[-1]) < 1e-14
                if len(law) == 1:
                    assert abs(expected - calc["transmitted_change"]) < 1e-14


def test_shared_return_and_resolving_leaf():
    A, w = exchange(2)
    B, _ = exchange(2 + 2 * pi)
    V = np.ones((4, 4))
    for a in (0.0, 0.05, -0.4, 1.1):
        x, y = [counts(U, w, V, a) for U in (A, B)]
        np.testing.assert_allclose(x[:, 0], y[:, 0], atol=1e-14, rtol=0)
        r, s = [counts(U, w, V, -a) for U in (A, B)]
        np.testing.assert_allclose((x - r)[:, 1], -(y - s)[:, 1], atol=1e-14, rtol=0)
    assert abs(A[1, 1]) ** 2 > 0.55 and abs(B[1, 1]) ** 2 < 0.42
