"""Verify pulse calibration as full effects, then exact temporal weights."""

import json

import numpy as np

from . import prompt as m


def test_operators():
    eye = np.eye(27)
    ids = np.arange(27).reshape(3, 3, 3)
    A, B = [eye[ids.swapaxes(i, i + 1).ravel()] for i in (1, 0)]
    k = 7 * eye - 3 * (A + B) - A @ B @ A - 1j * (B @ A - A @ B)  # 14 Q
    gates = m.a.layer_matrices()
    for i, (sender, det, link) in enumerate([(2, 0, B), (0, 2, A)]):
        # Actual single-colour effects propagated backwards, then contract
        # with the new sender's stock and discard its previous colour.
        total = np.zeros((2, 27, 27), complex)
        for x in m.v.settings():
            h = np.kron(np.eye(3**det), np.kron(x, np.eye(3 ** (2 - det))))
            for g in gates[[1 - i, i]]:
                h = g.conj().T @ h @ g
            for j, stock in enumerate([np.eye(3) / 3, x]):
                t = h.reshape((3,) * 6)
                v = np.tensordot(t, stock, axes=([sender, sender + 3], [1, 0])).reshape(
                    9, 9
                )
                total[j] += m.a.lift(v, 1 - i) / 12
        np.testing.assert_allclose(total[0], eye / 3, atol=2e-14, rtol=0)
        np.testing.assert_allclose(
            total[1], (13 * eye - 3 * link) / 24, atol=2e-14, rtol=0
        )

    # Effects for p[n−1], on a common integer denominator 128.
    v = eye
    effects = []
    for n in range(7):
        swap = (B, A)[n % 2]
        effects.append((v.conj().T @ (eye - swap) @ v) * 2 ** (6 - n))
        v = (eye + 1j * (A, B)[n % 2]) @ v
    e = effects
    assert np.array_equal(2 * e[0] + 3 * e[1] + 2 * e[2], 64 * k)
    assert np.array_equal(16 * e[0] + 15 * e[4] + 4 * e[6], 5 * 64 * k)
    # Both quadratures occur even with support restricted to the 26.
    p = 6 * eye - (eye - A - B - A @ B @ A + A @ B + B @ A)
    projections = [p @ (14 * e[i] - 128 * k) @ p for i in (0, 2)]
    x, y = projections
    assert np.vdot(x, x).real * np.vdot(y, y).real > np.vdot(x, y).real ** 2


def test_records():
    r = m.run()
    m.d.check(r, json.loads(m.OUT.read_bytes()))
    trial = r["trials"]
    for word in ("211", "112", "reference"):
        q = m.c.prepare()[1] @ m.c.SPECTRUM if word == "reference" else 2 / 7
        for key in ["either_end", "fixed_12_to_0"]:
            np.testing.assert_allclose(
                trial[word][key], [1 / 3, (5 + 3 * q) / 12], rtol=0, atol=2e-14
            )
        hits = np.array(trial[word]["blank_tag_by_delay_lag"])
        np.testing.assert_allclose(hits[:, :2, 0], hits[:, :2, 1], rtol=0, atol=2e-14)
    for word, contrast in [("211", 5 / 16), ("112", 1 / 8)]:
        blank, tag = trial[word]["blank_tag_by_delay_lag"][0][2]
        assert abs(1.5 * (tag - blank) - contrast) < 1e-14
