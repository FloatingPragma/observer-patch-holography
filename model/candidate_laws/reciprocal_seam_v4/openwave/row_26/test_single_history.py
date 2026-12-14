"""Check the integer decoder against a basis of physical stationary mixtures."""

import json
import numpy as np
from sympy import I, Matrix, eye

from .history_check import compare
from . import single_history as h
from . import history_entropy


def test_every_spectral_projector():
    readings, _ = history_entropy.calibration()
    x, y = h.decode(h.moments(19))
    # For each spectral line the central returns solve the whole stationary problem.
    assert np.linalg.matrix_rank(readings[:, :10], tol=1e-10) == 10
    assert np.linalg.matrix_rank(readings[:, :9], tol=1e-10) == 9
    assert (
        np.max(
            abs(readings[:, h.QUIET] @ np.array(y, float) - (3 - 4 * readings[:, 1]))
        )
        < 1e-12
    )
    a, _ = h.decode(h.moments(19), h.FAST)
    assert (
        np.max(
            abs(
                readings[:, h.QUIET] @ np.array(x, float)
                - readings[:, :10] @ np.array(a, float)
            )
        )
        < 1e-12
    )


def test_cyclic_restriction():
    words = [n for n in range(32) if n.bit_count() == 2]
    v = eye(10)
    for i in (0, 2, 1, 3):
        p = h.family.o.swaps(2)(i, i + 1)[np.ix_(words, words)].astype(int)
        v = (eye(10) + I * Matrix(p.tolist())) @ v
    # Image modulo 5 with i mapped to 2.
    z = v.subs(I, 2)
    cols = Matrix.hstack(*[(z**n)[:, 0] for n in range(10)])
    assert int(cols.det()) % 5


def test_controls_and_rates():
    data = h.read()
    compare(json.loads(h.OUT.read_bytes()), data, ("returns", "inferred", "separate"))
    rows = data["trials"]
    a, b = rows["control_plus"], rows["control_minus"]
    assert a["returns"][:9] == b["returns"][:9]
    assert abs(a["returns"][9] - b["returns"][9]) > 0.013 * h.SCALE
    assert abs(a["inferred"][0] - b["inferred"][0]) > 0.07 * h.SCALE
    for key in ("same_triples", "odd_second_link"):
        trial = rows[key]
        assert (
            max(
                abs(x - y)
                for x, y in zip(trial["inferred"], trial["separate"], strict=True)
            )
            > 0.008 * h.SCALE
        )


def test_other_stationary_mixture():
    # A fresh positive weight polynomial, distinct from calibration trials.
    plane = h.family.o.mean_plane()
    _, (a, b) = h.family.inputs()
    f = b @ a
    u = np.linalg.matrix_power(f, 7) + 1j * np.eye(243)
    h0 = plane @ u @ u.conj().T
    rho = h0 / np.trace(h0)
    r = h.signals(rho, (a, b))
    obs = h.estimates(r, h.decode(h.moments(19))[0])
    direct = h.family.branch_meter(rho) @ h.family.o.patch.SPECTRUM
    np.testing.assert_allclose(obs[2:], direct, rtol=0, atol=1e-13)
    # No exchange assumption in the comparison of this independent rotated basis.
    z = np.exp(
        2j * np.pi * np.arange(3)[:, None] * np.arange(3)[None, :] / 3
    ) / np.sqrt(3)
    m = np.kron(np.kron(np.eye(9), z), np.eye(9))
    np.testing.assert_allclose(
        r,
        h.signals(m @ rho @ m.conj().T, (m @ a @ m.conj().T, m @ b @ m.conj().T)),
        rtol=0,
        atol=1e-13,
    )
