"""Independent source and channel controls for the common-volume question."""

import json
from itertools import permutations

import numpy as np

from . import boundary_volume as b
from .history_check import compare

DATA = json.loads(b.OUT.read_bytes())


def value(key):
    return np.array(DATA[key]) / b.SCALE


def test_receipt_and_histograms():
    compare(
        b.read(),
        DATA,
        (
            "alpha",
            "gains_by_sender",
            "held",
            "outer_capacity",
            "slope_ratios",
            "matched_minus_rival_slope",
            "slopes_uniform_matched",
        ),
    )
    prior = json.loads(b.r.OUT.read_bytes())
    for key, d in zip(
        ("uniform", "matched"), value("slopes_uniform_matched"), strict=True
    ):
        assert (
            np.max(abs(d - np.array(prior["cases"][key]["slope"]) / prior["scale"]))
            < 2e-10
        )
        assert np.min(d) > 0


def test_complete_output():
    states, a, c = b.mixtures()
    W = a[b.WORDS.T.flatten()]
    for state, gains in zip(states, value("gains_by_sender")[:3], strict=True):
        assert np.max(abs(W @ state @ W.conj().T - state)) < 1e-13
        bank = (state, a @ state @ a.conj().T)
        for i, j in permutations(range(5), 2):
            n = abs(i - j)
            # Held complex ray, full reduced output incl coherences.
            y = b.output(bank, i, j, b.HELD)
            gain = gains[i, j]
            prediction = (1 - gain) * np.eye(3) / 3 + gain * np.outer(
                b.HELD, b.HELD.conj()
            )
            assert np.max(abs(y - prediction)) < 1.0e-10
            early = b.output(bank, i, j, b.HELD, stop=n - 1)
            assert np.max(abs(early - np.eye(3) / 3)) < 1.0e-12
            if n == 1:
                assert gain == 0.5
            else:
                assert 0.007 < gain < 0.241
    assert np.max(abs(c @ a - W @ W)) < 1e-14
    ref, uniform, *_ = value("gains_by_sender")
    mask = abs(np.subtract.outer(np.arange(5), np.arange(5))) >= 2
    assert (uniform - ref)[mask].min() > 0.031


def test_broadcast_and_replacement():
    eye = np.eye(3)
    psi = b.HELD
    pure = np.outer(psi, psi.conj())
    copies = (np.kron(eye / 3, pure) + np.kron(pure, eye / 3)) / 2
    for i, j in ((0, 2), (1, 3)):
        assert np.allclose(
            np.trace(copies.reshape(3, 3, 3, 3), axis1=i, axis2=j), (eye / 3 + pure) / 2
        )
    # At gain 1/4 the four equally likely bases realize the full channel.
    devices = list(b.r.f.v.settings())
    for i, j in np.ndindex(3, 3):
        x = np.zeros((3, 3))
        x[i, j] = 1
        out = sum(np.trace(q @ x) * q for q in devices) / 4
        assert np.max(abs(out - (x + eye * np.trace(x)) / 4)) < 1e-14
    for d in (2, 3):
        bell = np.eye(d).ravel() / np.sqrt(d)
        ab = np.kron(np.outer(bell, bell), np.eye(d))
        perm = np.arange(d**3).reshape((d,) * 3).swapaxes(1, 2).ravel()
        assert (
            abs(np.linalg.eigvalsh(ab + ab[np.ix_(perm, perm)])[-1] - (1 + 1 / d))
            < 1e-12
        )


def test_held_and_tangent():
    alpha = value("alpha")
    ref, u, m = value("gains_by_sender")[:3]
    assert abs(alpha - (m[0, 4] - ref[0, 4]) / (u[0, 4] - ref[0, 4])) < 4e-9
    held = value("held")
    assert abs(held[2, 0] - held[3, 0]) < 1e-9
    assert np.min(abs(held[2, 1:] - held[3, 1:])) > 0.006
    (r, u, m), a, c = b.mixtures()
    change = m - r - alpha * (u - r)
    for sign in (-1, 1):
        x = r + sign * 0.1 * change
        assert abs(x.trace() - 1) < 1e-13
        assert np.max(abs(c @ a @ x @ a.conj().T @ c.conj().T - x)) < 1e-13
        eig = np.linalg.eigvalsh(x)
        assert eig.min() > -1e-13 and eig[-192] > 3e-5
        assert abs(b.gains(x)[0, 4] - ref[0, 4]) < 1e-9
    assert abs(value("matched_minus_rival_slope")[-1] + 0.00453345) < 1e-8


def test_volume_allowance():
    v, w = value("slopes_uniform_matched")[:, -1]
    ref, u, m = value("gains_by_sender")[:3, 0, 4]

    def bounds(n, d, err):
        return (n - err) / (d + err), (n + err) / (d - err)

    a, b0 = bounds(m - ref, u - ref, 3.001e-5)
    x, y = bounds(w, v, 1.11e-5)
    assert 0.1243 < a < b0 < 0.1259 and 0.0264 < x < y < 0.027
    assert (v - 1.11e-5) * a - (w + 1.11e-5) > 0.00447
