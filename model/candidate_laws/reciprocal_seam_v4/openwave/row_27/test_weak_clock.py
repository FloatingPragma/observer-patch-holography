"""Bilateral pulses, all colour inputs, and the delayed source measurement."""

from itertools import product
import json
from math import asin, sqrt

import numpy as np

from . import weak_clock as w
from ..row_26 import one_visit


DATA = json.loads(w.OUT.read_bytes())
SWAP = np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]
eye = np.eye(3)


def kraus(sign, way):
    # Actual turn on the input and the private trit. Use every memory answer.
    u = sqrt(1 - w.ETA) * np.eye(9) + 1j * way * sqrt(w.ETA) * SWAP
    p = (1 + sign * w.Z) / 3
    return (
        (u.reshape(3, 3, 3, 3) * np.sqrt(p)[None, None, None, :])
        .transpose(1, 3, 0, 2)
        .reshape(9, 3, 3)
    )


def test_contact():
    # Every 9x9 input, both orders. The other sender can use either bit.
    hit = np.diag((1 + w.NU * w.Z) / 2)
    for f in [0, np.pi / 6, np.pi / 4]:
        u = np.cos(f) * np.eye(9) + 1j * np.sin(f) * SWAP
        for i, b in product(range(2), w.SIGNS):
            op = np.kron(eye, hit) if i == 0 else np.kron(hit, eye)
            raw = u.conj().T @ op @ u
            scores = []
            for a in w.SIGNS:
                effect = np.zeros_like(raw)
                for x, y in product(w.SIGNS, repeat=2):
                    k, h = kraus(a, x), kraus(b, y)
                    both = np.kron(k[:, None], h[None, :]).reshape(81, 9, 9)
                    if i:
                        both = SWAP @ both @ SWAP
                    effect += (
                        np.sum(both.conj().transpose(0, 2, 1) @ raw @ both, axis=0) / 4
                    )
                scores.append(effect)
            expected = np.sin(f) ** 2 * 2 * w.NU * w.ETA / 3
            np.testing.assert_allclose(
                scores[1] - scores[0], expected * np.eye(9), atol=1e-15, rtol=0
            )
    assert DATA["hit_excess"] == 1 / 393216


def test_sender_coherence():
    v = np.array([1, 0, 1]) / sqrt(2)
    sample = np.outer(v, v)
    rho = np.kron(sample, np.eye(243) / 243)
    ys = []
    for way in w.SIGNS:
        k = kraus(1, way)
        direct = sum(x @ sample @ x.conj().T for x in k)
        x = w.channel(rho, 0, 1, way).reshape(3, 243, 3, 243)
        np.testing.assert_allclose(
            np.trace(x, axis1=1, axis2=3), direct, atol=2e-15, rtol=0
        )
        ys.append(-2 * direct[0, 2].imag)
        # Neither a sign nor the full-rank read erases an input direction.
        assert (
            np.linalg.svd(sum(np.kron(y, y.conj()) for y in k), compute_uv=False).min()
            > 0.999
        )
        assert (1 - w.NU) > 0
    assert abs(ys[0] - ys[1]) > 0.0208 and abs(sum(ys)) < 1e-14


def test_raw_source():
    # Distinct trits and projective readings on the full unfiltered input.
    # A stop after four visits is short enough to follow without block powers.
    x = w.round_trip(w.round_trip(w.marker("inner")))
    slots = np.moveaxis(w.six.GRID, (2, 3), (0, 1)).reshape(9, -1)
    pair = sum(x[np.ix_(i, i)] for i in slots.T)
    match = 0.0
    for basis in one_visit.bases():
        for ray in basis.T:
            v = np.kron(ray, ray)
            match += np.vdot(v, pair @ v).real / 4
    assert abs(-2 * match - DATA["odd_slopes"]["inner"]["final"][0][2]) < 2e-13
    assert abs(np.trace(x)) < 1e-13
    assert abs(w.round_trip(np.eye(729)) - np.eye(729)).max() < 3e-15


def test_pooled_budget():
    e = 20 * (2 * w.ETA + asin(w.NU) ** 2 / 2)
    assert e < 0.01954
    for name, arm in w.six.launches():
        if name == "dephased":
            continue
        diff = arm - np.eye(6) / 6
        assert np.linalg.norm(diff, ord="nuc") < 1 + 1e-14
        for u in [w.six.A, w.six.B]:
            np.testing.assert_allclose(u @ diff @ u.conj().T, diff, atol=1e-15, rtol=0)
        row = DATA["odd_slopes"][name]
        assert abs(np.array(row["final"]) - row["initial"]).max() < e / 2


def test_replay():
    d = w.report()
    for key in [
        "chart",
        "impulse_receipt_sha256",
        "separation",
        "sender_fraction",
        "receiver_strength",
    ]:
        assert d[key] == DATA[key]
    for label, row in DATA["odd_slopes"].items():
        for key in ("initial", "final"):
            np.testing.assert_allclose(
                d["odd_slopes"][label][key], row[key], atol=2e-9, rtol=0
            )
    assert d["separation"] == [2, 16, 2**20]
    assert sum(len(k) ** 2 for k in w.GROUPS) < 729**2
    for n in w.GAPS[:2]:
        a = w.marker("outer")
        repeated = a.copy()
        for _ in range(n // 2 - 1):
            for h in (w.wall.A, w.wall.B):
                repeated = w.wall.turn(w.wall.turn(repeated, h).conj().T, h).conj().T
        np.testing.assert_allclose(
            w.unobserved(a, w.powers(n)), repeated, atol=1e-13, rtol=0
        )
