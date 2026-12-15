"""Independent short and extended predictions for a charge-transfer detector."""

import json

import numpy as np
from scipy.linalg import expm

from . import transfer_vertex as v

DATA = json.loads(v.OUT.read_bytes())
CLOCK = json.loads(v.GAPS.read_bytes())["panels"]


def test_replay():
    actual = v.report()
    for x, y in zip(actual.pop("trials"), DATA["trials"], strict=True):
        for k in x:
            assert np.max(abs(np.array(x[k]) - y[k])) <= int(k != "field")
    assert actual == {k: d for k, d in DATA.items() if k != "trials"}


def test_induced_amplitude_from_holding_price():
    g = np.pi / 4
    q = np.exp(-2j * g)
    z = np.array([-1j, 1, 1j])
    for row, ref in zip(DATA["trials"], CLOCK, strict=True):
        assert row["field"] == ref["field"]
        w = g + np.mean(ref["reading"]["clock_gap"]) / 2
        t = (g * np.sin(w) / w) ** 2
        c = 1 - 2 * t
        assert 0 < c < 0.000605
        first = v.memory(v.matrix(row, "held"))[:, 1, 0]
        prediction = -q * t * (1 + z * q) / (1 - c * z * q)
        observed = z[:, None] ** np.arange(4) @ first
        np.testing.assert_allclose(observed, prediction, rtol=0, atol=2e-9)
        assert abs(observed[0]) < 7e-10 and abs(abs(observed[-1]) - 1) < 2e-9
        assert abs(v.matrix(row, "parked")[1, 0]) == 0


def test_recover_prices_and_held_changes():
    i, j = np.indices((8, 8))
    for row in DATA["trials"]:
        pilot = v.matrix(row, "pilot")
        h = np.linalg.norm(pilot) / np.sqrt(8)
        assert h > 0.264
        u = pilot / h
        np.testing.assert_allclose(u.conj().T @ u, np.eye(8), rtol=0, atol=2e-9)
        assert abs(u[:, 0]).min() * abs(u[0]).min() > 0.040
        for name in ("crossed", "separate", "shared"):
            m = v.matrix(row, name)
            s = np.linalg.svd(m, compute_uv=False)
            phase = v.resolve(row, name)
            coeff = np.fft.fft2(phase).diagonal() / 64
            if name == "shared":
                assert s[1] > 0.00424
                price = np.cos((i + j) * np.pi / 2) / 108
                expected = price - price[:1, :] - price[:, :1] + price[0, 0]
                np.testing.assert_allclose(phase, expected, rtol=0, atol=5e-9)
                np.testing.assert_allclose(
                    coeff[1:4], [0, 1 / 216, 0], rtol=0, atol=3e-10
                )
            else:
                assert s[1] < 3e-10 and np.max(abs(phase)) < 5e-9
                # Stable complex filter gains on each input and each output.
                gain = (1 + i / 10) * (1 - j / 20) * np.exp(1j * (i * i - j))
                assert np.linalg.svd(m * gain, compute_uv=False)[1] < 6e-10


def test_rank_witness_on_one_cell():
    # Pulse immediately after each count. End-only gains cannot change rank.
    for row in DATA["trials"]:
        d = (2 * row["field"] + 3) / 72
        g = np.pi / 4
        w = np.hypot(d, g)
        t = (g * np.sin(w) / w) ** 2
        turn = expm(-1j * np.array([[g - d, -g], [-g, g + d]]))
        for lam in (0, 1 / 108):
            u = np.diag([1, 1, 1, np.exp(-1j * lam)]) @ np.kron(turn, turn)
            assert abs(np.linalg.det(u[:2, ::2])) < 1e-14
            det = abs(np.linalg.det((u @ u)[:2, ::2]))
            assert abs(det - 2 * t * (1 - t) * abs(np.sin(lam / 2))) < 1e-14
            if lam:
                assert det > 0.00231
