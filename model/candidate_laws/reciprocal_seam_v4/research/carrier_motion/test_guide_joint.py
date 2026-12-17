"""Independent diagonalization before combining the two windows."""

import json

import numpy as np
from scipy.linalg import eigh, toeplitz

from ...openwave.row_26 import thermal_transfer
from . import guide_joint
from . import guide_wien as wien


def saved():
    return json.loads((wien.HERE / "guide_joint.json").read_text())


def full(tape, n):
    local, away = [toeplitz(tape[j, j, :n]) for j in range(2)]
    cross = toeplitz(tape[0, 1, :n], tape[1, 0, :n].conj())
    C = np.block([[local, cross], [cross.conj().T, away]])
    t, cols = eigh(C, C.real, driver="gv")
    assert t[0] > 0 and t[-1] < 2
    # The real modular action need not leave the separate windows invariant.
    frequency = np.log((2 - t) / t)
    b = cols.conj().T @ C.real
    U = (cols * np.exp(1j * frequency / 16)) @ b
    np.testing.assert_allclose(U.imag, 0, atol=1e-9)
    np.testing.assert_allclose(U.T @ C @ U, C, atol=2e-9)
    assert np.linalg.norm(U[:n, n:]) > 0.1

    x = frequency[:n]
    s = (np.arange(n) + 0.5) / n
    r = np.log(s / (1 - s)) / (2 * np.pi)
    f = (4 * s * (1 - s)) ** 2 * np.exp(1j * x[:, None] * r)
    a, d = [(f * m).sum(axis=1) for m in np.hsplit(b[:n], 2)]
    weights = np.array([abs(a) ** 2, abs(d) ** 2, (a * d.conj()).real])
    # 30 z^2 (1-z)^2 integrates to one for z in [0,1].
    z = np.clip(x - 0.5, 0, 1)
    gain = (abs(a) ** 2) @ (30 * z**2 * (1 - z) ** 2 * (2 - 2 * t[:n]))
    return weights @ (t[:n] * (n * np.sin(x / n)) ** 2) / gain


def test_joint_clock_on_both_windows():
    tape = thermal_transfer.readings()
    data = json.loads(wien.SOURCE.read_bytes())["probabilities"]
    for i, j in [(0, 0), (0, 1), (1, 0), (1, 1)]:
        k = "AA" if i == j else "AB" if i == 0 else "BA"
        np.testing.assert_allclose(
            tape[i, j], wien.clock.read(data, k)[0][:768], rtol=0, atol=2e-14
        )
    for n in (96, 192):
        row = saved()["readings"][str(n)]
        np.testing.assert_allclose(
            full(tape, n), [row["local"], row["local"], row["transmission"]], rtol=1e-8
        )


def test_contrast_and_replay():
    r = saved()
    assert r["source"] == wien.digest(wien.SOURCE) and r["manifest"] == wien.digest(
        wien.MAN
    )
    assert r["independent"]["disagreement"] == 1.0
    assert r["independent"]["transmission"] == 0.0
    e, d = wien.signs()
    data = json.loads(wien.SOURCE.read_bytes())["probabilities"]
    rev = wien.clock.read(data, "BA")[0]
    last = 1.0
    for key, row in r["readings"].items():
        trial = guide_joint.joint(e * d, rev, int(key))
        np.testing.assert_allclose(
            [trial[a] for a in row], list(row.values()), rtol=1e-6
        )
        assert 0 < row["disagreement"] < last
        last = row["disagreement"]
    assert 0.0577 < last < 0.0578
