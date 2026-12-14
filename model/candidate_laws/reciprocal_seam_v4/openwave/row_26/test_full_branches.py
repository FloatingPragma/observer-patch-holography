import numpy as np
import pytest
from scipy.linalg import schur

from . import full_branches as m
from . import live_source as src


def test_integer_calibration_and_ordinary_contact_identities():
    data = m.read()
    fresh = m.check(m.generate())
    for key in ("B", "xy", "Q", "ranks", "double"):
        assert data[key] == fresh[key]
    data["witness"][1]["v"][2][0] += 100
    with pytest.raises(AssertionError):
        m.check(data["witness"])
    assert data["double"] == [12, 13]
    # Independent binary block. No alternating branch, Q from right then left.
    f, t, _, _, _ = m.base.operators()
    ids = [i for i in range(32) if i.bit_count() == 2]
    u, v, w, x = [src.o.swaps(2)(i, i + 1)[np.ix_(ids, ids)] for i in range(4)]
    q = 7 * np.eye(10) - v - w - v @ w @ v - (t + t.conj().T) / 2
    for op in (u - x, v - w, q - 7 * np.eye(10) + u + 6 * w):
        power = np.eye(10)
        for _ in range(10):
            assert np.trace(op @ power) == 0
            power = power @ (f / 4)


def test_direct_full_sweep_with_degeneracy():
    d = m.read()
    _, (a, b) = src.inputs()
    t, U = schur(b @ a, output="complex")
    eig = t.diagonal()
    raw = m.base.read()["witness"] + d["witness"]
    z = [complex(*r["z"]) / m.UNIT for r in raw]
    for i in d["double"]:
        z[i] = -1
    X, Y = [(np.eye(243) - src.o.swaps(3)(i, i + 1)) / 2 for i in (0, 2)]
    q = (X + 6 * Y) / 7
    for i, val in enumerate(z):
        u = U[:, abs(eig - val) < 1e-8]
        if i in d["double"]:
            assert u.shape[1] == 12
            w, c = np.linalg.eigh(u.conj().T @ q @ u)
            u = u @ c[:, abs(w - d["Q"][i] / m.SCALE) < 1e-7]
        assert u.shape[1] == d["ranks"][i]
        rho = u @ u.conj().T / u.shape[1]
        probs = src.branch_meter(rho)[1]
        for key, test in (
            ("B", np.r_[probs, 1 - probs.sum()]),
            ("xy", [np.vdot(X, rho).real, np.vdot(Y, rho).real]),
            ("Q", np.vdot(q, rho).real),
        ):
            np.testing.assert_allclose(
                test, np.array(d[key][i]) / m.SCALE, atol=1e-9, rtol=0
            )
