"""Forward selector construction, local-join witnesses, alias and signal controls."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import bridge_response as r
from . import local_join as j

DATA = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
LOCAL = json.loads(Path(j.__file__).with_suffix(".json").read_bytes())


def guide():
    s, a, v, _ = j.setup()
    price, e, steps, wait, b = j.controls(s, a, v)
    first = steps[1] @ steps[0]
    u, w = steps[2] @ first, wait @ first
    q, x = j.modes(u)
    k = (x * q) @ x.conj().T
    return u, v, w, k, price, q, e, x, b


def test_replay_witnesses():
    r.verify(r.read(), DATA)
    assert DATA["scale"] == 97 and DATA["unit"] == 10**8
    for name in ("plus", "minus"):
        a, b = DATA[name], LOCAL[name]
        stationary = np.dot(
            np.asarray(b["stationary"]) / j.UNIT,
            np.asarray(DATA["joined_angles"]) / j.UNIT,
        )
        impulse = 4 * DATA["scale"] * (a["constructive"] / j.UNIT - 0.5)
        assert a["which_arm"] == j.UNIT // 2
        assert abs(stationary - impulse - 8 * b["isolated_price_yes"] / j.UNIT) < 6e-6
    p = (DATA["minus"]["constructive"] - DATA["plus"]["constructive"]) / j.UNIT
    assert 0.000201 < p < 0.000202


def test_superpositions_and_arms():
    u, v, w, k, price, q, e, x, b = guide()
    short = v.T @ w @ v
    port = r.response(u, v, short, k, price)
    assert port["scale"] == DATA["scale"]
    assert port["min_chord"] > 0.000702 and port["residual"] < 1e-9
    # Group equal isolated sums in the actual ordered product basis.
    product = np.kron(b, b)
    sums = (e[:, None] + e).ravel()
    lines, groups = np.unique(sums.round(10), return_inverse=True)
    assert len(lines) == 19
    psi = np.zeros(36, complex)
    psi[[0, 10, 25, 35]] = [1, 1j, -1, -1j]
    psi /= 2
    impulse = np.zeros(90, complex)
    for g in range(len(lines)):
        mask = groups == g
        level = sums[mask][0]
        assert np.ptp(sums[mask]) < 1e-12
        y = v @ product[:, mask] @ (product[:, mask].conj().T @ psi)
        field = (u @ y - w @ y) / 2
        c = (q - level) / (np.exp(-1j * q) - np.exp(-1j * level))
        impulse += x @ (c * (x.conj().T @ field))
    pred = 0.5 + np.vdot(v @ psi, impulse).real / (2 * port["scale"])
    assert abs(pred - np.vdot(psi, port["effect"] @ psi)) < 1e-11
    assert abs(pred - 0.5) > 1e-4
    # Unpriced minus intensity has no sensitivity to a global phase on
    # the switched arm pair. The coherent comparison reverses about 1/2.
    assert abs((1 - pred) - (0.5 + np.vdot(v @ psi, -impulse).real / 194)) < 1e-12
    # Same two sweep matrices after adding a whole turn to all joined lines.
    other = r.response(u, v, w, k + 2 * np.pi * np.eye(len(k)), price)
    np.testing.assert_allclose(
        other["correction"] - port["correction"],
        2 * np.pi * np.eye(36),
        atol=1e-9,
        rtol=0,
    )
    with pytest.raises(ValueError, match="aliases"):
        r.response(short, np.eye(36), short, price + 2 * np.pi * np.eye(36), price)


def delays(angles):
    i, k = np.triu_indices(len(angles), 1)
    d = abs(np.angle(np.exp(1j * (angles[i] - angles[k]))))
    n = np.ceil(np.pi / (2 * d)).astype(int)
    y = np.cos(d * n)
    assert np.max(y) < 0
    # Each pair of delay records has this vanishing inner-product factor.
    z = np.exp(-1j * n * d)
    assert np.max(abs((1 - 2 * y * z + z**2) / (2 - 2 * y))) < 1e-13
    return 2 * n.sum()


def test_forward_delay_budget():
    _, _, _, _, _, q, e, _, _ = guide()
    sums = (e[:, None] + e).ravel()
    _, i = np.unique(sums.round(10), return_index=True)
    assert delays(q) == 46796
    assert delays(sums[i]) == 1372
    gap = np.abs(np.exp(-1j * q[:, None]) - np.exp(-1j * sums))
    assert gap[abs(q[:, None] - sums) >= np.pi].min() > 0.067
    # Effect sensitivity for fixed apparatus, including delay calibration.
    assert 2 * 97 * (2 * 46796 + 1372 + 2) * 1e-10 < 0.00185


def test_history_comparison():
    u, v, w, k, price, *_ = guide()
    r3 = r.response(u, v, w, k, price, counts=(1, 64, 2048))
    assert r3["scale"] == 32 and r3["residual"] < 1e-8
    np.testing.assert_allclose(
        r3["correction"],
        r.response(u, v, v.T @ w @ v, k, price)["correction"],
        atol=1e-8,
        rtol=0,
    )
    with pytest.raises(ValueError, match="delays alias"):
        r.response(
            np.eye(2),
            np.eye(2),
            -np.eye(2),
            np.zeros((2, 2)),
            np.pi * np.eye(2),
            counts=(2,),
        )
