"""Blind timing change, current conservation and pilot-only forecasts."""

import json
from math import cos, pi

import numpy as np
from scipy.linalg import expm, schur

from . import line_vertex as lv

DATA = json.loads(lv.OUT.read_bytes())
SOURCE = json.loads(lv.m.OUT.read_bytes())
PILOT = {r["field"]: r for r in DATA["pilot"]}
RHO = {r["field"]: lv.m.read(r)[2] for r in SOURCE["active"]}


def test_receipt_and_visits():
    data = json.loads(json.dumps(lv.report()))
    assert (
        data.pop("manifest_sha256")
        == DATA["manifest_sha256"]
        == "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6"
    )
    for key in ("active", "pilot", "shift"):
        for raw, calc in zip(
            np.atleast_1d(DATA[key]), np.atleast_1d(data.pop(key)), strict=True
        ):
            assert raw["field"] == calc["field"]
            for name in ("training", "held"):
                assert np.max(abs(np.array(raw[name]) - calc[name])) <= 1
    assert data == {
        k: v
        for k, v in DATA.items()
        if k not in ("active", "pilot", "shift", "manifest_sha256")
    }
    assert lv.m.j.m.PATH[5:10] == tuple(lv.LEFT[::-1] + [1950, 1938])
    for row in DATA["pilot"] + DATA["active"] + [DATA["shift"]]:
        double = row not in DATA["pilot"]
        gain, v, r = lv.vectors(row, double, RHO[row["field"]] if double else 1)
        assert abs(gain) > 0.062
        assert (
            min(np.linalg.svd(v[i : i + 5 : 2], compute_uv=False)[-1] for i in [0, 1])
            > 0.269
        )
        assert max(abs(np.linalg.norm(v, axis=1) - 1)) < 2e-11
        h = lv.actions(v)
        assert abs(np.linalg.eigvalsh(h)).max() < 1.8
        np.testing.assert_allclose(lv.predict(h), r, atol=1e-9, rtol=0)
        # The three signed insertion amplitudes sum to the ordinary return.
        c = (r[:, 0:1] - r[:, 1:4]) / 2
        np.testing.assert_allclose(c.sum(axis=1), r[:, 0], atol=2e-11, rtol=0)
        assert abs(c[0, 2] - c[1, 2]) < 2e-11
        assert abs(c[1, 0] - c[2, 0]) < 2e-11


def test_unfitted_contact_transfer():
    for row in DATA["active"]:
        f = row["field"]
        _, v, hold = lv.vectors(row, True, RHO[f])
        _, p, _ = lv.vectors(PILOT[-3 - f], False, 1)
        a, b = lv.actions(v), lv.actions(p)
        price = -np.angle(RHO[f])
        projector = np.diag([1.0, 0.0, 0.0])
        # Forecast from only the complementary pilot and parked common phase.
        np.testing.assert_allclose(
            lv.predict(b + price * projector), hold, atol=1e-9, rtol=0
        )
        assert np.max(abs(a - b - price * projector)) < 2e-10
        # A second extraction needs no parked comparison or absolute carrier.
        # Unknown constant phases per visit contribute only scalar identities.
        for carrier in [1, np.exp(-0.21j)]:
            _, raw, _ = lv.vectors(row, True, carrier)
            raw_difference = lv.actions(raw) - b
            offset = raw_difference[:, 2, 2]
            residual = raw_difference - offset[:, None, None] * np.eye(3)
            assert np.max(abs(residual - projector / 6)) < 2e-10
        # Transfer into every pair of the independently measured pilot modes.
        lines, modes = schur(expm(-1j * b[1]) @ expm(-1j * b[0]), output="complex")
        angle = np.sort(-np.angle(lines.diagonal()))
        assert 0.79 < angle[1] - angle[0] < 0.91 and 1.34 < angle[2] - angle[1] < 1.56
        form = modes.conj().T @ projector @ modes
        assert np.min(abs(form)) > 0.19
        assert (
            np.max(abs((modes.conj().T @ (a - b) @ modes) / form / 18 - 1 / 108))
            < 1e-10
        )
        # Independent action check on each visit, including its exchange term.
        for i in range(2):
            swap = np.eye(3)
            swap[[i, i + 1]] = swap[[i + 1, i]]
            expected = np.diag([0, -(9 + 6 * f) / 108, 0]) + pi / 4 * (np.eye(3) - swap)
            np.testing.assert_allclose(b[i], expected, atol=1e-9, rtol=0)


def test_redistributing_time_preserves_even_stops_and_diagonal_tags():
    row = next(r for r in DATA["active"] if r["field"] == -1)
    _, v, r = lv.vectors(row, True, RHO[-1])
    _, vc, rc = lv.vectors(DATA["shift"], True, RHO[-1])
    np.testing.assert_allclose(v[::2], vc[::2], atol=2e-11, rtol=0)
    np.testing.assert_allclose(r[:, :4], rc[:, :4], atol=2e-11, rtol=0)
    assert abs(vc[5, 0] - v[5, 0]) > 0.11
    assert 0.05189 < abs(r[1, 4] - rc[1, 4]) < 0.05190
    assert np.max(abs(r[[0, 2], 4] - rc[[0, 2], 4])) < 2e-11
    delta = lv.actions(vc) - lv.actions(v)
    assert 0.047 < delta[0, 0, 1].imag < 0.048
    assert abs(delta[1, 0, 0] + lv.SHIFT) < 1e-9
    # A phase at count five also mimics a faulty readout phase at that stop.
    assert abs(vc[5, 0] - np.exp(-1j * lv.SHIFT) * v[5, 0]) < 2e-11


def test_resolution():
    e = 2e-10 / 0.062 + 6 * 3.4e-9
    gate = 2 * 6 * e / 0.26
    log_error = gate / cos(1.1) ** 2
    assert e < 2.4e-8 and gate < 1.2e-6 and log_error < 6e-6
    assert 14 * (log_error + 3.4e-9) + 2e-10 / 0.062 + 14 * 3.4e-9 < 0.000085
