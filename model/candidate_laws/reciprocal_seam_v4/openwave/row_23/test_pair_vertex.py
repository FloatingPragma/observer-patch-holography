"""Independent calibrations, changed law, basis controls and overlap bounds."""

import json
from math import cos

import numpy as np

from . import pair_vertex as v


def test_saved_replies():
    report = v.report()
    saved = json.loads(v.OUT.read_text())
    assert saved["manifest"] == v.pair.sg.PIN
    assert saved["sites"] == v.pair.source(0)[0]
    assert abs(report["chi"] - 1 / 108) < 1e-11
    for p, s in zip(report["panels"], saved["panels"], strict=True):
        for key in ("rates", "loss", "powers", "affinity", "field", "q", "seats"):
            np.testing.assert_allclose(p[key], s[key], rtol=0, atol=1e-10)
        for key in ("held", "inferred"):
            for a, b in zip(p[key], s[key], strict=True):
                for k in b:
                    np.testing.assert_allclose(a[k], b[k], atol=1e-10, rtol=0)
        for row in p["held"]:
            assert abs(row["single"] - row["reference_prediction"]) < 1e-11
            assert np.sum(row["direct"]) > 1.91
            np.testing.assert_allclose(
                row["direct"], row["prediction"], rtol=0, atol=1e-10
            )
        for row in p["inferred"]:
            assert abs(row["chi"] - 1 / 108) < 1e-11
            if p["seats"] == 8:
                if row["n"] == 2 and p["field"] == 0:
                    assert abs(row["apparent"] - row["chi"]) > 0.00035
                else:
                    assert abs(row["apparent"] - row["chi"]) < 1e-11


def test_plane_and_control():
    angle = np.array([[1, 1j], [1j, 1]]) / np.sqrt(2)
    for f in (-1, 0):
        for short in (True, False):
            last = 0
            for q in (0, 0.03, 0.06):
                a, b = (v.packets(f, k, short) for k in (q, -q))
                m, side = v.decode(v.rates(a, b, q), q)
                assert np.max(abs(side - np.exp(-2j * q) * m)) < 1e-12
                x, y = [u.reshape(-1, 2) for u in (a, b)]
                aperture = (1 + 2 * cos(2 * q)) / 3
                np.testing.assert_allclose(
                    m, x.conj().T @ y / aperture, rtol=0, atol=1e-12
                )
                # Full upper support, sharp probabilities give an independent lower bound
                # on leakage, even allowing arbitrary configuration-dependent rephasing.
                B = np.sum(np.linalg.norm(x, axis=1) * np.linalg.norm(y, axis=1)) / 2
                power = np.linalg.svd(m, compute_uv=False) ** 2
                loss = 1 - power.mean()
                assert 2 * B * (1 - B) < loss + 1e-12
                if q:
                    assert power[0] - power[1] > 0.0004
                    assert loss > max(0.0002, last * 3.9)
                    if not short:
                        assert loss > 0.00199 and 2 * B * (1 - B) > 0.0002
                else:
                    assert abs(loss) < 1e-12
                last = loss
                # Rotate one basis independently and preserve the singular values.
                rotated, _ = v.decode(v.rates(a @ angle, b, q), q)
                np.testing.assert_allclose(
                    rotated, angle.conj().T @ m, rtol=0, atol=1e-12
                )


def test_eight_independent_gate():
    for field in (-1, 0):
        for dose in (0, 1, -1, 2, -2):
            # Read the dose initially with its exterior held throughout.
            launch = v.packets(field, -0.03, True)
            ix, full = v.eight(field, dose, True)
            local = launch.copy()
            v.pair.turn(local, field, 0)
            x = np.arange(8)[:, None]
            e0 = np.where(np.arange(7) % 2 == 0, field, -3 - field)
            wire = e0 + 3 * (x > np.arange(7))
            wire[:, [3, 5]] -= dose
            # pair.turn already applies the original odd-even electric difference.
            phase = (wire**2).sum(axis=1) / 108 - (x[:, 0] % 2) * (2 * field + 3) / 36
            local *= np.exp(-1j * phase[:, None, None])
            np.testing.assert_allclose(local[ix], full @ launch[ix], rtol=0, atol=1e-13)
