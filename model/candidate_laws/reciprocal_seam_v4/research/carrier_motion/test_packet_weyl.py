"""Mixture blindfold, independent forward integrals and order controls."""

import numpy as np
import pytest

from . import packet_weyl as r
from . import packet_weyl_audit as audit
from .test_motion import same, saved


def test_outputs_then_open():
    b = r.make()
    same(b, saved("packet_weyl"))
    # Only after the maps have been reconstructed, open the key and
    # compare all 90 coordinates, including zero entries.
    key = saved("packet_returns")["key"]
    x = np.array([[q.get(i, 0) for i in r.out.NAMES] for q in key])
    for data in b["records"].values():
        assert data["pairs"] == [0, 7, 8, 21]
        assert data["order_control_failures"] == 270
        for name, count, allow in [
            ("from_exterior", 1080, 3.35e-7),
            ("from_packets", 520, 0.000198),
        ]:
            z = data[name]
            assert np.all(abs(x - z["weights"]) < z["weight_radius"])
            assert max(z["weight_radius"]) < 0.000969
            assert z["defect_bound"] < 0.00528
            assert z["entries"] == count and z["maximum_allowance"] < allow


def test_independent():
    report = audit.make()
    same(report, saved("packet_weyl_audit"))
    assert report["maximum_gap"] < 6.24e-9


def test_three_and_four():
    w = saved("packet_weyl_signs")
    for i, h in enumerate("PW"):
        c, y, f, z = r.data(w, saved("packet_returns")["labs"][h], i)
        sel, _ = r.choose(c)
        m = np.asarray(c[(2 * sel[:, None] + np.arange(2)).ravel()], float) / r.D
        # Include normalization. Verify a three-pair collision between
        # two positive mixtures. A fourth pair distinguishes them.
        rows = np.vstack([np.ones(9), m])
        _, _, vt = np.linalg.svd(rows[:-2])
        u = vt[-1] / 10
        a, b = np.ones(9) / 9 + u, np.ones(9) / 9 - u
        assert min(a) > 0 and min(b) > 0
        assert max(abs((rows @ (a - b))[:-2])) < 1e-12
        assert max(abs(rows @ (a - b))) > 1e-5
        q = np.linalg.solve(
            rows,
            np.vstack(
                [
                    np.ones(10),
                    np.asarray(y[(2 * sel[:, None] + np.arange(2)).ravel()], float)
                    / r.D,
                ]
            ),
        )
        assert (
            abs(
                q.T - saved("packet_weyl")["records"][h]["from_packets"]["weights"]
            ).max()
            < 1e-9
        )
        # Substitute reverse order on all trials, keeping the forward
        # calibration untouched. The exterior forecast must object.
        card = saved("packet_map")["homes"][h]
        late = np.asarray(card["certificate"]["late"]) + 26
        with pytest.raises(AssertionError):
            r.solve(f[late], z[late], r.out.EPS, c, np.roll(y, 54, axis=0), r.EPS)


def test_weyl_phase():
    w = saved("packet_weyl_signs")
    real = np.array(w["unknown"], float) * 2 / r.N - 1
    y = real[..., 0] + 1j * real[..., 1]
    for lab, h in enumerate("PW"):
        omega = np.array(saved("light_weyl")["results"][h]["loop_form"])
        angles = []
        for word in w["words"]:
            angles.append(
                sum(
                    -2 * s * t * omega[i, j]
                    for k, (j, t) in enumerate(word)
                    for i, s in word[:k]
                )
            )
        assert (
            abs(y[:, 0, lab] - np.exp(1j * np.array(angles)) * y[:, 1, lab]).max()
            < 1e-7
        )
