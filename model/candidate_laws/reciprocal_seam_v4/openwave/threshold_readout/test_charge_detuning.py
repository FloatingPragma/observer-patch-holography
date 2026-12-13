"""Test active and inactive bridge readings, branch and price controls."""

import json
from pathlib import Path

from mpmath import iv
import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...runner import check
from . import charge_detuning as c

SAVED = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
ROWS = list(SAVED["tests"].values())


def test_native_pair_and_step():
    # Include all 30 columns, the simultaneous off-bridge gates and both signs.
    edges = ((0, 1), (2, 3), (4, 5), (1, 2), (3, 4))
    for u, extra in ((1, 0), (-1, 0), (1, c.CHI / 4)):
        s = Sector(
            edges,
            {i: (5 if i == 0 else 2 if i == 1 else 1) for i in range(6)},
            [-2, u - 2, -2, -2, -2],
        )
        i, j = np.transpose([(w.index(2), w.index(5)) for w in s.words])
        pair = (np.minimum(i, j) == 2) & (np.maximum(i, j) == 3)
        phase = (16 + (u - 2) ** 2) / 108
        h = s._generator(s.layers[0]) + np.diag(
            extra * pair * np.asarray(s.fluxes)[:, 1] ** 2
        )
        direct = expm(-1j * h)
        wait = expm(-1j * s._generator(s.layers[1]))
        for r in range(30):
            v = np.zeros((6, 6), complex)
            v[i[r], j[r]] = 1
            c.visit(v, [0, 2, 4], 8 * u * c.CHI, cut=2, extra=extra)
            np.testing.assert_allclose(
                v[i, j] * np.exp(-1j * phase), direct[:, r], atol=1e-14, rtol=0
            )
            c.visit(v, [1, 3], 8 * u * c.CHI, cut=2)
            np.testing.assert_allclose(
                v[i, j] * np.exp(-2j * phase), wait @ direct[:, r], atol=1e-14, rtol=0
            )


def test_receipt():
    check(c.read(), SAVED)
    prior = json.loads(Path(c.m.__file__).with_suffix(".json").read_bytes())
    for row, old in zip(ROWS, prior["trials"][3:5], strict=True):
        assert abs(row["balanced"]["lower_left"] - old["lower_left"]) < 1e-12


def test_predict_second_flight():
    a, b = ROWS
    chi = c.calibrate(a["balanced"]["ports"], a["positive"]["ports"])
    assert abs(chi - c.CHI) < 1e-14
    chart = c.m.p.step.wire()
    for u, key in [(1, "positive"), (-1, "negative")]:
        p = c.simulate(c.SETTINGS[1], 8 * u * chi, chart["layers"])["lower_left"]
        assert abs(p - b[key]["lower_left"]) < 1e-12
    for row in ROWS:
        ref = row["positive"]
        assert abs(ref["lower_left"] - row["changed_price"]["lower_left"]) > 0.0011
        assert abs(ref["lower_left"] - row["changed_pair"]["lower_left"]) < 0.00002
        assert np.linalg.norm(np.array(ref["ports"]) - 0.5) > 0.054
        for key, multiple in [
            ("changed_pair", 1),
            ("negative", -1),
            ("changed_price", 1.25),
        ]:
            assert (
                abs(
                    c.calibrate(row["balanced"]["ports"], row[key]["ports"])
                    - multiple * chi
                )
                < 1e-14
            )
    alias = SAVED["alias"]
    np.testing.assert_allclose(
        alias["ports"], b["positive"]["ports"], rtol=0, atol=1e-14
    )
    assert alias["lower_left"] - b["positive"]["lower_left"] > 0.16
    old, new = alias["encounter"]
    assert (
        abs(
            (old[2] - new[2]) / (new[1] - old[1])
            - (8 * c.CHI + 2 * np.pi) / (np.pi / 2)
        )
        < 1e-10
    )
    assert c.recover(old, new, 1)[0] < 0.04


def test_recover_with_precision():
    for row in ROWS:
        for key, trial in row.items():
            u = {"negative": -1, "balanced": 0}.get(key, 1)
            before, after = trial["encounter"]
            assert abs(sum(before[:2]) - sum(after[:2])) < 1e-14
            assert abs(before[1] - after[1]) > 1e-5
            g, chi = c.recover(before, after, u)
            assert abs(g - np.pi / 4) < 1e-12
            err = 1.000001e-8
            inputs = [[iv.mpf([x - err, x + err]) for x in v] for v in (before, after)]
            if u:
                old, new = inputs
                ratio = (old[2] - new[2]) / (4 * u * (new[1] - old[1]))
                if u < 0:
                    assert 0.011745 < ratio and ratio < 0.011833
                    assert 0.011833 / 0.011745 < 1.008
                elif key == "positive":
                    assert 0.01126 < ratio and ratio < 0.01232
                elif key == "changed_pair":
                    assert 0.01422 < ratio and ratio < 0.01526
            a, b = c.recover(*inputs, u, xp=iv)
            assert 0.7838 < a and a < 0.787
            if not u:
                assert chi is None and b is None
            elif key.startswith("changed"):
                assert abs(chi - 1.25 * c.CHI) < 1e-12
                assert 0.0111 < b and b < 0.0121
            else:
                assert abs(chi - c.CHI) < 1e-12
                assert 0.0088 < b and b < 0.0097
