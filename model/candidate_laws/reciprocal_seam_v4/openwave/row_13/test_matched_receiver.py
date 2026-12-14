"""Separate receiver, active-guide, switch and conserved-duration checks."""

from pathlib import Path
import json

import numpy as np
from scipy.sparse import eye

from . import matched_receiver as m


def records():
    rec = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    assert all(rec[k] == v for k, v in m.header().items())
    return rec


def test_all_input_coupler():
    data, _ = m.c.lift(np.zeros((4200, 1)))
    g = m.c.Positive(data)
    v = m.apparatus(g)
    assert (v - v.T).nnz == 0 and m.norm(v @ v - eye(v.shape[0])) < 1e-11
    # The isolated receiver has the same two electric prices and active exchange.
    assert np.allclose(m.HR, np.diag([9, 1]) / 108 + m.G * np.array([[1, -1], [-1, 1]]))
    assert np.allclose(m.R.conj().T @ m.HR @ m.R, m.HR)


def least(x):
    a, b, c, d = x
    r = (a + b) / 2
    return r - np.linalg.norm([(a - b) / 2, c - r, d - r])


def active(pair):
    before, after = np.array(pair) / m.s.UNIT
    delta = after - before
    return delta[0] + np.pi / 2 * sum(delta[1:])


def test_blind_calibration_and_work():
    d = records()
    _, b, v = np.array(d["blank"]) / d["unit"]
    k = v / (2 * b) - 1
    denom = 1 - k - 2 * b
    assert 0.499 < b < 0.5 and abs(k) < 0.002 and denom > 0.00222
    gain = 1 / (27 * denom)
    assert gain < 16.67
    # The same gain applies to all preparations. Bound calibration separately.
    e = 0.00002
    f = 0.000001
    dk = (1 + v / b) * f / (2 * (b - f))
    assert dk < 3.1e-6 and (dk + 2 * f) / denom < 0.0024
    error = 16.67 * (2 * e * (1 + abs(k)) + 2 * dk + 2 * f)
    assert error < 0.00081
    # Four difference readings reconstruct one Hermitian 2x2 form.
    assert 4 * 2 * e * (1 + 3 * np.pi / 2) < 0.001
    for side in "NP":
        whole = d[side]["whole"]
        for mode, r in d[side].items():
            p, q, h = np.array(r["receiver"]) / d["unit"]
            loss = gain * (p + h - 2 * k * q - 2 * b)
            visits = np.array([active(t) for t in r["visits"]])
            assert abs(loss - visits[0]).max() < 2e-6
            # Work at all four changes of matching contributes too.
            assert abs(loss + sum(np.diff(visits, axis=0)) - visits[-1]).max() < 2e-6
            if mode == "whole":
                assert (least(loss) - 4 * error) / 1.0024 > (
                    0.104 if side == "N" else 0.081
                )
                assert least(visits[0]) - 0.001 > (0.106 if side == "N" else 0.084)
                assert least(visits[-1]) - 0.001 > (0.197 if side == "N" else 0.174)
                assert least(p) - 4 * e > (0.111 if side == "N" else 0.100)
            elif mode == "plus":
                assert (loss[0] + error) / 1.0024 < -0.0028
                assert visits[-1, 0] > 0.007
            else:
                assert (loss[0] - error) / 1.0024 > 0.015
        before, after = np.array(whole["split"]) / d["unit"]
        assert least(after - before) - 8 * e > (0.089 if side == "N" else 0.080)


def test_duration_and_rivals():
    data = records()
    for name, key, lo, hi in [
        ("steady_floor", "duration", [3005, 3068], [3007, 3069]),
        ("band_cost", "costs", [3123, 3204, 3218], [3125, 3206]),
    ]:
        path = Path(m.__file__).with_name(name + ".json")
        costs = np.array(json.loads(path.read_bytes())[key])
        assert np.all(costs[: len(lo)] > np.array(lo) * 10**6 + 10**5)
        assert np.all(costs[:2] < np.array(hi) * 10**6 - 10**5)
    for side in "NP":
        d = data[side]
        h, L, ceil = (
            (3.395, [0.390, 0.327], [3.007, 3.069])
            if side == "N"
            else (3.370, [0.247, 0.166, 0.152], [3.125, 3.206])
        )
        p = 2 * np.array(d["whole"]["even"]) / data["unit"] - 1
        bounds = h - L @ p - np.array([*ceil, np.mean(ceil), np.mean(ceil)])
        assert least(bounds) - 4 * sum(L) * 2 * 0.00002 > (
            0.073 if side == "N" else 0.033
        )
        u, v = d["plus"], d["minus"]
        # The positions of the orientations can distinguish neither sign.
        assert u["receiver"][0] == v["receiver"][0]
        assert u["split"] == v["split"]
        assert (u["split"][1][0] - u["split"][0][0]) / data["unit"] > 0.004
        # For either incoming price eigenline the even rates agree. Superpositions
        # can have a sign-dependent conserved distribution.
        assert np.array_equal(np.array(u["even"])[:, :2], np.array(v["even"])[:, :2])
        assert np.max(abs(np.array(u["even"]) - np.array(v["even"]))) > 100000
