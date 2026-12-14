from fractions import Fraction as F
import json

import numpy as np

from . import live_lapse as v

m = v.m


def test_replay_and_floor():
    d = json.loads(v.OUT.read_bytes())
    new = v.read()
    for row, fresh in zip(d["trials"], new["trials"], strict=True):
        x, y = row["sender"], row["receiver"]
        assert row["receipts"] == [s + 2 + (x - (x > y)) % 2 for s in d["sends"]]
        z = 36 * 4 ** row["receipts"][0]
        mu = F(row["trace"], 81 * z)
        sq = F(3 * row["square"], z * z) - 243 * mu**2
        for old, actual in zip(row["trials"], fresh["trials"], strict=True):
            assert abs(old["purity"] - actual["purity"]) <= 1
            assert old["purity"] + 1000 < 4810000
            if row["receipts"][0] == 3:
                assert mu > F(37, 1000)
                assert sq * (F(481, 100000) - F(1, 243)) < (mu - F(37, 1000)) ** 2
            rates = old.pop("rates")
            np.testing.assert_allclose(rates, actual.pop("rates"), rtol=0, atol=1000)
            assert rates[0] > 416000000 and sum(rates[1:3]) > 417000000
            if (x, y) == (2, 0):
                assert rates[3] - sum(rates[1:3]) > 1200000
            old["purity"] = actual["purity"]
    assert d == new
    assert F(18, v.D - 9) < F(3353, 10**11)


def test_early_three_visit_failure():
    # On 0 -> 12 with four unsent colours 1121, the prompt answer is blind.
    mat = m.tag(2, 0, m.EYE, [0, 1, 0])
    assert mat[3, 3] == 0
    x = m.EYE[3] - m.EYE[9]
    assert np.vdot(x, mat @ x) == -216
    assert mat[9, 9] == 216


def test_independent_dephasing_and_long_flight():
    # Repeat the weakest three-visit case with reflections and explicit swaps.
    i, j = 2, 0
    states, (a, b) = m.refs.model()
    rho = states[0]
    rest = sum(rho[np.ix_(q, q)] for q in m.ROWS[i])
    pair = np.zeros_like(rho)
    for ray in m.v.settings():
        y = v.lift(i, ray, rest)
        for k in (0, 2, 1, 3, 0, 2):
            u = m.SWAPS[k]
            y += 1j * y[u]
            y = (y - 1j * y[:, u]) / 2
        h = v.lift(j, np.eye(3) - 2 * ray, m.EYE)
        pair += (y + h @ y @ h) / 24
    entry = json.loads(v.OUT.read_bytes())["trials"][2]["trials"][0]
    assert abs(np.vdot(pair, pair).real - entry["purity"] / v.UNIT) < 1e-9
    r = np.linalg.matrix_power(b @ a, (v.D - 4) // 2) @ b
    next_trial = r @ pair @ r.conj().T
    t = a @ b @ a
    reduced = sum(next_trial[np.ix_(q, q)] for q in m.ROWS[i])
    prob = 0
    for ray in m.v.settings():
        y = t @ v.lift(i, ray, reduced) @ t.conj().T
        prob += np.vdot(v.lift(j, ray, m.EYE), y).real / 12
    assert abs(prob - sum(entry["rates"][1:3]) / v.UNIT) < 1e-6
