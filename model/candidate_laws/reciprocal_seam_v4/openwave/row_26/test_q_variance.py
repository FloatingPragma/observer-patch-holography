"""Independent receiver, biased controls and an all-probabilities identity."""

import json
from fractions import Fraction as F
from itertools import combinations
from math import log

import pytest

from . import q_variance as qv


def test_signed_pulses_even_on_changed_backgrounds():
    data = json.loads(qv.OUT.read_bytes())
    assert data == json.loads(json.dumps(qv.report(), default=str))
    readings = json.loads(qv.qw.OUT.read_bytes())
    assert set(data["settings"]) == set(readings["settings"]) == set(qv.qw.LOOPS)
    for key, trial in data["settings"].items():
        trit = [F(i, 18) for i in readings["settings"][key]["Q1_times_18"]]
        assert trit[0] == F(trial["Q_offset"])
        assert list(map(F, trial["pair_incoming_in_chi"])) == [
            (a - b) ** 2 for a, b in combinations(trit, 2)
        ]
    assert F(data["U_star"]) == F(1, 2187)


def test_full_grid_and_unresolved_bias():
    w = json.loads(qv.OUT.read_bytes())
    energy = list(map(F, w["settings"]["DE"]["pair_incoming_in_chi"]))
    # Include empty and single-letter mixtures, unequal signs, and skew hidden words.
    for i in range(11):
        for j in range(11 - i):
            for k in range(11 - i - j):
                a, x, z, c = (F(n, 10) for n in (i, j, k, 10 - i - j - k))
                u = sum(
                    v * s * t
                    for v, (s, t) in zip(
                        energy, combinations((a, x, z, c), 2), strict=True
                    )
                )
                assert u * F(81, 4) == x + z - (x - z) ** 2
                y = a + c
                entropy = -sum(float(p) * log(p) for p in (x, y, z) if p)
                kl = sum(
                    float(p) * log(p * scale)
                    for p, scale in ((x, 4), (y, 2), (z, 4))
                    if p
                )
                assert kl >= (x - z) ** 2 - 1e-14
                assert entropy - log(2) * (1 + u * F(81, 4)) == pytest.approx(
                    log(2) * (x - z) ** 2 - kl, abs=1e-14
                )
    # x,z,y = (1,0,0) and (0,0,1) have zero paired energy
    # but differ in uncentred received energy by a full unit.
    assert energy[0] > 0 and energy[2] == 0


def test_the_matched_background_is_essential():
    p, starts, tap, r, s, _other = qv.survey()
    g = p.chart
    pre, post = qv.delta(g, starts["DL"][0], starts["DE"][0])
    assert post[0][tap] == F(-1, 18)
    assert qv.qw.q.fb.density(g, r, post) > 0
    assert pre[0][tap] == 0
    # Equal marginals alone do not supply independent copies.
    assert all(qv.delta(g, e, e)[1][1][s] == 0 for e in starts["DE"])
