"""Check the angular split directly from all six signed spokes."""

import itertools
import json
from fractions import Fraction as F
from math import pi, sqrt

import numpy as np

from . import sky_modes as m
from . import sky_modes_limit as lim
from .test_motion import same, saved


def test_ten_frequencies_and_two_angular_components():
    result = saved("sky_modes")
    same(json.loads(json.dumps(m.make())), result)
    for w in result["windows"]:
        assert w["original"]["ranks"] == [8, 9, 3, 9, 8, 7]
        assert abs(F(w["original"]["zero_adjacency_mode"][0])) == F(3, 4)
        assert w["trials"]["first"]["wedge"] == "1/108"
        assert F(w["trials"]["ten"]["spare_miss"]) > F(17, 100)
        assert w["all_trial_net"] == "1/80"


def test_direct_spatial_filter_and_spectrum():
    # A spatial projection with no polynomial in elapsed time.
    cos = [2, 1, -1, -2, -1, 1]
    Q = np.array([[F(cos[(i - j) % 6], 6) for i in range(6)] for j in range(6)], object)
    assert (Q @ Q == Q).all()
    phase = np.exp(-1j * np.arange(6) * pi / 3)
    for w in saved("sky_modes_tapes")["windows"]:
        for name, samples in w["records"].items():
            if name.startswith("ten"):
                continue
            y = np.array([list(map(F, r[:6])) for r in samples], object)
            U = np.diff(y, axis=0) @ Q
            goals = m.decode(samples)[0]
            assert (U[3:10] == goals).all()
            assert (U[:-2] + U[2:] == 2 * m.COS * U[1:-1]).all()
            a, b = U[:2].astype(float)
            z = a + 1j * (b - float(m.COS) * a) / sqrt(float(m.SIN2))
            direct = [abs(z @ p / 6) ** 2 for p in (phase, phase.conj())]
            np.testing.assert_allclose(direct, m.powers(goals), atol=1e-13)
            for x, y in itertools.pairwise(U):
                assert m.det(x[:2], y[:2]) == m.det(goals[0, :2], goals[1, :2])


def test_angular_average_and_limit():
    for n in (3, 4, 7, 21):
        np.testing.assert_allclose(
            lim.angular(n), np.eye(3, 2) * n / (4 * pi), atol=1e-13
        )
    a = saved("sky_modes_limit")
    same(json.loads(json.dumps(lim.make())), a)
    assert a["oriented_area"] > 0
    lhs = np.array(a["derivative"])
    assert abs(lhs[0]) > 3 * lim.UNIT / (4 * pi)
    for c in a["checks"]:
        out = c["responses"]
        assert out["coincident"]["oriented_area"] == 0
        if c["m"] == 32:
            assert abs(out["unit"]["oriented_area"] / a["oriented_area"] - 1) < 2e-5
            assert abs(out["one_write"]["oriented_area"]) < 1.1e-10


def test_filter_resolution_and_raw_spare():
    # Independent spatial prediction from each source on its own.
    stencil = m.band(np.eye(9, dtype=object))[0]
    assert sum(abs(stencil)) == 18444
    epsilon = F(1, 10_000_000)
    radius = 2 * sum(abs(stencil)) * epsilon
    tape = saved("sky_modes_tapes")
    for w in tape["windows"]:
        take = {
            k: np.array([list(map(F, line)) for line in d], object)
            for k, d in w["records"].items()
        }
        assert (take["first"] == take["source"] + take["pilot_late"]).all()
        assert (take["opposite"] == take["source"] - take["pilot_late"]).all()
        assert not take["rest"].any()
        y = m.decode(w["records"]["first"])[0]
        local = y[:2, 1:3]
        assert radius * sum(abs(local.ravel())) + 2 * radius**2 < F(12, 10000)
        lag = [F(0), F(1)]
        for _ in range(10):
            lag.append(2 * m.COS * lag[-1] - lag[-2])
        cos = [2, 1, -1, -2, -1, 1]
        for n, row in enumerate(y, 5):
            for j, reading in enumerate(row):
                prediction = (
                    -w["signed_incidence"]
                    * (cos[j] * lag[n] + cos[j - 1] * lag[n - 1])
                    / 18
                )
                assert prediction == reading
