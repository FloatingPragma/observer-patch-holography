"""Check price recovery against enclosed phases, native rotations and controls."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...runner import check
from . import charge_lift as c

DOC = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
DATA = DOC["panels"]
REF = json.loads(Path(c.__file__).with_name("charge_energy.json").read_bytes())[
    "panels"
]
BEAT = json.loads(Path(c.__file__).with_name("beat.json").read_bytes())["panels"]


def test_price_and_alias():
    check(c.read(), DOC)
    assert len(DATA) == 12
    assert 2 * np.arcsin(1.75**2 / 8) < 0.786 < np.pi
    assert 18 / 108 + np.pi / 2 < 1.75
    for key, panel in DATA.items():
        src = REF[key]
        q = np.array(panel["phase_per_sweep"])
        line = BEAT[key]
        np.testing.assert_allclose(
            q, line["even_phase"] + line["odd_phase"], atol=1e-10, rtol=0
        )
        assert q.min() > 0.089 and q.max() < 3.329 and np.argmin(q) == 0
        assert np.min(np.diff(sorted(q))) > 0.02
        duration = 2 * np.array(src["duration_per_count"])
        radius = panel["phase_radius"] + 2 * src["duration_radius"]
        assert np.max(abs(q - duration)) + radius < 0.141
        assert np.max(abs(q - duration)) - radius > 0.12
        assert np.min(abs(q + 2 * np.pi - duration)) > 6
        s, _ = c.r.c.launch_floor.setup(panel["setting"])
        assert min(s.electric) >= 0 and max(s.electric) <= 18 / 108
        _, u, _ = c.r.c.lapse.visits(s)
        rays, _ = c.calibrate(s)
        k = (rays * q) @ rays.conj().T
        np.testing.assert_allclose(expm(-1j * k), u, atol=1e-11, rtol=0)
        sharp = s.launch()
        direct = np.vdot(sharp, k @ sharp).real - q[0]
        assert abs(panel["trials"]["sharp"]["excess"] - direct) < 3e-8


def test_terminal_controls():
    eps = 1e-6
    assert 2 * np.arcsin(92 * eps / 0.75) < c.PHASE_RADIUS
    for panel in DATA.values():
        s, _ = c.r.c.launch_floor.setup(panel["setting"])
        prices = (np.array(s.words) == 5).T @ s.electric / 2
        for j, line in enumerate(panel["lines"]):
            assert line["odd"] == (j >= 3)
            for m in line["visits"]:
                i = m["leaf"]
                d = (prices[i] - prices[0]) / 2
                w = np.hypot(c.r.G, d)
                assert w**2 / abs(d) < 45 and 4 * np.sin(w) ** 2 >= 1
                assert 0 < m["angle"] < 1.75 and m["modulus"] > 0.75
                assert abs(m["repeated"][0] - m["marked"][0]) > 0.00015
                assert abs(m["direct"] - m["mean"]) < 1e-12
                alt = c.r.decode(
                    m["start"], m["repeated"], prices + 0.13, i, line["odd"]
                )
                assert abs(alt["angle"] - m["angle"] - 0.13) < 1e-12


def test_charge_tolerances():
    for key, panel in DATA.items():
        src = REF[key]
        r = np.vstack([np.ones(6), src["response"][:5]])
        q = np.array(panel["phase_per_sweep"])
        a = np.linalg.solve(r.T, q - q[0])
        # Treat the stored calibration and proposed weights as exact binary rationals.
        v = np.vectorize(Fraction, otypes=[object])
        err = max(abs(v(a) @ v(r) - v(q) + Fraction(q[0])))
        gain = sum(abs(v(a[1:])))
        assert err < 1e-10 and gain < 240
        assert gain * c.r.c.BUDGET + err < panel["charge_radius"]
        assert panel["excess_radius"] < 0.00530
        for name, trial in panel["trials"].items():
            prior = src["trials"][name]
            assert abs(trial["excess"] - (q - q[0]) @ prior["populations"]) < 1e-10
            assert abs(trial["excess"] - trial["direct"]) < 3e-8
            assert (
                abs(prior["read_at_5"] - prior["predicted_at_5"]) < src["held_radius"]
            )
