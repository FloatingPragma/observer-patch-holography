"""Calibrated charge impulses, independent spectral response and counterexamples."""

from itertools import product
import json
from math import pi
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from ..rest_reference import beat
from . import recoil as r

DATA = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
SOURCE = json.loads((beat.BASE / "long_13952.json").read_bytes())
LINES = json.loads(Path(beat.__file__).with_suffix(".json").read_bytes())


def test_all_panels_and_delayed_forecast():
    check(r.read(), DATA)
    assert DATA["issuers"] == 164592
    assert DATA["electron_rest_energy"] is None
    for name, panel in DATA["panels"].items():
        measured = r.decode(panel["clock"], panel["recoil"])
        check(measured, panel["reading"])
        lo, hi = measured["line"]
        assert lo < LINES["panels"][name]["gap"] < hi
        assert max(panel["half_exchange_overlap"]) < 0.999
        for seq, pred in zip(measured["gain"], panel["forecast"], strict=True):
            for value, (a, b) in zip(seq[2:], pred, strict=True):
                assert a - r.GAIN_ERR < value < b + r.GAIN_ERR and b-a < 1e-4
        even, odd = measured["gain"]
        assert even[3] < -0.25 and odd[2] < -0.48
    for group in range(0, 12, 2):
        a, b = [DATA["panels"][f"panel_{n:02d}"] for n in (group, group+1)]
        assert a["owners"] == b["owners"]
        assert (a["reading"]["required_square_speed"][1] + 0.18
                < b["reading"]["required_square_speed"][0])


def test_spectral_moment_and_any_fixed_position_ruler():
    for key, t in SOURCE["panels"].items():
        line = LINES["panels"][key]
        blocks = beat.block_meters(
            line["h"], line["f"], t["birth_first"], pi/4, 1/108, -1j
        )
        for parity, u in enumerate(blocks):
            phases, modes = beat.multipliers(u)
            delta = phases[1:] - phases[0]
            assert 0.847 < min(delta) < max(delta) < 2.350
            # Strict margins also cover the phase enclosure in beat_test.
            assert pi/4 < delta[0] < pi/2 - 1e-5
            assert pi/2 + 1e-5 < delta[1] < 3*pi/4
            assert sum(delta) > pi + .0079
            c1, c2 = np.cos(2*delta)
            assert c1 < c2 < 0
            assert np.cos(delta).max() < (0.162 if parity else 0.662)
            for x in ([-1, 0, 1], [-7, 0, 4], [0, 1, 0], [1, 1, 2]):
                w = modes[:, 0]
                weights = abs(modes[:, 1:].conj().T @ (x*w))**2
                expected = 2*np.sin(np.outer(r.WAITS, delta)) @ weights
                # Differentiate the full probability, with no phase unwrapping.
                for n, value in enumerate(expected, 1):
                    step = np.linalg.matrix_power(u, n)
                    got = 2*np.vdot(step @ w, x*(step @ (x*w*1j))).real
                    assert abs(got-value) < 1e-12
                assert expected[1] < 2*0.662*expected[0]
                if x == [-1, 0, 1]:
                    actual = DATA["panels"][key]["reading"]["gain"][parity]
                    np.testing.assert_allclose(actual, expected, atol=r.GAIN_ERR, rtol=0)


def test_offset_and_unread_position_copy():
    for t in SOURCE["panels"].values():
        s, x, tag, modes = r.setup(t, pi/4, 1/108)
        native = r.sweep(s)
        offset = r.sweep(s, price=0.73)
        np.testing.assert_allclose(offset, native*np.exp(-1.46j), atol=1e-14, rtol=0)
        np.testing.assert_allclose(r.clock(tag, modes, native), r.clock(tag, modes, offset),
                                   atol=1e-14, rtol=0)
        for v in modes:
            np.testing.assert_allclose(r.kicks(x, v, native), r.kicks(x, v, offset),
                                       atol=1e-14, rtol=0)
        for v, q in product(modes, r.KICKS):
            def copied_rows(kick):
                # Dephase only between distinct lower reports. Both neutral
                # orders in each lower-position sector keep their coherence.
                a = np.exp(1j*kick*x) * v
                return sum(abs(native @ (a*(x == j)))**2 for j in (-1, 0, 1))
            np.testing.assert_allclose(copied_rows(q), copied_rows(0), atol=1e-14, rtol=0)


def test_receiver_rejects_missing_copies_and_invisible_lines():
    bank = DATA["panels"]["panel_00"]
    missed = json.loads(json.dumps(bank["recoil"]))
    missed[0][0][0][0] -= 1
    with pytest.raises(ValueError, match="Incomplete"):
        r.decode(bank["clock"], missed)
    empty = [0, r.TRIALS, 0]
    with pytest.raises(ValueError, match="visible"):
        r.read_clock([[empty, empty], [empty, empty]])
