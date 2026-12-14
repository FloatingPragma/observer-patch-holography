"""Bound edge errors, check all contrasts and distinguish a whole-guide pulse."""

from pathlib import Path
import json
from math import sqrt

import numpy as np

from . import last_price as c


def test_observed_swap_and_spectral_margin():
    rec = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
    assert all(rec[k] == v for k, v in c.header().items())
    rim = json.loads(Path(c.rim.__file__).with_suffix(".json").read_bytes())
    for side, gap, edgeerr, amp, price, ceiling, rise in [
        ("N", 6.25e-7, 0.000273, 0.00037, 13.16, 13.30, 0.897),
        ("P", 2.9e-5, 0.000006, 0.00016, 12.22, 12.79, 1.108),
    ]:
        e = 1.2e-10
        assert sqrt(2) * e / (gap - e) < edgeerr
        assert rec[side]["high"] / c.UNIT - 54 * edgeerr - 1e-8 > price
        assert max(rec["caps"][side]) / 100 < ceiling < price + rise
        assert len(rec[side]["rates"]) == 4
        for stop, old in zip(rec[side]["rates"], rim[side], strict=True):
            assert len(stop) == 10
            for seat, original in zip(stop, old, strict=True):
                assert len(seat) == 2
                for (a, b), p in zip(seat, original[:2], strict=True):
                    assert 0 <= b <= a and a + b <= c.UNIT
                    assert abs((a + b) - 1000 * p) <= 502
                delta = max(a - b for a, b in seat)
                assert delta / c.UNIT - 2e-9 > amp**2
                assert amp - edgeerr - 3e-6 > 9e-5


def test_swap_polarization_and_whole_transfer():
    # Toy three-line model. Read signs independently as matrix projections.
    eye = np.eye(3)
    basis = np.eye(9)
    swap = basis.reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    r = np.ones((3, 3)) / 3
    x = np.kron(r @ eye[0], eye[2])
    rates = [np.linalg.norm((basis + s * swap) @ x / 2) ** 2 for s in (1, -1)]
    np.testing.assert_allclose(rates, [2 / 9, 1 / 9])
    # Keeping all components after the vacancy answer is essential.
    assert np.isclose(rates[0] - rates[1], abs(eye[2] @ r @ eye[0]) ** 2)
    assert np.isclose(rates[0], 2 * rates[1])
    f = np.diag([3, 4, 13])
    total = np.kron(f, eye) + np.kron(eye, f)
    obs = np.kron(r, eye)
    assert np.array_equal(total @ swap, swap @ total)
    assert np.linalg.norm(obs @ swap - swap @ obs) > 1
    assert np.array_equal(swap @ np.kron(eye[0], eye[2]), np.kron(eye[2], eye[0]))


def test_residuals_must_enter_ceiling():
    p = np.full(6300, 10.0)
    r = np.zeros_like(p)
    p[0], r[1] = 10.019, 0.001
    assert c.ceiling(p, r, "N", True) == 1009


def test_zero_charge_works_without_resolving_the_vacancy():
    rec = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
    assert rec["caps"] == {"N": [1249, 1318], "P": [1223, 1271]}
    e = 1.2e-10
    assert sqrt(2) * e / (1.58e-7 - e) < 0.0011
    assert rec["N_charge"]["high"] / c.UNIT - 54 * 0.0011 - 1e-8 > 12.42
    assert 12.42 + 0.897 > 13.30
    for charge, vacancy, positive in zip(
        rec["N_charge"]["rates"], rec["N"]["rates"], rec["P"]["rates"], strict=True
    ):
        for q, n, p in zip(charge, vacancy, positive, strict=True):
            for (yes, no), (a, b) in zip(q, n, strict=True):
                assert abs(yes + no - 2 * (a + b)) <= 3
            assert max(yes - no for yes, no in q) / c.UNIT - 2e-9 > 0.0023**2
            assert 0.0023 > 0.0011 + 3e-6
            assert 9 * max(a - b for a, b in p) / c.UNIT - 2e-9 > 0.00050**2
            for a, b in p:
                assert 3 * (a + b) >= 9 * abs(a - b)
    # Resolved lines on opposite vacancy orders cancel only on the coarse reader.
    assert np.dot([1, 1], [1, -1]) == 0
    assert np.dot([1, 0], [1, -1]) != 0
