"""Cross-check the two-store readout with actual seam currents and calibrated shifts."""

from hashlib import sha256
import json
from cmath import exp
from fractions import Fraction as F
from math import cos, sin

import numpy as np
import pytest

from ....electric import CHARGE_THIRDS, swap_term
from . import weak_payment as p


def test_physical_full_reversals():
    # Reconstruct each flow independently, by actual label exchanges.
    star = p.beat.star
    links, owners, _, face, _ = star.chart()
    stocks = {i: 5 if i in star.MAIN else 1 if i in dict(star.WORD)
              else 4 if i in star.UPPERS else 0 for i in owners}
    saved = stocks.copy()
    initial = np.array([int(y in star.MAIN)-int(x in star.MAIN) for x, y in links])
    values = initial.copy()
    for expected in (12, 6):
        for a, b in star.WORD:
            i = links.index(tuple(sorted((a, b))))
            x, y = links[i]
            term = swap_term(stocks[x], stocks[y], int(values[i]))
            stocks[x], stocks[y] = term.left, term.right
            values[i] = term.flux
        assert values @ values == expected
        assert not np.any(np.asarray(face, int).T @ values)
        for k, v in stocks.items():
            assert sum(t*(int(k == x)-int(k == y))
                       for (x, y), t in zip(links, values, strict=True)) == CHARGE_THIRDS[v]
    assert stocks == saved
    np.testing.assert_array_equal(values, initial)


def test_all_orders_against_the_energy_changes():
    # Independently calculate the entire characteristic function on the two states.
    q = F(1, 6)
    for n in p.COUNTS:
        for clock in ((1, 0), (0, 1), (1, 1)):
            a, h = clock
            z = exp(1j*(a-h)*n/18)
            for term in range(4):
                expected = dict(none=1, all=z, half=(1+z)/2, balanced=z.real,
                                reverse=z.conjugate(), coin=z if term % 2 else 1)
                for case, target in expected.items():
                    assert p.orders(case, term, n, clock, q) == pytest.approx(target, abs=1e-14)
    # The altered common gain keeps the charge words and every port. At the
    # matched delay it changes the separate clocks and leaves the joint one blind.
    altered = p.orders("all", 2, 18, (0, 1), q, gain=2)
    assert abs(altered-exp(-1j)) > .95
    assert p.orders("all", 2, 18, (1, 1), q, gain=2) == pytest.approx(1)


def test_recover_conditional_first_and_second_moments():
    saved = json.loads(p.OUT.read_bytes())
    replay = p.run()
    # NumPy 2.3.5 on macOS arm64 moves one trial between bins in seven
    # multinomial draws. Pin both full count banks and decode both exactly.
    def digest(data):
        raw = [row["counts"] for row in data["records"]]
        return sha256(json.dumps(raw, sort_keys=True, separators=(",", ":")).encode()).hexdigest()

    assert digest(saved) == "7086a12dc151595573176afc6d196dccd2a7055aaff61bbc30f75945b4549ee7"
    assert digest(replay) in {
        digest(saved), "d4c6d69c00dc69b2f76a14935b48e80ba5a9051a02cb6eac53d7685bfdaf01a5"
    }
    def metadata(data):
        return {**data, "records": [(x["case"], x["clock"]) for x in data["records"]]}

    assert metadata(saved) == metadata(replay)
    for original, current in zip(saved["records"], replay["records"], strict=True):
        for axis in ("x", "y"):
            delta = np.subtract(original["counts"][axis], current["counts"][axis])
            assert np.abs(delta).sum() <= 2 and delta.sum() == 0
    for data in (saved, replay):
        check_moments(data)


def check_moments(data):
    assert abs(data["calibration"]["from_phase"]-1/6) < 2e-9
    bounds = data["simultaneous_99"]
    assert bounds["work"] < .000439 and bounds["transferred"] < .00482
    assert len(data["records"]) == 18
    for row in data["records"]:
        case = row["case"]
        sign = dict(A=1, H=-1, both=0)[row["clock"]]
        for col in ("x", "y"):
            assert sum(sum(x) for x in row["counts"][col]) == 2**24
        for j in range(4):
            work, transfer = p.estimate(row["counts"], j, F(1, 6))
            assert row["work"][j] == round(work, 9)
            assert row["transferred"][j] == round(float(transfer), 9)
            rate = dict(none=0, all=1, half=.5, coin=j % 2, reverse=1, balanced=1)[case]
            delta = dict(balanced=0, reverse=-1).get(case, 1)*rate
            assert abs(row["work"][j]-sign*delta/6) < bounds["work"]
            assert abs(row["transferred"][j]-abs(sign)*rate) < bounds["transferred"]
    # A mixture of opposite transfers has the same mean as no transfer.
    assert data["h_sine_at_seven"]["balanced"] == data["h_sine_at_seven"]["none"]
    with pytest.raises(ValueError):
        p.read({"x": [[0, 0]]}, 0)


def test_support_family_and_out_of_range_control():
    # A different spectrum can imitate a single wait. The short delay separates it.
    other = 1/6 + 2*np.pi/6
    assert exp(6j*other) == pytest.approx(exp(1j))
    assert abs(exp(1j*other/3)-exp(1j/18)) > .34
    # An uncalibrated phase that follows each tick matches at every delay.
    for n in p.COUNTS:
        apparent = p.orders("none", 0, n, (1, 0), F(1, 6))*complex(cos(n/18), sin(n/18))
        assert apparent == pytest.approx(p.orders("all", 0, n, (1, 0), F(1, 6)))
