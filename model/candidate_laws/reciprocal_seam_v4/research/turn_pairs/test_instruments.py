"""Check the transfer, charged cuts, held-out spin and independent recoil fit."""

from itertools import product
from math import pi

import numpy as np
import pytest

from ...dynamics import RATE
from ..charged_words.words import group
from ..flux_turns import turns
from . import balance, law, many, motion, sites, store, wires


def test_signed_integer_routes_and_unbalanced_control():
    assert wires.census() == dict(subsets=64, edges=231, cables=108, prices=[5.], exchange=-1)
    for n in (2, 3, 5):
        a = wires.Array(n)
        for word in product((0, 1), repeat=n):
            r = a.test(word, (-2, -1))
            assert r["net"] == 0 and r["base"] == r["price"]
            assert r["steps"] == 2*(2*n+1)*sum(word)
            assert r["cut"] == [-3*x for x in word]
    s = wires.Array(3)
    r = s.test([0, 0, 1], (0, 0))
    assert r["price"]-r["base"] == pytest.approx(14/12)
    with pytest.raises(ValueError):
        s.test([1, 0])


def test_adjacent_exchange_preserves_empty_and_one_but_changes_two():
    a = wires.interchange(turns.sparse())
    b = wires.interchange((group().unit,)*3)
    np.testing.assert_array_equal(a @ a, np.eye(4))
    np.testing.assert_array_equal(b-a, np.diag([0, 0, 0, 2]))
    r = many.check()
    assert r["residual"] < 1e-12 and r["contrast"] > .80
    assert abs(sum(r["arrivals"])-1) < 1e-12
    for row in r["rows"]:
        assert max(row["residual"], row["discrepancy"]) < 1e-12
    a, b, c = [row["lowest"] for row in r["rows"]]
    assert abs(a-c) < 1e-12
    assert abs(a-b-law.split(motion.ZERO)["add"]) < 1e-12


@pytest.mark.parametrize("name", ("add", "hole", "promote"))
def test_supply_against_actual_occupied_slots_including_failures(name):
    m = law.split(motion.ZERO)["add"]
    r = store.sample()["rows"][name]
    expected = m*(2 if name == "promote" else 1)
    assert r["interval"][0] < expected < r["interval"][1]
    assert r["peak"]["success"] > .97
    assert abs(r["reverse"]["success"]-r["peak"]["success"]) < 1e-12
    assert r["peak"]["store"] < r["interval"][0]
    for n in (0, r["peak"]["range"]-1, r["peak"]["range"], 64):
        x = balance.audit(name, n)
        y = store.expose(store.target(name), n)
        assert abs(x["residual"]) < 1e-11
        assert abs(x["battery"]+y["store"]*y["success"]) < 1e-11
        assert abs(x["coupling"]+y["switch"]) < 1e-11
        assert abs(x["guide"]-expected*y["success"]) < 1e-11


def test_guide_potential_shifts_individual_prices_only():
    old, changed = (store.sample(offset=d)["rows"] for d in (0., 1/36))
    assert old["add"]["interval"][1] < changed["add"]["interval"][0]
    assert old["hole"]["interval"][0] > changed["hole"]["interval"][1]
    assert abs(old["promote"]["peak"]["success"]-changed["promote"]["peak"]["success"]) < 1e-11
    for p in motion.FIT:
        np.testing.assert_allclose(motion.records(p)["rates"],
                                   motion.records(p, offset=1/36)["rates"], atol=1e-11)
    with pytest.raises(ValueError):
        store.decode([25, 50, 50], 2, [25]*3, 100, .1)


def test_motion_only_and_independent_three_axis_forecast():
    r = motion.sample()
    m = law.split(motion.ZERO)["add"]
    for field, value in (("rest", m), ("speed2", (RATE/3)**2), ("inertia", m/(RATE/3)**2)):
        a, b = r["model"][field]
        assert a < value < b
    replay = sites.test_forecast(r)
    for key, actual in replay["actual"].items():
        a, b = r["prediction"][key]
        assert a < actual < b
    assert replay["forward"]["residual"] < 5e-11
    assert replay["actual"]["occupied"]-replay["actual"]["opposite"] > .20
    # Keep the two-axis sign error falsifiable against both directions.
    f = motion.spin()
    other = motion.spin(-1)
    assert abs(f["occupied"]-(5+f["reference"])/6) < 1e-11
    assert abs(other["occupied"]-(1+5*f["reference"])/6) < 1e-11
    assert abs(f["occupied"]-other["occupied"]) > .25
    with pytest.raises(ValueError):
        sites.test_forecast(dict(r, pitch=motion.DIAGONAL))


def test_unresolved_phase_and_absent_motion_controls():
    with pytest.raises(ValueError):
        motion.phase([5]*4, 10, .01)
    with pytest.raises(ValueError):
        motion.frequency([[20, 0, 10, 10]]*2, 20, .01)
    with pytest.raises(ValueError):
        motion.fit([(0, .1), (0, .1)])
    with pytest.raises(ValueError):
        law.steps((0, pi))
    # Removing the oriented response preserves the rest line but changes the slope.
    assert law.split(motion.ZERO)["add"] == law.split(motion.ZERO, directed=False)["add"]
    assert law.split(motion.FIT[0], directed=False)["add"] < .31
