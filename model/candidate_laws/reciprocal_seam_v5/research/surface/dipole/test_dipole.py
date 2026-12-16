"""Check the charged delivery, controller, voltage reader and single-pair exclusion."""

from itertools import product

import numpy as np
import pytest

from .... import dynamics as law
from . import clock, detector, field, gates, guide, lifetime, pair, return_path as paths


def test_dimension_from_one_neutral_table():
    cal = clock.measured()
    assert cal.modes.shape == (12, 3)
    assert cal.gain == pytest.approx((1-(5-np.sqrt(5))/60)**24, abs=1e-5)
    results = clock.compare(cal)
    assert results[48]["bound"] < .007
    control = clock.controls(cal)
    assert .46 < control["leakage"] < .48 and control["frozen"] == 11
    # The antipodal mixture and the uniform preparation have the same dipole.
    contrast = -np.ones(12)/12
    contrast[[0, np.argmax(paths.LENGTH[0])]] += .5
    assert np.linalg.norm(contrast @ cal.modes) < .00004
    for t in clock.STOPS:
        assert np.linalg.norm(contrast @ paths.table(t)-.9**t*contrast) < 1e-12


def test_complete_tapes_on_two_offers_including_repeats():
    direct = np.zeros((30, 5, 12))
    for j, k in product(range(30), repeat=2):
        initial = law.launch((5,)+(0,)*11, (0,)*30)
        intermediate = law.visit(initial, (*clock.CELL_SEAMS[j], j))
        result = law.visit(intermediate, (*clock.CELL_SEAMS[k], k))
        for (word, f), p in law.distribution(result).items():
            direct[np.arange(30), 2+np.array(f)//3, word.index(5)] += p/(30*30)
    assert np.max(abs(direct-field.propagate(2)[:, :, 0])) < 2e-12


def test_work_from_neutral_reader_across_guides():
    records = list(detector.experiment())
    assert len(records) == 24
    for reading in records:
        assert reading["miss"] < reading["bound"] < .1*reading["third"]
        assert reading["cost"] > 0 and reading["contrast"] > 0
        assert reading["double"] > 3e-6
    assert guide.survey(1)["address"] == (9, 2)


@pytest.mark.parametrize("delay", clock.STOPS)
def test_priced_paths(delay):
    p = paths.table(delay)
    reference = p @ p.T-clock.UNIFORM
    earlier = np.linalg.pinv(field.INCIDENCE @ field.INCIDENCE.T) @ (np.eye(12)-p)
    visible = field.bank(delay)
    assert np.max(abs(visible.loaded-p @ earlier)) < 2e-11
    for alternate in (False, True):
        base = field.bank(delay, alternate)
        assert np.max(abs(base.contrast()-reference)) < 2e-11
        assert base.initial.mean() == pytest.approx(23/24 if alternate else .75)
        for reduced in (False, True):
            true, measured, tol = paths.comparison(delay, alternate, reduced)
            assert np.max(abs(true-reference)) < 2e-11
            assert np.max(abs(measured-true)) < tol < .00018
            r = paths.statistics(delay, reduced)
            assert r["stored"] < .75 < base.spent
            assert r["paid"] == pytest.approx(base.increment)
            assert paths.statistics(delay+1, reduced)["stored"] == pytest.approx(
                r["stored"]+r["paid"]+r["change"])


def test_controlled_stationary_energy_and_distinct_clocks():
    for reduced in (False, True):
        r = paths.statistics(None, reduced)
        assert r["stored"] == pytest.approx(.75)
        assert r["interventions"] == pytest.approx(29/720)
        assert r["paid"] == pytest.approx(19/720)
        assert r["change"] == pytest.approx(-19/720)
        assert r["swaps"] == pytest.approx((112 if reduced else 124)/720)
        assert r["positive"] == pytest.approx((43 if reduced else 46)/720)
    assert field.blank(500)[0] > 13


def test_opposed_work_is_not_the_pair_price():
    assert pair.bridge() == [-.5, .5, 1.5]
    results = list(pair.experiment())
    assert len(results) == 20
    for row in results:
        assert row["miss"] < row["allowance"] < .000024
        if row["t"] == 192:
            assert abs(abs(row["measured"])-7/36) < .000012
            assert row["blank"] > .749


@pytest.mark.parametrize("spacing", [24, 48])
def test_failure_of_isolated_pair_and_residual_occupation(spacing):
    for delay in pair.STOPS:
        result = lifetime.first(delay)
        assert result["rates"][0] < result["rates"][1]
    result = lifetime.repeated(spacing)
    assert result["min_exit"] > .33 and 2.4 < result["mean"] < 2.7
    end = result["records"][-1]
    assert end[0] == 16 and end[2][-1] < .00024
    # Keeping every event, the right cell can hold many lowers. Its initial
    # excess still biases the mean at the stop in the separate count test.
    _, with_pair, without = lifetime.contrast(spacing)[-1]
    assert with_pair-without > .25 and without > 4


@pytest.mark.parametrize("delay", [24, 48])
def test_external_readers(delay):
    expected = field.bank(delay).contrast()
    rows = [gates.read(i, delay, expected) for i in range(1, 5)]
    assert [sum(r["rank"].get(j, 0) for r in rows) for j in range(4)] == [9, 520, 3276, 2995]
    assert sum(r["rates"] for r in rows) == 6791*156
    assert max(max(r["errors"]) for r in rows) < 5e-6
    assert next(gates.mouths(1)) == (0, ((1, 3, 2), (3, 16, 0), (10, 4, 8)))


def test_alternate_route_is_independent_of_the_first_twelve_readings():
    for i in range(12):
        response, decoder, alternative = gates.settings(i)
        assert np.linalg.norm(decoder, np.inf) == 30
        assert not any(np.allclose(alt, alternative) for alt in response)
