"""Check the transfer against occupation counts and changes to the generator."""

import numpy as np
import pytest

from ..sector import Law
from .comparison import compare, experiment, settings
from .panel import STAR, Panel
from .reader import angle, angle_ratio, relay
from .sectors import responses


@pytest.mark.parametrize("block", ["colour", "weak"])
def test_direct_projection_includes_all_nine_counts(block):
    p = Panel(STAR, block)
    raw = experiment(STAR, block)[3]
    counts = np.array([-1, 0, 1])
    for i, t in enumerate(settings(3, False)):
        for j, s in enumerate(settings(16, True)):
            table = p.joint(1, 2, 0.77, s, t)
            assert np.min(table) >= 0 and table[1, 1] > 0
            assert abs(table.sum() - 1) < 1e-12
            assert abs(counts @ table @ counts - raw[i, j]) < 1e-12


def test_sector_calculation_against_unreduced_fermion_matrix():
    p = Panel(STAR, "colour", Law(electric=0.8, imbalance=1.3, hop=1.2))
    bookings = [(x, y, t) for x in (0, 16, 3) for y in (16, 3, 4) for t in (0.17, 0.61)]
    for matrix, (x, y, t) in zip(responses(p, bookings), bookings, strict=True):
        direct = p.direct(STAR.homes.index(x), STAR.homes.index(y), t)
        assert np.max(abs(matrix - direct)) < 1e-12


def test_independent_banks_and_the_two_clock_advances():
    reports = {}
    for block, cost in [("colour", 4), ("weak", 6)]:
        tables = experiment(STAR, block)
        exact = compare(tables)
        assert exact["max_error"] < 1e-12
        reports[block] = compare(tables, error=1e-7)
        expected = 0.17 * 2 * np.hypot(cost, 1)
        for reading in ("home", "remote"):
            for bounds in (exact[reading], reports[block][reading]):
                assert bounds.low <= expected <= bounds.high
        # The same timing information survives a change of charge rule,
        # even though the count correlations change.
        repair = experiment(STAR, block, Law(branch="repair"))
        assert abs(repair[0] - tables[0]).max() > 1e-4
        revised = compare(repair)
        assert revised["max_error"] < 1e-12
        assert revised["remote"].low <= expected <= revised["remote"].high

    ratio = angle_ratio(reports["colour"]["remote"], reports["weak"]["remote"])
    assert ratio.low < np.sqrt(37 / 17) < ratio.high
    assert ratio.high - ratio.low < 0.05


def test_no_assignment_if_signal_or_detector_is_singular():
    with pytest.raises(ValueError, match="Unresolved"):
        compare(experiment(STAR, "weak", Law(hop=0)))
    with pytest.raises(ValueError, match="Unresolved"):
        compare(experiment(STAR, "weak", conversion=0))
    with pytest.raises(ValueError, match="Unresolved"):
        angle(np.ones((3, 3)), np.eye(3))


@pytest.mark.parametrize("block", ["colour", "weak"])
def test_false_clocks_excluded_at_declared_precision_only(block):
    for options in ({"same_sign": True}, {"offsets": [1, 0, 0, 0]}):
        tables = experiment(STAR, block, **options)
        with pytest.raises(ValueError, match="Incompatible"):
            angle(tables[0], tables[4])
        target = tables[3]
        for error in (1e-9, 1e-7):
            template = relay(*tables[:3], error)
            expected, bound = template.predict(target[template.pivot], error)
            excluded = np.max(abs(expected - target)) > bound + error
            ambiguous = block == "weak" and "offsets" in options and error == 1e-7
            assert excluded != ambiguous


def test_finite_bounds_cover_perturbed_tables_including_negative_gain():
    rng = np.random.default_rng(216)
    original = experiment(STAR, "colour")
    original[4] *= -0.5
    error = 1e-7
    for _ in range(40):
        trial = [a + rng.uniform(-error, error, a.shape) for a in original]
        out = compare(trial, error)
        assert out["max_error"] <= out["prediction_bound"] + error
        assert out["remote"].low < 0.34 * np.sqrt(17) < out["remote"].high
