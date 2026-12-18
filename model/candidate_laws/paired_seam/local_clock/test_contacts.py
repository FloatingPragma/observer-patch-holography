"""Recover the enrolled comparisons without giving the reader addresses of neighbours."""

import numpy as np
import pytest

from .comparison import compare, experiment
from .panel import PENTAGON, STAR, Panel
from .survey import expansion, intervene, recover, tag_tables


def test_feedback_after_a_count_reaches_remote_observers():
    p = Panel(STAR, "colour")
    for pulse in (0.0, 0.41):
        probability = np.sin(np.sqrt(17) * pulse)**2 / 17
        for exposure in (0.015, 0.46):
            tags = tag_tables(p, exposure)
            for y in (0, 3):
                full = intervene(p, 16, y, exposure, pulse)
                assert np.min(full) >= 0 and np.max(abs(full.sum(axis=1) - 1)) < 1e-12
                contrast = (full[0] - full[1]) @ [-1, 0, 1] / 2
                assert abs(contrast - probability * tags[16][y]) < 1e-14


@pytest.mark.parametrize("layout", [STAR, PENTAGON])
def test_survey_from_one_tag_per_sender(layout):
    panel = Panel(layout, "colour")
    rows = tag_tables(panel, 0.015)
    estimate = recover(rows, 1e-5)
    true = {x: [] for x in layout.homes}
    for i, j in layout.links():
        x, y = layout.homes[i], layout.homes[j]
        true[x].append(y)
        true[y].append(x)
    assert estimate == {x: tuple(sorted(neighbours)) for x, neighbours in true.items()}
    with pytest.raises(ValueError, match="resolved"):
        recover(rows, 0.001)


def test_two_routes_and_a_live_electric_field():
    panel = Panel(PENTAGON, "colour")
    assert panel.size == 3276
    coefficients = expansion(panel, 4)
    assert np.array_equal(coefficients[0], np.eye(5))
    assert np.max(abs(coefficients[[1, 3]])) < 1e-14
    assert np.array_equal(coefficients[2, 0], [-2, 1, 0, 0, 1])
    assert abs(coefficients[4, 0, 2] - 0.25) < 1e-12
    # The two components are propagated separately in fixed-number sectors.
    out = compare(experiment(PENTAGON, "colour"), 1e-6)
    assert out["max_error"] < 1e-12
    assert out["remote"].low < 0.34 * np.sqrt(17) < out["remote"].high


def test_no_graph_when_reciprocal_or_strength_checks_fail():
    rows = tag_tables(Panel(STAR, "colour"), 0.015)
    rows[0][16] = 0
    with pytest.raises(ValueError, match="reciprocal"):
        recover(rows)
    rows[0][16] = rows[0][4] / 2
    with pytest.raises(ValueError, match="Ambiguous"):
        recover(rows)
