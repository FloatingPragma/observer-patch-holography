"""Unequally spaced analytic clocks, admissibility and matching of echo pairs."""

import numpy as np
import pytest

from . import width


@pytest.mark.parametrize("delay", [1.9, np.pi, 4.1])
def test_general_delay_and_arbitrary_origin(delay):
    angle = 0.09
    # Project the two optical endpoints directly, bypassing the fitting formula.
    starts = np.array([0.2, 0.39, 0.76, 1.13, 1.66])
    eta = np.column_stack((starts, starts + 2 * angle))
    coords = np.log(np.sin(eta / 2) / np.sin((eta + delay) / 2)) + 1.73
    out = width.panel(coords)
    for result in [out["full"], *out["triples"]]:
        assert result["width_over_pi"] == pytest.approx(2 - delay / np.pi, abs=2e-10)
        assert result["angle"] == pytest.approx(angle, abs=2e-10)
    delta = np.max(np.abs(out["fixed_width_residual"]))
    if delay == np.pi:
        assert delta < 1e-12
    else:
        assert delta > 1e-3


def test_fixed_delay_and_missing_observation():
    x = np.arange(5)
    assert width.panel(np.stack((x, x + 0.2), axis=1))["full"]["width_over_pi"] is None
    table = [dict(pairs=[[0, 0.2], [2, 2.2], [j, j + 0.2]]) for j in [1, 3, 4]]
    table[2] = None
    assert width.marks(table).shape == (4, 2)
    table[1]["pairs"][0][1] = 0.5
    with pytest.raises(ValueError, match="different readings"):
        width.marks(table)
