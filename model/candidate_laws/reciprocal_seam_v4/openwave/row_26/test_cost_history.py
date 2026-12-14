import json
import numpy as np

from . import cost_history as c
from .history_check import compare
from ..row_27 import port_pulse as port

DATA = json.loads(c.OUT.read_bytes())


def test_calibration_and_signed_formula():
    compare(c.read(), DATA, ("rates", "predictions", "coefficients", "gain"))
    assert DATA["ranks"] == [4, 7, 8, 10]
    assert np.all(np.array(DATA["gain"]) / c.SCALE < [52, 1.46])
    for x in c.basis(3):
        y = np.rint(x * 2520)
        assert np.max(abs(y)) < 2**23
        rates = c.selected(y)
        assert 24 * c.signed(y) == np.array([-2, 0, -3, 6, -10, 0, 16, 0, 0, 0]) @ rates


def test_independent_source_and_held_challenge():
    data = json.loads(c.ns.OUT.read_bytes())
    for name, old in data["differences"].items():
        assert abs(DATA["trials"][name]["predictions"][0] - old[4]) <= 1
    states, (a, b) = port.h.h.distributions()
    older = json.loads(port.OUT.read_bytes())
    # Register all outcomes in fresh forward trials. Use an actual complex port.
    swaps = c.ns.src.o.swaps(3)
    proj = [(np.eye(243) - swaps(i, i + 1)) / 2 for i in range(4)]
    forecasts = []
    for trial in (states[0], states[2]):
        row = [1, np.trace(proj[2] @ trial).real]
        for wait, link in c.TESTS:
            for first in (proj[2], np.eye(243) - proj[2]):
                y = first @ trial @ first
                for u in (a, b, a)[:wait]:
                    y = u @ y @ u.conj().T
                row.append(np.trace(proj[link - 1] @ y).real)
        readings = np.array(row)[c.PICK]
        np.testing.assert_allclose(readings, c.selected(trial), atol=1e-13, rtol=0)
        forecasts.append(readings @ np.array(DATA["coefficients"])[:, 1] / c.SCALE)
        direct = [port.measure(trial, (a, b), sign)[0][2, 0, 0] for sign in (1, -1)]
        assert abs(forecasts[-1] - direct[0] + direct[1]) < 1e-9
    assert older["predicted_aligned_contrast"][2][0] == "-741/4000000"
    assert abs(forecasts[1] - forecasts[0] + 0.00018525) < 1e-9


def test_five_terminal_choices_needed_with_this_sender():
    from itertools import combinations
    from sympy import Matrix

    m = Matrix(
        (
            np.array([np.r_[x.trace().real, c.record(x).ravel()] for x in c.basis(2)])
            * 512
        )
        .astype(int)
        .tolist()
    )
    # Position 1 is the initial link again. Include its odd marginal for free.
    assert (
        max(
            m[:, [0, 3] + [2 * i + j for i in w for j in [1, 2]]].rank()
            for w in combinations([0, 2, 3, 4, 5, 6, 7], 4)
        )
        == 9
    )
