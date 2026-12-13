"""The kernel bound, geometry control and two independent histories."""

from fractions import Fraction as F
from itertools import product
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ...runner import check
from . import volume_test as m

DOC = json.loads(Path(m.__file__).with_suffix(".json").read_text())


def test_replay_and_fixed_pair():
    check(m.read(), DOC)
    left, base, right = DOC["fixed_pair"]
    np.testing.assert_allclose(
        [r["odd"] for r in DOC["fixed_pair"]], 4 / 103, atol=2e-14
    )
    assert (
        abs(left["agreement_at_16"] - right["agreement_at_16"] - sqrt(7) / 160) < 1e-14
    )
    assert abs(DOC["centre_slope"] + log(19) / sqrt(7)) < 1e-13
    for i, j in product((-1, 1), repeat=2):
        _, weights = m.infer(
            base["repeat_at_16"] + i * 1e-5, base["agreement_at_16"] + j * 1e-5
        )
        errors = abs(weights - np.array([190, 8, 8]) / 206)
        assert errors[0] < 0.0001 and max(errors[1:]) < 0.00029
    assert log(1 + 0.0001 * 206 / 190) - log(1 - 0.00029 * 206 / 8) < 0.0077


def test_all_stops_on_the_three_branches():
    visits = m.a.layer_matrices()
    f, q, x, y = m.d.setup(visits)
    for rho, p in zip(m.d.branches(f), m.PRICE, strict=True):
        np.testing.assert_allclose(q @ rho, p * rho, atol=2e-14, rtol=0)
        for gate in visits:
            for op in (x, y):
                assert abs(m.a.mean(rho, op) - p) < 1e-14
            rho = gate @ rho @ gate.conj().T
        np.testing.assert_allclose(f @ rho @ f.conj().T, rho, atol=1e-14, rtol=0)


def test_uniform_gap_with_rational_bounds():
    # a>.31, pi^2/4>2.46.  e^(-.06) >= .94 and e^(.31*2.46-.03)>1+z+z²/2+z³/6.
    assert (1 - 2 * F(31, 100)) ** 2 > F(1, 7)
    assert F(314, 100) ** 2 / 4 > F(246, 100)
    z = F(31, 100) * F(246, 100) - F(3, 100)
    upper = 10 + 8 / (1 + z + z**2 / 2 + z**3 / 6)
    assert (32 * F(94, 100)) ** 2 * F(3, 14) > upper**2


def test_asymmetric_assignment_is_a_real_control():
    control = DOC["asymmetric_control"]
    loc = np.array(DOC["proposed_equal_mass_positions"])
    assert 0 < min(loc) < max(loc) < 1
    assert loc.mean() > 0.53
    end = pi**2 / 4 * np.mean(1 - loc**2)
    centre = pi**2 / 2 * np.mean(1 - (1 - loc) ** 2)
    assert abs(end - control["end_slope"]) < 1e-13
    assert abs(centre - 3) < 1e-13
    np.testing.assert_allclose(
        centre * m.PRICE[1:], control["centre_slopes"], atol=1e-13, rtol=0
    )
