"""Independent source check and exact witness for the missing face."""

from fractions import Fraction

import numpy as np
import pytest
from sympy import Rational

from model.candidate_laws.duet.geometry import source

from . import echo_clocks, flight, outside as o


def test_diagonal_identity_and_outside_queries_only():
    rows = o.inverse()[o.diagonal(), :]
    coef = sum((rows[i, :] for i in range(1, 5)), rows[0, :])
    assert list(coef) == (
        [Rational(55217989, 123113787)]
        + [Rational(-1333, 6294)] * 5
        + [Rational(-2653157, 25918692)] * 5
        + [Rational(-14702425, 25918692)] * 5
        + [0] * 4
        + [Rational(724, 2059)] * 10
    )
    assert set(o.HOMES).isdisjoint(o.FACE)
    assert all(o.FACE.isdisjoint(p) for p in o.READ)
    assert set(o.diagonal()).isdisjoint(o.PAIRS.index(p) for p in o.READ)


@pytest.mark.parametrize("shared", [False, True])
def test_all_launches_and_an_independent_source_variation(shared):
    law = "duet_shared" if shared else "duet"
    assert o.ring_lower_bound() > Fraction(1, 64)
    metrics = o.report(shared)
    for endpoint in metrics["ring_interval"]:
        assert o.identify(endpoint, 0) == (law,)
    assert metrics["max_recovery_error"] < 1e-9
    z = 1 if shared else echo_clocks.Q / echo_clocks.P
    pairs, profile = source.exposures(flight.layout()[0], z)
    assert tuple(pairs) == o.PAIRS
    marg, product = o.meter(shared)
    for t in (0, -0.16, 0.16):
        target = profile[:, 0] + t * profile[:, 1]
        answer = o.decode(target @ marg, target @ product, shared)
        np.testing.assert_allclose(answer, target, atol=1e-9, rtol=0)


@pytest.mark.parametrize("shared", [False, True])
def test_hidden_target_can_change_at_fixed_outside_singles(shared):
    # Change just one of the selected joint means. Solve for a physical
    # mixture in both directions inside the 30-edge launch simplex.
    visits = o.forward(shared)
    boundary = [o.PAIRS.index(p) for p in o.links()]
    delta = o.coefficients()[:, 20]
    signs = np.linalg.solve(visits[:, boundary].T, delta[boundary])
    np.testing.assert_allclose(signs @ visits, delta, atol=1e-10, rtol=0)
    weights = 1 / 30 + np.outer([-1.0, 1.0], signs) / (60 * np.abs(signs).max())
    assert weights.min() > 0
    np.testing.assert_allclose(weights.sum(axis=1), 1)
    first, second = weights @ visits
    u, v = o.meter(shared)
    np.testing.assert_allclose(first @ u, second @ u, atol=1e-13, rtol=0)
    change = (first - second) @ v
    np.testing.assert_allclose(np.delete(change, 4), 0, atol=1e-13, rtol=0)
    assert abs(change[4]) > 1e-11
    assert abs((first - second)[o.diagonal()].sum()) > 1e-8


def test_unresolved_and_incompatible_meters():
    assert o.identify(0, 0.01) == ("duet", "duet_shared")
    assert o.identify(0.0003, 0.0001) == ()
    with pytest.raises(ValueError):
        o.identify(1, -1)
    with pytest.raises(ValueError):
        o.decode(np.zeros(14), np.zeros(15), True)


def test_finite_release_rule():
    assert o.risk_bound(110000) == Fraction(5, 104)
    assert o.decide([0.019, 0.02])[0] == "duet_shared"
    assert o.decide([0.0, 0.02])[0] == "duet"
    assert o.ring_score([]) == 0
    assert o.ring_score([(15, 5, 0, 0), (7, 17, 0, 1)]) == pytest.approx(2 - 1 / o.P)
    with pytest.raises(ValueError):
        o.ring_score([(10, 11, 0, 0)])
    with pytest.raises(ValueError):
        o.risk_bound(0)
