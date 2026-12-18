"""Check the unrestricted counter comparison separately from the prepared releases."""

import numpy as np
import pytest
from scipy.optimize import linprog

from .....reciprocal_seam_v6.geometry import load_sphere
from ...law import Law, hopping
from .experiment import calculate
from .law import Repair
from .order import WEAK, admission, comparison, lower_cost, radii, trial_cost
from .spectrum import spectroscopy
from .spheres import comparison as held
from .spin import transport


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_counter_exclusion_and_uniform_control(level):
    g = load_sphere(level)
    t = hopping(g)
    v = (t @ t).diagonal().real.reshape(-1, 2).mean(axis=1)
    assert v.mean() < 7.2
    for repair, magnitude, minimum in ((Repair(), 3, .55), (WEAK, 2, .505)):
        out = comparison(level, repair, .05)
        assert out["magnitude"] == magnitude
        assert out["probability_lower"] > minimum
        ceiling = out["uniform_trial_means"][magnitude]+.05
        assert all(bound > ceiling for i, bound in enumerate(out["uniform_lower"])
                   if i != magnitude)
        # Independent check by duality. Each choice of penalty z for a mismatch
        # gives an upper bound on the expected number of exceptions.
        costs = lower_cost(v, repair.coupling)
        z = np.linspace(1., 40., 391)
        baseline = costs[magnitude]
        other = np.delete(costs, magnitude, axis=0).min(axis=0)
        adjusted = np.minimum(baseline, other-z[:, None]).mean(axis=1)
        assert max(1-(ceiling-adjusted)/z) > minimum
        # The held reader uses a tighter radius for the weaker interaction.
        read = held(level, repair, 1e-10 if magnitude == 2 else 1e-8, magnitude)
        weak = read["readings"]["in_flux_steps"][-1]
        assert weak.low <= 12*magnitude <= weak.high
        assert weak.high-weak.low < (2.1 if magnitude == 3 else .15)


def test_one_home_norm_and_exchange_contraction():
    # Project onto the occupied Slater orbitals after forming the actual
    # anticommutator, including all spin hops and a complex connection.
    g = load_sphere(1)
    n = g["n"]
    t = hopping(g, np.linspace(0., 1., len(g["ei"])))
    v = (t @ t).diagonal().real.reshape(-1, 2).mean(axis=1)
    x = 13
    occupied = np.vstack((np.eye(2*n), -np.eye(2*n)))/np.sqrt(2)
    home = (np.arange(4*n) % (2*n))//2 == x
    for q in (2, 3):
        trace, squared, norm = 0., 0., 0.
        for block, repeats in (("weak", 2), ("colour", 3)):
            b = Law().matter(t, block, np.full(n, q)).toarray()
            local = (home[:, None]*b+b*home)/2
            eigen = np.linalg.eigvalsh(local)
            norm += repeats*abs(eigen[eigen < 0].sum())
            projected = occupied.T @ local @ occupied
            trace += repeats*np.trace(projected).real
            squared += repeats*np.linalg.norm(projected)**2
            # A different home has disjoint support after this projection.
            assert np.linalg.norm(projected[~home[:2*n]]) < 1e-12
        assert norm <= radii(v)[q, x]+1e-10
        assert trace == pytest.approx(-48*q)
        for coupling in (1/256, 1/4096):
            expected = 12*q*q+trace-coupling*(trace**2-squared/2)
            assert trial_cost(q, 0., coupling) == pytest.approx(expected)


def test_fractional_budget_not_rounded_to_whole_homes():
    cost = np.array([[2., 2., 6.], [1., 0., 3.], [4., 7., 4.5]])
    upper = 2.
    # Three marginal distributions, no independence or integer assumptions.
    lp = linprog(np.array([0.]*3+[1.]*3+[0.]*3), A_ub=[cost.ravel()], b_ub=[3*upper],
                 A_eq=np.tile(np.eye(3), 3), b_eq=np.ones(3))
    assert lp.success
    assert admission(cost, upper, 1) == pytest.approx(lp.fun/3, abs=1e-8)
    assert admission(cost, 100., 1) == 0.
    with pytest.raises(ValueError):
        admission(cost, upper, 0)
    with pytest.raises(ValueError):
        lower_cost(np.ones(2), -1.)


@pytest.mark.parametrize("repair,magnitude", [(Repair(), 3), (WEAK, 2)])
def test_release_after_counter_audit(repair, magnitude):
    out = calculate(repair, magnitude=magnitude)
    reading = out["readings"]["in_flux_steps"][-1]
    assert reading.low < 12*magnitude < reading.high
    spec = spectroscopy(out)
    assert spec["paired_mean"].low < 6*magnitude < spec["paired_mean"].high
    assert spec["paired_majority_intervals"].low > spec["paired_mean"].high+.1
    spin = transport(repair, seed=5223, magnitude=magnitude)
    if magnitude == 3:
        assert spin["early"]["success_lower"] == 0.
        assert spin["long_clock"]["shots_per_axis"] == 50430
        assert spin["late"]["receiver_ticks"] == 70167200000
        assert spin["late"]["joint_throughout"] > .8
        assert spin["late"]["success_lower"] > .38
        assert spin["late"]["conditional_fidelity"] > .98
        assert spin["two_bases"]["detect_with_probability_at_least"] == .99
    else:
        assert spin["late"]["success_lower"] == 0.
        assert "two_bases" not in spin
