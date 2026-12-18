"""Check the cost of preparing the counter register after coupling the energies."""

from math import isfinite

import numpy as np

from .....reciprocal_seam_v5.spheres import PINS
from .....reciprocal_seam_v6.geometry import load_sphere
from ...law import Law, hopping
from ...selection import check_cuts
from ..law import prices
from .law import Repair


WEAK = Repair(1/4096)


def radii(diagonal):
    """Bound each local many-fermion energy on every connection and profile."""
    v = np.asarray(diagonal, float)
    if v.ndim != 1 or not v.size or min(v) < 0 or not np.isfinite(v).all():
        raise ValueError("Need one finite spin average per home")
    q = np.arange(4)[:, None]
    return sum(2*n*np.sqrt((g*q)**2+v) for g, n in Law().blocks().values())


def lower_cost(diagonal, coupling):
    """Per-home bounds before averaging over the joint counter measurement."""
    if not isfinite(coupling) or coupling < 0:
        raise ValueError("Use nonnegative coupling")
    r = radii(diagonal)
    electric = 1.5*max(prices())+1e-10
    return (Law().cost*np.arange(4)[:, None]**2 - (1+1.2*coupling)*r
            - (coupling+electric*coupling**2)*r**2 - 1e-8)


def trial_cost(magnitude, faces_per_home, coupling):
    """Uniform counter, all negative X orbitals filled and zero electric flux."""
    gaps = [magnitude*g for g, copies in Law().blocks().values() for _ in range(2*copies)]
    mean = sum(gaps)
    pair = mean**2-.5*sum(v*v for v in gaps)
    return Law().cost*magnitude**2-mean+faces_per_home-coupling*pair


def admission(cost, upper, magnitude):
    """Minimum probability for a uniformly sampled home, allowing correlated profiles."""
    target = cost[magnitude]
    delta = np.delete(cost, magnitude, axis=0).min(axis=0)-target
    if np.min(delta) <= 0:
        raise ValueError("This bound does not favour the proposed magnitude at every home")
    budget = float(upper-np.mean(target))
    if budget < 0:
        raise ArithmeticError("Inconsistent variational bounds")
    # Maximize the expected number of exceptions at fixed mean cost.
    # A home may contribute a fractional exception probability.
    penalty = np.sort(delta)
    n = len(penalty)
    prefix = np.r_[0., penalty.cumsum()]
    k = int(np.searchsorted(prefix, n*budget, side="right")-1)
    if k == n:
        return 0.
    extra = (n*budget-prefix[k])/penalty[k]
    return max(0., 1-(k+extra)/n-1e-9)


def comparison(level, repair=Repair(), tolerance=0.):
    """Predictions for the normal ordered extension in the half-filled sector."""
    if not isfinite(tolerance) or tolerance < 0:
        raise ValueError("Invalid excess energy per home")
    g = load_sphere(level)
    check_cuts(g)
    loops = g["corner_loops"]
    if (g["nb"].shape != (g["n"], 3) or min(map(len, loops)) < 5
            or not np.all(np.bincount(np.concatenate(loops), minlength=g["n"]) == 3)):
        raise ValueError("Expected three incident faces of length at least five")
    t = hopping(g)
    diagonal = np.asarray(t.multiply(t.conj()).sum(axis=1)).real.reshape(-1, 2).mean(axis=1)
    if len(diagonal) != g["n"]:
        raise ValueError("Expected one spin pair per home")
    cost = lower_cost(diagonal+1e-8, repair.coupling)
    trial = [trial_cost(q, len(loops)/g["n"], repair.coupling) for q in range(4)]
    magnitude = int(np.argmin(trial))
    upper = trial[magnitude]+tolerance+1e-8
    return {"level": level, "homes": g["n"], "sha256": PINS["levels"][str(level)]["archive"],
            "rule": repair, "excess_per_home": tolerance, "uniform_trial_means": trial,
            "uniform_lower": cost.mean(axis=1).tolist(), "magnitude": magnitude,
            "probability_lower": admission(cost, upper, magnitude)}
