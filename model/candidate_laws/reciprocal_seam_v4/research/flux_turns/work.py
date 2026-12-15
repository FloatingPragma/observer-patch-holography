"""One occupied donor versus two. Measure the held fields and all three comparisons."""

from math import asin, log, sqrt

import numpy as np

from ....reciprocal_seam.electric import ElectricField, swap_term
from ...dynamics import PHASE_DENOMINATOR, RATE
from ..charged_words.words import group
from ..internal_charge.balance import clock
from ..internal_charge.tree import OPENINGS
from . import junction, turns

LIMIT = 6*RATE + 27/PHASE_DENOMINATOR


def launch(name):
    """Include both orientations in the observed tensor before resolving spin."""
    z = np.eye(4)
    if name == "one":
        return np.ones(1)
    if name == "parallel":
        return z[0]
    if name == "orthogonal":
        return z[1]
    if name == "singlet":
        return (z[1]-z[2])/sqrt(2)
    raise ValueError("Invalid occupied spin preparation")


def operators(s):
    """Pull the literal address motion back to the four prepared spin inputs."""
    w = group()
    a, _ = w.prepare(1)
    b, _ = w.prepare(1, w.second)
    states = np.array([np.outer(x, y) for x in (a, b) for y in (a, b)])
    v = states.reshape(4, -1).T
    out = []
    for k in range(3):
        t = np.zeros((4*len(s.words),)*2, complex)
        for i, j in enumerate(s.swaps[k]):
            block = states if i == j else np.array([
                junction.transport(s, i, k, x, s.ports) for x in states])
            y = block.reshape(4, -1).T
            u = v.conj().T @ y
            if np.linalg.norm(y-v @ u) > 1e-10:
                raise ValueError("The transported spin leaves the selected doublet")
            t[4*j:4*j+4, 4*i:4*i+4] = u
        # The unrounded matrix is used to check the reduction. Each surviving
        # component is a permutation of the columns with a central factor.
        if np.linalg.norm(t-np.rint(t.real)) > 1e-10:
            raise ValueError("Unexpected rotation")
        out.append(np.rint(t.real))
    return np.array(out)


def instrument(name):
    inputs = launch(name)
    if name == "one":
        s = turns.Release(junction.EDGES, {0: 0, 1: 5, 2: 0, 3: 0}, [0]*3)
        jumps = np.array([s.exchange(k) for k in range(3)])
    else:
        s = junction.source()
        jumps = operators(s)
    v = np.kron(s.launch(), inputs)
    f = np.repeat(s.electric, len(inputs))
    return v, f, jumps


def donor_prices():
    """Open at each donor instead of the active seat and park both uppers outside."""
    legs = ((1, 4), (2, 5))
    sources = ((4, 6), (5, 7))
    held = ElectricField(legs+sources)
    prices = []
    for (a, d), (_, u) in zip(legs, sources, strict=True):
        opening = next(t for t in OPENINGS if t.left == 5)
        held.apply_term(d, u, opening)
        if opening.right != 4 or held.read(d, u) != 0:
            raise ValueError("The opening did not leave the upper parked")
        held.apply_term(a, d, swap_term(0, 5, held.read(a, d)))
        prices.append(sum(int(held.read(*e))**2 for e in legs+sources)/PHASE_DENOMINATOR)
    return prices


def select(name, repeats=48):
    """Retain the common success flag of the price filter on a sharp pair."""
    v, f, t = instrument(name)
    ident = np.eye(len(v))
    h = np.diag(f)+RATE*(3*ident-t.sum(axis=0))
    initial = float(np.vdot(v, h @ v).real)
    q = ident-h/LIMIT
    x = np.linalg.matrix_power(q, repeats) @ v
    success = float(np.vdot(x, x).real)
    x = x/sqrt(success)
    price = float(np.vdot(x, h @ x).real)
    width = float(np.linalg.norm(h @ x-price*x))
    flags = [float(np.vdot(x, f*x).real)*4]
    flags += [float(np.linalg.norm(x-a @ x)**2/4) for a in t]
    # Conditional mean on all other outcomes of the successive commuting flags.
    refused = (initial-success*price)/(1-success) if success < 1 else None
    return dict(prepared=initial, accepted=success, price=price, width=width,
                rejected=refused, flags=flags)


def bounds(p, error):
    """The first flag is a randomly selected charged link, then three difference ports."""
    z = np.asarray(p)
    if z.shape != (5,) or not 0 < error < .1 or not np.all((0 <= z) & (z <= 1)):
        raise ValueError("Missing or unresolved work record")
    def total(row):
        g = asin(sqrt(row[-1]))
        return float(row[0]/4+2*g*row[1:4].sum())
    return [total(np.maximum(0., z-error)), total(np.minimum(1., z+error))]


def sample(trials=2_000_000, seed=617, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    error = sqrt(log(2*20/risk)/(2*trials))+1e-10
    rows = {}
    first, both = donor_prices()
    for name in ("one", "parallel", "orthogonal", "singlet"):
        row = select(name)
        p = np.array([*row["flags"], clock()[1][0]])
        if np.max(p) > 1+1e-10 or np.min(p) < -1e-10:
            raise ValueError("Invalid binary flags")
        k = rng.binomial(trials, np.clip(p, 0, 1))
        cost = bounds(k/trials, error)
        donor = first if name == "one" else both
        total = [donor+y for y in cost]
        base = [0., 0.] if name == "one" else rows["one"]["total"]
        rows[name] = dict(**row, hits=k.tolist(), total=total,
                          addition=[total[0]-base[1], total[1]-base[0]])
    return dict(rows=rows, trials=trials, seed=seed, risk=risk, error=error)
