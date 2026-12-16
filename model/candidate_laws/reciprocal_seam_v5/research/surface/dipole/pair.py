"""Reversible hole and lower with independent work, neutral calibration and withdrawal."""

from math import log, sqrt

import numpy as np

from .....reciprocal_seam.electric import swap_term
from .... import dynamics as law
from .... import spheres
from .. import leaves
from . import clock, field
from .guide import RADIUS, RISK, TRIALS
from .return_path import LENGTH, PATHS, route, table

ORIGINS = (3, 0)
STOPS = clock.STOPS+(96, 192)
PRICE_RADIUS = 12*sqrt(log(2/RISK)/(2*TRIALS))+2e-11


def bridge():
    """Home 0 proposes gateway 0. Check the original reciprocity and enrolment."""
    checked = leaves.guide(1)
    board = spheres.preparation(1)
    other = int(board["neighbors"][0, 0])
    back = int(board["reverse"][0, 0])
    if (other != 16 or board["neighbors"][other, back] != 0
            or (0, other) not in checked
            or (board["mouths"][0, 0], board["mouths"][other, back]) != ORIGINS):
        raise ArithmeticError("Wrong charge store")
    costs = []
    for f in (-3, 0, 3):
        into = swap_term(5, 0, f)
        out = swap_term(into.left, into.right, into.flux)
        if ((into.left, into.right, into.flux) != (0, 5, f+3)
                or (out.left, out.right, out.flux) != (5, 0, f)):
            raise ArithmeticError("Irreversible store")
        costs.append((into.flux**2-f**2)/18)
    return costs


def path_check(origin, sign):
    """Check all terminal shortest paths on either background and return by full swaps."""
    marker, other = (5, 0) if sign == 1 else (0, 5)
    for n in range(-2, 3):
        for a, b in ((marker, other), (other, marker)):
            terms = law.write(a, b, 3*n)
            moved, = (r for r in terms if r.left == b)
            if (abs(abs(moved.amplitude)**2-.5) > 1e-14 or
                    moved.flux != 3*(n+sign*(1 if a == marker else -1))):
                raise ArithmeticError("Complementary offers disagree")
    for x in range(clock.N):
        for path in PATHS[origin, x]:
            for base in (-1, 0, 1):
                old = np.full(clock.E, base, dtype=int)
                f = old.copy()
                for a, b in zip(path, path[1:]):
                    k, direction = _link(a, b)
                    f[k] += sign*direction
                if not np.array_equal(f-old, sign*route(path)):
                    raise ArithmeticError("Unexpected trajectory")
                for a, b in zip(path[::-1], path[-2::-1]):
                    k, direction = _link(a, b)
                    stocks = (marker, other) if direction == 1 else (other, marker)
                    r = swap_term(*stocks, 3*f[k])
                    if (r.left, r.right) != stocks[::-1] or r.flux % 3:
                        raise ArithmeticError("Failed withdrawal")
                    f[k] = r.flux//3
                if not np.array_equal(f, old):
                    raise ArithmeticError("Unreturned field")


def _link(a, b):
    return clock.CELL_SEAMS.index(tuple(sorted((a, b)))), (1 if a < b else -1)


def calibration():
    """Predict all integrated work kernels from one neutral late table alone."""
    center = np.eye(clock.N)-clock.UNIFORM
    samples = clock.observe(clock.transfer(4), 24, 4)
    pilot = center @ ((samples+samples.T)/2) @ center
    values, axes = np.linalg.eigh(pilot)
    err = clock.N*RADIUS
    low, high = values[1]-err, values[-1]+err
    if not 0 < low < high < 1:
        raise ArithmeticError("The recorded decay is unresolved")
    lookup = {}
    root = values[1:]**(1/24)
    for t in STOPS:
        response = (1-root**t)/(60*(1-root))
        powers = np.arange(1, t)/24
        derivative = np.sum(powers*np.maximum(low**(powers-1), high**(powers-1)))/60
        kernel = (axes[:, 1:]*response) @ axes[:, 1:].T
        lookup[t] = kernel, float(err*derivative)
    return lookup


def read(origin, sign, t, detour):
    """Each price is final squared flux minus prepared squared flux, divided by 18."""
    end = table(t)[origin]
    paths = [p for i in range(clock.N) for p in PATHS[origin, i]]
    probability = np.array([end[p[-1]]/len(PATHS[origin, p[-1]]) for p in paths])
    delta = sign*np.array([route(p) for p in paths])
    exact, sampled = [], []
    rng = np.random.default_rng([2026120113, 70, origin, t, int(detour)])
    for arm in (1, -1):
        for v in range(clock.N):
            voltage = arm*np.array([field.load(v, u, detour) for u in range(clock.N)])
            stop = delta[:, None, :]+voltage[None, :, :]
            price = ((stop**2-voltage**2).sum(axis=2))/2
            if price.min() < -6 or price.max() > 6:
                raise ArithmeticError("Unbounded arm")
            mass = np.repeat(probability/clock.N, clock.N)
            counts = rng.multinomial(TRIALS, mass/mass.sum())/TRIALS
            exact.append(mass @ price.ravel())
            sampled.append(counts @ price.ravel())
    exact, sampled = [np.array(x).reshape(2, clock.N) for x in (exact, sampled)]
    if np.max(abs(exact-sampled)) > PRICE_RADIUS:
        raise ArithmeticError("Unresolved voltage")
    blank = float(end @ LENGTH[origin]/2)
    if np.max(abs(exact.mean(axis=0)-blank)) > 2e-11:
        raise ArithmeticError("Offset")
    return (exact[0]-exact[1])/2, (sampled[0]-sampled[1])/2, blank


def experiment():
    bridge()
    lookup = calibration()
    incidence = field.INCIDENCE
    green = np.linalg.pinv(incidence @ incidence.T, hermitian=True)
    for origin, sign in zip(ORIGINS, (-1, 1), strict=True):
        path_check(origin, sign)
        for t in STOPS:
            prediction, error = lookup[t]
            theory = green @ (np.eye(clock.N)-table(t))
            if np.linalg.norm(theory-prediction) > error:
                raise ArithmeticError("Calibration")
            for detour in (False, True):
                actual, seen, cost = read(origin, sign, t, detour)
                miss = np.max(abs(sign*seen-prediction[origin]))
                if np.max(abs(sign*actual-theory[origin])) > 2e-11 or miss > error+PRICE_RADIUS:
                    raise ArithmeticError("Wrong work from neutral pilot")
                yield dict(start=origin, t=t, detour=detour, measured=float(seen[origin]),
                           target=float(actual[origin]), blank=cost, miss=float(miss),
                           allowance=error+PRICE_RADIUS)


if __name__ == "__main__":
    print(bridge(), PRICE_RADIUS)
    for row in experiment():
        print(row)
