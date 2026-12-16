"""A separate admission rule on signed motion. Keep both integer triples and all refusals."""

from functools import lru_cache
from itertools import pairwise, product

import numpy as np

from ..dipole.return_path import PATHS, LENGTH, step, route
from . import axes, lattice
from .walk import START

WINDOW = 13
DIRECTIONS = np.column_stack((axes.AXES, axes.OTHER))
CELL = axes.BOUNDARY[:6] @ DIRECTIONS
VISIBLE_ERROR = 3*np.sqrt(3)/axes.PHI
OTHER_ERROR = 3*np.sqrt(3)*axes.PHI


def read(key):
    r, s = np.split(np.array(key, dtype=float), 2)
    return (r+axes.PHI*s)/2, (r+(1-axes.PHI)*s)/2


def inside(key, radius=WINDOW):
    """Compare 16*(|other|²-radius²) = a + b*sqrt(5) at half-integral radius."""
    if radius is None:
        return True
    if radius < 0 or int(2*radius) != 2*radius:
        raise ValueError("Nonnegative half-integral bound required")
    r, s = (list(map(int, key[:3])), list(map(int, key[3:])))
    # Multiply the excess by 16 to avoid a denominator.
    u = [2*x+y for x, y in zip(r, s, strict=True)]
    a = sum(x*x+5*y*y for x, y in zip(u, s, strict=True))-4*int(2*radius)**2
    b = -2*sum(x*y for x, y in zip(u, s, strict=True))
    if a <= 0:
        return b <= 0 or a*a >= 5*b*b
    return b < 0 and a*a <= 5*b*b


@lru_cache(maxsize=None)
def corrected(a, b, root=START):
    """Net and gross electric charges of one approved move with a canonical return."""
    path = PATHS[root, a][0]
    target = PATHS[root, b][0]
    # First perform a genuine registered transfer. Then retrace it, withdraw and reload.
    sequence = (a, b)+path[::-1]+target[1:]
    final, prices = axes.transport(sequence, route(path).copy())
    if not np.array_equal(final, route(target)):
        raise ArithmeticError("Field was not restored to the chosen path")
    return sum(prices), sum(max(0., p) for p in prices), len(prices)-1


def rounding_certificate():
    """Bound every prefix when a rounding coordinate crosses its half-integer."""
    peak = 0.
    for i, (a, b, c) in enumerate(axes.TRIANGLES[:6]):
        tail = PATHS[START, a][0]
        path = tail+(b, c)+tail[::-1]
        for signs in product((-1, 1), repeat=5):
            doubled = np.insert(signs, i, -1) @ lattice.BASIS
            for u, v in pairwise(path):
                k, sign = step(u, v)
                doubled += 2*sign*axes.LIFT[k]
                if not inside(doubled, WINDOW):
                    raise ArithmeticError("Rounding misses half window")
                peak = max(peak, np.linalg.norm(read(doubled)[1])/2)
    return float(peak)


def program(target):
    """A path in the lift following the nearest-integer rounding of a straight segment."""
    coefficients = np.r_[target, np.zeros(3)] @ np.linalg.inv(CELL)
    events = []
    for i, value in enumerate(coefficients):
        for k in range(int(np.floor(abs(value)+.5))):
            events.append(((k+.5)/abs(value), i, 1 if value > 0 else -1))
    path = [START]
    for _, i, direction in sorted(events):
        a, b, c = axes.TRIANGLES[i]
        tail = PATHS[START, a][0]
        path.extend(tail[1:])
        path.extend((b, c) if direction == 1 else (c, b))
        path.extend(tail[::-1])
    return tuple(path)


def trip(target, radius=WINDOW):
    """Booked full swaps. A veto halts the programme and retains its prefix."""
    stock = START
    counts = np.zeros(30, dtype=int)
    key = np.zeros(6, dtype=int)
    paid = positive = attempts = extra = 0
    peak = 0.
    path = program(target)
    for a, b in pairwise(path):
        k, sign = step(a, b)
        updated = key+sign*axes.LIFT[k]
        if not inside(updated, radius):
            break
        peak = max(peak, np.linalg.norm(read(updated)[1]))
        net, gross, overhead = corrected(a, b)
        paid += net
        positive += gross
        extra += overhead
        counts[k] += sign
        key = updated
        attempts += 1
        stock = b
    if paid != LENGTH[START, stock]/2 or not np.array_equal(counts @ axes.LIFT, key):
        raise ArithmeticError("Inconsistent terminal record")
    x, y = read(key)
    done = attempts == len(path)-1
    miss = np.linalg.norm(target-x)
    if done and (miss > VISIBLE_ERROR+1e-10 or np.linalg.norm(y) > OTHER_ERROR+1e-10):
        raise ArithmeticError("Survey missed the predicted ball")
    live, charges = axes.transport(path[:attempts+1], np.zeros(30, dtype=int))
    if not np.array_equal(live, counts) or sum(charges) != live @ live/2:
        raise ArithmeticError("Stored current")
    if done and (stock != START or np.linalg.norm(x)**2 > 20*sum(charges)+1e-7):
        raise ArithmeticError("Work bound")
    return dict(done=done, key=tuple(map(int, key)), attempts=attempts, peak=float(peak),
                miss=float(miss), stored=float(sum(charges)), net=paid,
                positive=positive, extra=extra)


def survey(radius=WINDOW):
    targets = [8*np.array(a) for a in product(range(-2, 3), repeat=3)]
    targets += [np.array([128, 0, 0]), np.array([-128, 64, 32])]
    reports = [trip(target, radius) for target in targets]
    hits = [r for r in reports if r["done"]]
    if len(set(r["key"] for r in hits)) != len(hits):
        raise ArithmeticError("Distinct target boxes agree")
    return dict(bound=radius, reached=len(hits), attempted=len(reports),
                peak=max(r["peak"] for r in reports),
                miss=max(r["miss"] for r in hits), last=reports[-1])


if __name__ == "__main__":
    lattice.certify()
    for setting in (WINDOW, WINDOW/2, None):
        print(survey(setting))
