"""Stationary charge comparisons with zero mean change in local load."""

from dataclasses import dataclass
import json
from cmath import exp
from math import asin, log, pi, sqrt

import numpy as np

from ....electric import repair_terms, swap_term
from . import medium_source as source

# A is the receiving side of the archived strict write. B supplies the transfer.
A, B = source.B, source.A
U, L = source.U, source.L
BRIDGE = (10, 11)
EDGES = (BRIDGE, *zip(A, A[1:]), *zip(B, B[1:]))


@dataclass(frozen=True)
class Layout:
    # Each tuple names the three colours in order. Other entries are single slots.
    colours_a: tuple
    lower_a: int
    upper_a: int
    receive_lower: int
    colours_b: tuple
    lower_b: int
    receive_colours: tuple
    receive_upper: int


MATCH = Layout((1, 6, 7), 2, 3, 0, (0, 2, 5), 4, (1, 3, 6), 7)
CONTROL = Layout((0, 5, 6), 3, 2, 1, (1, 4, 6), 3, (0, 2, 7), 5)


def transpose(start, end):
    """Exchange endpoint stocks while restoring all intervening labels."""
    line = B[::-1] + A
    i, j = sorted((line.index(start), line.index(end)))
    way = tuple((x, y) if (x, y) in EDGES else (y, x)
                for x, y in zip(line[i:j], line[i+1:j+1], strict=True))
    return way + way[-2::-1]


def walk(labels, route):
    """Compare every sharp transfer and booked wait with the full Gauss cuts."""
    labels = labels.copy()
    field = source.transport(EDGES, labels)
    squares = []
    for edge in route:
        if edge is not None:
            i, j = edge
            term = swap_term(labels[i], labels[j], field[edge])
            labels[i], labels[j], field[edge] = term.left, term.right, term.flux
            if field != source.transport(EDGES, labels):
                raise ValueError("Charge and reciprocal flux disagree")
        squares.append(sum(x*x for x in field.values()))
    return labels, tuple(squares)


def prepare(layout, depth):
    """Condition on each strict record, then align to a common neutral pair."""
    if not set(EDGES) <= set(source.aperture(12)[0]):
        raise ValueError("Unenrolled path")
    if depth not in range(5):
        raise ValueError("Need room on both twelve-site arms")
    a, b = A[depth:], B[depth:]
    blank = dict.fromkeys(A+B, 0)
    for arm, slots in ((a, layout.colours_a), (b, layout.colours_b)):
        for colour, slot in enumerate(slots, 1):
            blank[arm[slot]] = colour
    blank[a[layout.lower_a]] = blank[b[layout.lower_b]] = L
    blank[a[layout.upper_a]] = U
    align = transpose(11, a[layout.upper_a]) + transpose(10, b[layout.lower_b])
    initial, _ = walk(blank, align[::-1])
    if (initial[10], initial[11]) != (L, U):
        raise ValueError("Bad loading permutation")
    initial[10], initial[11] = 6, 0
    flux = source.transport(EDGES, initial)
    if flux[BRIDGE] != 0:
        raise ValueError("Strict work seam must start blank")
    terms = repair_terms(6, 0, flux[BRIDGE])
    for term in terms:
        labels = {**initial, 10: term.left, 11: term.right}
        if source.transport(EDGES, labels) != {**flux, BRIDGE: term.flux}:
            raise ValueError("Bad strict write")
        corrected, _ = walk(labels, (BRIDGE if term.left == U else None, *align))
        if corrected != blank:
            raise ValueError("Sharp launch did not reach the common blank")
    add = transpose(b[layout.lower_b], a[layout.receive_lower])
    remove = transpose(a[layout.upper_a], b[layout.receive_upper])
    for i, j in zip(layout.colours_a, layout.receive_colours, strict=True):
        remove += transpose(a[i], b[j])
    size = max(len(add), len(remove))
    return blank, tuple(route + (None,)*(size-len(route)) for route in ((), add, remove))


def costs(labels):
    flux = source.transport(EDGES, labels)
    return (sum(flux[x, y]**2 for x, y in zip(A, A[1:])),
            sum(flux[x, y]**2 for x, y in zip(B, B[1:])), flux[BRIDGE]**2)


def arm_reading(labels, arm):
    return source.readings([labels[i] for i in arm])


def replacement_records():
    """Four exact signed transfers on the first blank with a supplied store on B."""
    blank, _ = prepare(MATCH, 0)
    # Three upper singles and a double balanced by three colour singles.
    for slot, stock in zip((1, 3, 6, 7, 8, 9, 10), (U, U, U, 6, 1, 2, 3), strict=True):
        if blank[B[slot]]:
            raise ValueError("Occupied store slot")
        blank[B[slot]] = stock
    routes = {
        "weak_exchange": transpose(A[3], B[4]),
        "colour_exchange": transpose(A[1], B[1])+transpose(A[6], B[3])+transpose(A[7], B[6]),
        "single": transpose(A[0], B[4]),
        "double": transpose(A[0], B[7]),
    }
    results = {}
    for name, route in routes.items():
        held, _ = walk(blank, route)
        if walk(held, route[::-1])[0] != blank:
            raise ValueError("Failed to return the store")
        def difference(arm):
            before, after = arm_reading(blank, arm), arm_reading(held, arm)
            return {k: after[k]-before[k] for k in before}

        a, b = difference(A), difference(B)
        if (any(a[k]+b[k] for k in a) or a["thirds"] != -3
                or source.transport(EDGES, held)[BRIDGE] != 3):
            raise ValueError("Inconsistent transfer")
        results[name] = dict(a, in_window=abs(a["twice_t3"]) <= 1)
    return results


def comparison(layout, depth):
    blank, routes = prepare(layout, depth)
    rows = []
    for route in routes:
        held, forward = walk(blank, route)
        final, backward = walk(held, route[::-1])
        if final != blank:
            raise ValueError("Route failed to reset")
        rows.append(dict(A=arm_reading(held, A), B=arm_reading(held, B),
                         cuts=costs(held), phase_sum=sum(forward+backward)))
    return rows


def fringe(rows, ticks, angle_a=0., angle_b=0.):
    """Complex return against blank after removing the zero-delay route phases."""
    blank, added, hole = rows

    def phase(row):
        dwell = (sum(row["cuts"])-sum(blank["cuts"]))*ticks/108
        drive = sum(angle*(row[side]["load"]-blank[side]["load"])
                    for side, angle in (("A", angle_a), ("B", angle_b)))
        return exp(-1j*(dwell+drive))

    return (4*phase(added)+phase(hole))/5


SHOTS = 65536
ANGLE = 2*pi/5
SETTINGS = ((0., 0.), (ANGLE, ANGLE), (ANGLE, 0.), (0., ANGLE))


def acquire(rows, rng):
    hands = np.array([fringe(rows, 1, *s) for s in SETTINGS])
    return rng.binomial(SHOTS, np.clip((1+np.c_[hands.real, hands.imag])/2, 0, 1))


def infer(counts):
    """Return one-step intervals assuming the principal branch and unit visibility."""
    if (counts.shape != (4, 2) or not np.issubdtype(counts.dtype, np.integer)
            or np.any(counts < 0) or np.any(counts > SHOTS)):
        raise ValueError("Expected complete quadrature counts")
    radius = 2*sqrt(log(4*40/.01)/SHOTS)
    real, imag = 2.*counts.T/SHOTS-1
    z = real + 1j*imag
    if np.any(abs(abs(z)-1) > radius):
        raise ValueError("Lost fringe visibility")
    lo, hi = -np.angle(z)-asin(radius), -np.angle(z)+asin(radius)
    if np.any(lo <= -pi) or np.any(hi >= pi):
        raise ValueError("Unresolved turn")
    return np.c_[lo, hi]


def main():
    rng = np.random.default_rng(2026120113)
    for layout in (MATCH, CONTROL):
        for depth in range(5):
            rows = comparison(layout, depth)
            if rows[1]["cuts"] != rows[2]["cuts"]:
                raise ValueError("The charged alternatives split")
            counts = acquire(rows, rng)
            intervals = infer(counts)
            shift = 0 if layout == MATCH else 15
            for (low, high), (a, b) in zip(intervals, SETTINGS, strict=True):
                if not low <= (9+18*depth+2*shift)/108+a-b <= high:
                    raise ValueError("Pulse or dwell prediction rejected")
            print(json.dumps(dict(control=layout == CONTROL, depth=depth, rows=rows,
                                  counts=counts.tolist(), intervals=intervals.tolist())))


if __name__ == "__main__":
    main()
