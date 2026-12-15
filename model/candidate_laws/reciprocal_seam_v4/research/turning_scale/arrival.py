"""Check withheld frequencies and compare the two orders of actual route changes."""

from itertools import combinations

import numpy as np

from ..two_lane import counts, guide, reader
from . import frame, meter


def flight(filled, forecasts, rng, *, reverse):
    out = []
    for row in forecasts:
        case = row["case"]
        record = meter.fringe(filled, case, row["wave"], row["duration"], rng, reverse=reverse)
        x, y = reader.point(record, case)
        a, b, error = row["prediction"]
        out.append(dict(**row, record=record, misses=[abs(x-a) > error, abs(y-b) > error]))
    return out


def analyse(rho, rng):
    ports = list(frame.I)
    for i, j in combinations(range(4), 2):
        ports.extend((frame.I[i]+phase*frame.I[j])/np.sqrt(2) for phase in (1, 1j))
    return [counts.draw(rng, np.vdot(v, rho @ v).real) for v in ports]


def rotations():
    seen = set()
    for u in frame.turns():
        a = frame.rotation(u)
        key = tuple(a.ravel())
        if key not in seen:
            yield a, u
            seen.add(key)


def compare(filled, rng, *, omit):
    k = np.array([1, 2, 0])
    f = frame.flight(k, 3)
    records = []
    for case in ("add", "remove"):
        rho = meter.exchange(filled, case)[:4, :4]
        for a, u in rotations():
            v = frame.I if omit else u
            rotated = frame.flight(a @ k, 3)
            x = analyse(guide.apply(rho, rotated @ v), rng)
            y = analyse(guide.apply(rho, v @ f), rng)
            errors = [abs(counts.frequency(i)-counts.frequency(j))
                      for i, j in zip(x, y, strict=True)]
            records.append(dict(case=case, turn=a.tolist(), first=x, last=y,
                                misses=sum(error > 2*counts.ERROR for error in errors)))
    return records


def commutator(filled, sectors, rng):
    """The central sign acts on every guide column, including the spectators."""
    x, y = frame.RIGHT[:2]
    first = frame.rotation(x) @ frame.rotation(y)
    second = frame.rotation(y) @ frame.rotation(x)
    if not np.array_equal(first, second):
        raise ValueError("The two address maps differ")
    loop = (x @ y).T @ y @ x
    # The common impulse and free flight conjugate a scalar loop to itself.
    if not np.array_equal(loop, -frame.I):
        raise ValueError("Expected central half-turn commutator")
    out = {}
    for case in ("blank", *meter.CASES):
        rho = list(sectors)
        if case != "blank":
            rho[0] = meter.exchange(filled, case)[:4, :4]
        # Trace of a one-body lift on a filled Slater input.
        amplitude = np.prod([np.linalg.det(np.eye(len(r))-2*r) for r in rho])
        out[case] = counts.draw(rng, (1+amplitude.real)/2)
    return out
