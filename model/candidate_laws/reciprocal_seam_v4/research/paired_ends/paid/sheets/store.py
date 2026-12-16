"""An unwrapped store can distinguish two identical integer-time propagators."""

import numpy as np

from ..read import Unresolved, intersects
from . import FIT, ORIGIN, T, bench, reader

LIFT = 2*np.pi*T


def measures(array, side, word, lifted):
    _, weight, energy, rest, _ = bench.bands(array, word, "common")
    selected = weight*(1+rest/energy)/2
    loss = energy+side*array.fee+lifted*LIFT
    if np.min(np.minimum(abs(loss), abs(loss-1))) <= bench.WIDTH:
        raise ValueError("Pointer overlaps a threshold")
    passing = (loss > 0) & (loss < 1)
    # A translated compact symmetric pointer averages to its centre on this gate.
    return np.array([selected[passing].sum(), selected[passing] @ loss[passing]])


def measure(array, rng, side, lifted):
    raw = [measures(array, side, word, lifted) for word in (*FIT, ORIGIN)]
    return bench.sample(rng, 2*np.array(raw)-1)


def debit(row):
    accept, first = (row+1)/2
    lo, hi = reader.ratio(first, accept, reader.ERROR/2)
    if lo < 0:
        raise Unresolved("No direct work line")
    return lo-reader.DRIFT, hi+reader.DRIFT


def infer(data, frame):
    moving, second, stationary = reader.mean(data, (3, 2))
    result = reader.from_debits(frame, debit(moving), debit(second))
    cost = debit(stationary)
    predicted = reader.predict(frame, result, ORIGIN)[0]
    return dict(rest=result["rest"], stationary=cost, expected=predicted,
                agrees=bool(intersects(cost, predicted)))


def replay(array, rng, side, frame):
    raw = measure(array, rng, side, False)
    shifted = measure(array, rng, side, True)
    check = infer(raw, frame)
    # Bound every low-debit probability even when no signed event passes the cut.
    trial = reader.mean(shifted, (3, 2))
    check["lifted_maximum"] = float(max((trial[:, 0]+1+reader.ERROR)/2))
    return check, dict(ordinary=raw, shifted=shifted)
