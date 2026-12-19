"""What can retiming each local Loom commitment change about a fixed chart?"""

from fractions import Fraction
import json
from math import factorial

import numpy as np

from ..chime.memory import chart
from ..unison.versions import hashes
from . import journal_range
from .connection import S
from .diamonds import order
from .latency import packet
from .remote_trips import HERE, KEYS

HOMES = (0, 126, 163, 314)
LABELS = (1, 13, 19, 25, 37)


def comparisons(lags):
    """Count failed premises, requiring no interpretation for the other pairs."""
    # Rows are origins. Two directed tests per home and short step.
    sides = np.roll(np.arange(4), 1)
    across = (np.arange(4) + 2) % 4
    i = np.arange(4)
    side = lags[i, sides]
    back = lags[sides, i]
    return {
        "missed": 3 * int(np.sum(side > 12) + np.sum(back > 12)),
        "additional": 2 * int(np.sum(lags[i, across] <= 18)),
    }


def sphere_lags():
    """Bracket all round distances exactly using cosine, in 3/20 radian steps."""
    def bracket(k):
        x = Fraction(3*k, 20)
        if not 0 < x <= 3:
            raise ValueError("outside the selected half circle")
        terms = [(-1)**j * x**(2*j) / factorial(2*j) for j in range(10)]
        return sum(terms), sum(terms[:-1])

    # Distinct homes have unit vectors with these dot products.
    for lag, dot in [(11, Fraction(-1, 100)), (20, Fraction(-98, 100))]:
        if not bracket(lag)[1] < dot < bracket(lag-1)[0]:
            raise ArithmeticError("round lag not certified")
    return np.array([np.roll([1, 11, 20, 11], i) for i in range(4)])


def compare_all(actual, predicted, count):
    """Compare every pair with increasing labels, including local pairs."""
    gaps = np.arange(1, count)[:, None, None]
    reached = gaps >= actual
    error = reached != (gaps >= predicted)
    return dict(pairs=8 * count * (count-1), errors=int(((count-gaps)*error).sum()))


def change(parents, payload, roots, slots, close, home, label, seam):
    """Recommit a single perturbed electric report in both homes. Return first lags."""
    start = label-1
    # In the active layout, three float64 closings precede the stop flag and sign.
    block = payload[start].copy()
    reports = np.ascontiguousarray(close[start, slots], dtype="<f8")
    if not np.array_equal(block[:, -26:-2], reports.view("u1")):
        raise ValueError("unexpected meter bytes")
    owners = np.where(slots == seam)[0]
    if len(set(owners)) != 2 or home not in owners:
        raise ValueError("not a shared report")
    reports[slots == seam] += 1 / np.sqrt(S)
    block[:, -26:-2] = reports.view("u1")
    state = roots[start]
    onset = np.full(4, -1, dtype=int)
    for lag in range(LABELS[-1]-label+1):
        item = payload[start+lag] if lag else block
        state = hashes(state[parents], item)
        changed = (state != roots[label+lag]).any(axis=1)
        if not lag and set(np.flatnonzero(changed)) != set(owners):
            raise ValueError("did not change both owners alone")
        seen = changed[list(HOMES)]
        if np.any((onset >= 0) & ~seen):
            raise ValueError("nonpersistent commitment change")
        onset[(onset < 0) & seen] = lag
    return onset


def run(key):
    info, tape, signs, *_ = packet(key)
    digest = json.loads((HERE / "manifest.json").read_bytes())[key]["receipts"][0]["active_sha256"]
    chain = journal_range.active_chain(info, tape, signs, digest)
    if len(signs) < LABELS[-1]:
        raise ValueError("missing end of panel")
    _, tables = order(key)
    lags = {name: d[np.ix_(HOMES, HOMES)] for name, d in tables.items()}
    parent = lags["parents"]
    if any(comparisons(parent).values()):
        raise ValueError("different order")
    slots = chart(info)[2]
    # The four earlier labels each launch a different test, ending by label 37.
    # No assumed elapsed time enters these comparisons.
    tests = changes = unchanged = 0
    for i, home in enumerate(HOMES):
        for seam in slots[home]:
            for label in LABELS[:-1]:
                lag = change(*chain, slots, tape["close"], home, label, seam)
                if label in (1, 13, 25):
                    neighbors = lag[[(i-1) % 4, (i+1) % 4]]
                    if np.any((neighbors < 0) | (neighbors > 12)):
                        raise ValueError("missing changed side")
                    changes += 2
                if label in (1, 19):
                    opposite = lag[(i+2) % 4]
                    if 0 <= opposite <= 18:
                        raise ValueError("unexpected changed diagonal")
                    unchanged += 1
                tests += 1
    fitted = sphere_lags()
    shifted = fitted[[0, 2, 1, 3]][:, [0, 2, 1, 3]]
    return dict(labels=len(signs), launches=tests, changed=changes, unchanged=unchanged,
                requirements={k: comparisons(v) for k, v in lags.items()},
                parent_lags=parent.tolist(),
                sphere=compare_all(parent, fitted, len(signs)),
                swapped=compare_all(parent, shifted, len(signs)))


if __name__ == "__main__":
    rows = {key: run(key) for key in KEYS}
    print(json.dumps(rows, indent=2))
