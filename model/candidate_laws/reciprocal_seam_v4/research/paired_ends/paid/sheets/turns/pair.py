"""Check exchange, charge and order on the same pair of accepted transfers."""

from math import asin, log, sqrt

import numpy as np

from .... import guide
from ...read import Unresolved
from .. import bench
from . import ATTEMPTS, SEED, read, source

FIELDS = (1, -1)


def splitter(matched):
    """Output labels 0,1 and 2,3. Sum all one-per-bank fermionic minors."""
    turn = np.kron(np.array([[1., 1.], [1., -1.]])/np.sqrt(2), np.eye(2))
    labels = [0, 2 if matched else 3]
    return sum(abs(np.linalg.det(turn[[i, j]][:, labels]))**2
               for i in (0, 1) for j in (2, 3))


def measure(array, side, rng, tagged=False):
    """Identical drives in the two copies commute with their final splitter."""
    admission, scores, _ = source.compare(array, side)
    delta = side*guide.CHARGE_THIRDS[5]
    rows = []
    for matched in (True, False):
        prob = .5 if tagged else splitter(matched)
        for f in FIELDS:
            # One randomly signed comparison of reversed plane orders. The
            # cut phase depends on total stock, hence commutes with the tap.
            phase = ((f+delta)**2-f**2)/guide.PHASE_DENOMINATOR
            passed = rng.binomial(ATTEMPTS, admission**2)
            split = rng.binomial(passed, prob)
            yes = rng.binomial(split, (1+np.sin(phase))/2)
            hit = rng.binomial([yes, split-yes], (1+scores[-1])/2)
            a, b = hit.tolist()
            rows.append([ATTEMPTS-passed, passed-split, yes-a, a, split-yes-b, b])
    return rows


def span(positive, total):
    if total <= 0:
        raise Unresolved("No admitted pair")
    radius = sqrt(2*log(2*65536/.01)/total)+1e-12
    value = 2*positive/total-1
    return np.array([max(-1., value-radius), min(1., value+radius)])


def infer(records, solo):
    a = np.asarray(records)
    if a.shape != (4, 6) or a.dtype.kind not in "iu" or np.any(a < 0) or np.any(a > ATTEMPTS):
        raise ValueError("Malformed paired occupation records")
    if np.any(a.sum(axis=1) != ATTEMPTS):
        raise ValueError("Inconsistent attempts")
    normalized = read.contrasts(solo)[-1]
    line = np.asarray(solo)[-1]
    target = span(line[2], ATTEMPTS-line[0])
    charges, orders, rates = [], [], []
    for rejected, same, miss1, yes1, miss2, yes2 in a.astype(np.int64):
        both = ATTEMPTS-rejected
        split = both-same
        rates.append((1+span(split, both))/2)
        sine = span(miss1+yes1, split)
        if max(abs(sine)) >= 1:
            raise Unresolved("No resolved short phase")
        charges.append(np.array([asin(x) for x in sine]))
        orders.append(span(yes1+yes2, split))
    delta = [27*(plus-minus[::-1]) for plus, minus in zip(charges[::2], charges[1::2])]
    from_half = all(x[0] <= .5 <= x[1] for x in rates[2:])
    return dict(charge=delta, split=rates, reverse=orders,
                exchange=bool(from_half and all(.99 < x[0] and x[1] == 1 for x in rates[:2])),
                same_order_signal=bool(normalized[1] < 0 and all(
                    x[1] < 0 and x[0] <= target[1] and x[1] >= target[0]
                    for x in orders)))


def replay(solo, raw=False):
    rng = np.random.default_rng(SEED+1)
    results = {}
    for bank, side in (("L", 1), ("R", -1)):
        rows = measure(bench.Array(), side, rng)
        marked = measure(bench.Array(), side, rng, tagged=True)
        counts = solo[bank]
        panel = infer(rows, counts)
        panel["marked"] = infer(marked, counts)["exchange"]
        results[bank] = dict(rows=rows, tagged=marked, report=panel) if raw else panel
    return results
