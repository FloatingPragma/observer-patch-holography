"""Two local clocks from emission of a reserve half to the first reverse payment."""

from itertools import combinations_with_replacement
import json
from math import exp
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same
from . import prepare

OUT = Path(__file__).with_suffix(".json")
D = exp(-law.BETA * (3 - law.GAMMA))
Z = exp(-law.BETA / 2)
ENDS = (5, 19)
ADDRESS = 165 / 1200
RATE = 2 / 1200


def launch(i, j):
    s = prepare.prepare(i, j, extra=5)
    assert s.reserve2[list(ENDS)].tolist() == [7, 6]
    receipt, _ = s.compare(event(s, ENDS, 0, "reserve"), Branch((0, 0)))
    assert receipt["outcome"] == "transferred"
    assert np.array_equal(
        np.flatnonzero(s.reserve2 - 6), sorted((*prepare.EDGES[j], 19))
    )
    assert abs(s.cycles.T @ s.electric).max() == 1
    return s


def space(size):
    places = list(combinations_with_replacement(range(20), size))
    h = np.array([np.bincount(t, minlength=20) for t in places])
    return h, {tuple(row): i for i, row in enumerate(h)}


def kernel(h, idx, stop):
    """R is I minus the pre-stop proposal transition. Units per offer."""
    mesh, _, _ = prepare.graph()
    n = len(h)
    R = np.zeros((n, n))
    reply = np.zeros(n)
    p = D * Z**h
    for i, j in mesh.pair.tolist():
        for a, b in ((i, j), (j, i)):
            rows = np.flatnonzero(h[:, a])
            r = RATE * p[rows, a] * p[rows, b]
            R[rows, rows] += r
            if (a, b) == ENDS[::-1]:
                reply[rows] = r
                continue
            if stop and (a in ENDS or b in ENDS):
                continue
            moved = h[rows].copy()
            moved[:, a] -= 1
            moved[:, b] += 1
            cols = [idx[tuple(y)] for y in moved]
            R[rows, cols] -= r
    return R, reply, p


def moments(h, idx, start, stop):
    R, reply, p = kernel(h, idx, stop)
    n = len(h)
    # Right-hand side of the differentiated first-step equation.
    # A move touching i contributes one ready mark on every approved branch.
    # On unchanged proposals include all ready answers, even on a joint wait.
    prob = np.linalg.solve(R, reply)
    assert prob.min() > 0 and prob.max() < 1 + 1e-10
    if not stop:
        np.testing.assert_allclose(prob, 1, rtol=0, atol=2e-11)
    initial = np.eye(n)[start]
    visits = np.linalg.solve(R.T, initial.T).T
    assert visits.min() >= -1e-11
    np.testing.assert_allclose(visits @ R, initial, atol=2e-12, rtol=0)
    clocks = []
    for site in ENDS:
        # Off-diagonal entries of R on moves that change site holdings.
        # The ordinary ready reward already counts the mark at pre-move
        # success probability. Replace with the continuation's probability.
        off = -R * (h[:, site, None] != h[:, site])
        loss = R.sum(axis=1)
        if stop:
            # Every kill touches at least one endpoint, not necessarily both.
            # Compute the endpoint's own rate of killing moves.
            loss = np.zeros(n)
            for a, b in prepare.graph()[0].pair.tolist():
                if site in (a, b):
                    loss += (
                        RATE
                        * p[:, a]
                        * p[:, b]
                        * ((h[:, a] > 0).astype(int) + (h[:, b] > 0))
                    )
        adjust = off @ prob - off.sum(axis=1) * prob + reply - loss * prob
        score = visits @ (ADDRESS * p[:, site] * prob + adjust)
        questions = visits @ (ADDRESS * prob + adjust)
        corrected = visits @ (
            (ADDRESS * p[:, site] * prob + adjust) * Z ** (-h[:, site])
        )
        if not stop:
            np.testing.assert_allclose(corrected, D * questions, rtol=1e-11, atol=1e-10)
        clocks.append([questions, score, corrected])
    return [
        dict(
            probability=float(prob[s]),
            questions=[float(c[0][k] / prob[s]) for c in clocks],
            ticks=[float(c[1][k] / prob[s]) for c in clocks],
            corrected=[float(c[2][k] / prob[s]) for c in clocks],
        )
        for k, s in enumerate(start)
    ]


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    result = {}
    starts = [launch("A", j).reserve2 - 6 for j in "AB"]
    for j, y in zip("AB", starts, strict=True):
        assert np.array_equal(y, launch("B", j).reserve2 - 6)
    h, idx = space(3)
    for stop in (True, False):
        if stop:
            restricted = h[(h[:, 5] == 0) & (h[:, 19] == 1)]
            ids = {tuple(y): i for i, y in enumerate(restricted)}
        else:
            restricted, ids = h, idx
        start = [ids[tuple(y)] for y in starts]
        data = moments(restricted, ids, start, stop)
        result["unmixed" if stop else "all"] = dict(zip("AB", data, strict=True))
    return result


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    print(result)
