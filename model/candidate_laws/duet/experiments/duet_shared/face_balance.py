"""Certify cancellation of the one-home rates for recorded launch weights."""

from fractions import Fraction as F
import json
from math import factorial
from pathlib import Path
import argparse

import numpy as np

from . import candidate, face_trial as trial, outside


def response(name, cap_fraction):
    """Bound the error of the numerical signed occupation by its exact residual."""
    p = F(cap_fraction)
    assert 0 < p < 1
    edges = outside.links()
    graph = outside.contacts()
    locations = {pair: i for i, pair in enumerate(outside.PAIRS)}
    weights = {"caps": p / 10, "ring": (1 - p) / 10, "spokes": F(-1, 10)}
    b = [weights[trial.group(e)] if e in edges else F(0) for e in outside.PAIRS]
    assert sum(b) == 0
    shared = name == candidate.NAME
    signed = np.array([float(b[locations[e]]) for e in edges]) @ outside.forward(shared)
    v = list(map(F, signed.tolist()))
    # Adjacent placements have four distinct moves and two chances of
    # reunion. For nonadjacent pairs there are six distinct moves.
    neighbours = []
    for pair in outside.PAIRS:
        neighbours.append(
            [
                locations[tuple(sorted((b, c)))]
                for a, b in (pair, pair[::-1])
                for c in graph[a]
                if b != c
            ]
        )
    assert sum(len(row) == 4 for row in neighbours) == 30
    rates = (
        (F(1),)
        if shared
        else tuple(
            sum(F(-1, 32) ** k / factorial(k) for k in range(t + 1)) for t in (13, 14)
        )
    )

    def residual(r):
        total = F()
        for i, row in enumerate(neighbours):
            degree = len(row)
            error = (
                (degree + (6 - degree) * r) * v[i]
                - sum(v[j] for j in row)
                - 6 * r * b[i] / 19
            )
            total += abs(error)
        return total

    # The l1 norm of the residual is convex in r. The inverse norm is
    # at most six throughout the enclosure (see FACE.md).
    err = 6 * max(map(residual, rates))
    assert err < F(1, 10**11)

    def mass(predicate):
        return sum(
            w for pair, w in zip(outside.PAIRS, v, strict=True) if predicate(pair)
        )

    marg = max(abs(mass(lambda pair: h in pair)) for h in range(20)) + err
    front = mass(lambda e: trial.FRONT.issuperset(e) and e in edges)
    back = mass(lambda e: trial.BACK.issuperset(e) and e in edges)
    ring = mass(lambda e: trial.RING.issuperset(e) and e in edges)
    d = mass(lambda e: trial.FRONT.issuperset(e) and e not in edges)
    miss = max(
        abs(front - F(2647, 4118) * ring),
        abs(back - F(2647, 4118) * ring),
        abs(d - F(724, 2059) * ring),
    )
    assert marg < F(1, 10**10) and F(19, 3) * (miss + 2 * err) < F(1, 10**10)
    return dict(
        bound=float(err),
        marginal_bound=float(marg),
        front=float(19 * front / 3),
        ring=float(19 * ring / 3),
        diagonal=float(d),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    caps = json.loads(parser.parse_args().inputs.read_bytes())["caps"]
    print(json.dumps({name: response(name, p) for name, p in caps.items()}))
