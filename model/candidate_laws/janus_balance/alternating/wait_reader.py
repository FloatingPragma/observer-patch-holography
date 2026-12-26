"""Two terminal signed ports suffice for a bounded count distribution."""

from functools import cache
from math import comb, log, sqrt

import numpy as np

from ...janus import network
from .. import return_rule
from ..exact import Q
from . import wait_replay, waiting


def real(v):
    return float(v.a)+sqrt(5)*float(v.b)


@cache
def columns(depth):
    """Include every terminal signed port. Never look up a launch in the log."""
    if depth not in (4, 8):
        raise ValueError("Unregistered horizon")
    hands = []
    for h in range(2):
        means = [[real(return_rule.inner(wait_replay.response(h, n), return_rule.port(q)))
                  for q in network.ports] for n in range(depth+1)]
        hands.append((1+np.array(means))/12)
    model = np.einsum("ni,nj->nij", *hands).reshape(depth+1, 144)
    decoder = np.linalg.solve(model @ model.T, model)
    return model, decoder


def estimate(terminals, depth):
    """Input is a single 12 by 12 histogram with no activation information."""
    _, decoder = columns(depth)
    return decoder @ terminals.ravel()/terminals.sum()


def radius(span, samples):
    if samples <= 0:
        raise ValueError("No observations")
    return span*sqrt(log(1440)/(2*samples))


def report(row):
    counts = np.asarray(row["counts"])
    depth = len(counts)-1
    terminals = counts.sum(axis=0)
    samples = terminals.sum()
    inferred = estimate(terminals, depth)
    model, decoder = columns(depth)
    rate = real(waiting.RATE)
    forecast = np.array([comb(depth, n)*rate**n*(1-rate)**(depth-n)
                         for n in range(depth+1)])
    joint = (forecast @ model).reshape(12, 12)
    independent = np.outer(joint.sum(axis=1), joint.sum(axis=0))
    score = np.sign(joint-independent)
    if np.min(abs(joint-independent)) < 1e-12:
        raise ArithmeticError("Unresolved likelihood order")
    revealed = counts.sum(axis=(1, 2))/samples
    return dict(
        samples=samples, forecast=forecast, inferred=inferred, revealed=revealed,
        radius=radius(np.ptp(decoder, axis=1), samples),
        rate=(revealed @ np.arange(depth+1)/depth, rate, radius(1, samples*depth)),
        control=((terminals*score).sum()/samples, (joint*score).sum(),
                 (independent*score).sum(), radius(2, samples)),
    )


def port_bands(row):
    counts = np.asarray(row["counts"])
    for hand in range(2):
        for n in (2, 4):
            positive, negative = counts[n].sum(axis=1-hand)[[1, network.opp[1]]]
            total = positive+negative
            r = radius(2, total)
            yield (total, (positive-negative)/total, real(wait_replay.response(hand, n)[1]), r)


def relation(joint):
    """First exact dependence, normalized on its last member."""
    basis = {}
    for n in range(16):
        # Three independent ports per hand and a constant span all single scores.
        a, b = ([Q(1), *wait_replay.response(h, n)[:3]] for h in range(2))
        row = [x*y for x in a for y in b] if joint else a+b[1:]
        weights = [Q(int(i == n)) for i in range(16)]
        for k in range(len(row)):
            x = row[k]
            if x == 0:
                continue
            if k not in basis:
                basis[k] = [v/x for v in row], [v/x for v in weights]
                break
            u, w = basis[k]
            row = [s-x*t for s, t in zip(row, u, strict=True)]
            weights = [s-x*t for s, t in zip(weights, w, strict=True)]
        else:
            return weights[:n+1]
    raise ArithmeticError("Rank bound failed")
