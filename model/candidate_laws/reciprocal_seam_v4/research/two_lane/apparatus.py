"""Reversible exchange between uniform ports, with all spectators retained."""

from math import sqrt

import numpy as np
from scipy.linalg import block_diag, expm

from . import counts, guide

CASES = ("add", "remove", "pair")


def start(filled, case):
    if case not in CASES:
        raise ValueError("Unknown preparation")
    return block_diag(filled, float(case == "add")*np.outer(guide.DONOR, guide.DONOR))


def indices(case):
    return guide.route(int(case == "remove"), pair=case == "pair")


def launch(filled, case, count):
    """One contact count gives interference paths, two give a full delivery."""
    return guide.apply(start(filled, case), guide.coupler(*indices(case), count))


def charges(rho):
    return np.trace(rho[:guide.WIDTH, :guide.WIDTH]).real


def mode(rho, port):
    return float(np.vdot(port, rho @ port).real)


def admission(filled, case):
    """Both required initial bits, including the exclusion term for a pair."""
    a, b = indices(case)
    q = guide.collect()[[a, b]]
    x = q @ start(filled, case) @ q.T
    both = np.linalg.det(x).real
    return float(x[int(case != "remove"), int(case != "remove")].real-both)


def signs(rho, matchings, rng):
    """One random pair per matching on independent copies."""
    hits = []
    for m in matchings:
        r = guide.odd(len(rho), m)
        hits.append(counts.draw(rng, np.trace(r @ rho @ r.T).real/len(m)))
    return hits


def work(filled, case, rng, *, depth=0):
    before, after = start(filled, case), launch(filled, case, 2)
    w = guide.WIDTH
    result = []
    for rho in (before, after):
        result.append(dict(guide=signs(rho[:w, :w], guide.edges(), rng),
                           store=signs(rho[w:, w:], guide.station(), rng),
                           tail=counts.draw(rng, charges(rho)/w)))
    return dict(hits=counts.draw(rng, admission(filled, case)), depth=depth, stops=result)


def interference(rho, i, j, rng):
    """Two signed differences on four independent copies, including rejected inputs."""
    a, b = np.eye(len(rho))[[i, j]]
    return [[counts.draw(rng, mode(rho, (a+s*f*b)/sqrt(2))) for s in (1, -1)]
            for f in (-1j, 1)]


def charged(filled, case, k, t, rng, *, depth=0, unwind=False):
    """Read the collected ports after a phase impulse and its inverse."""
    if case == "pair" and k:
        raise ValueError("Use the paired clock at rest")
    h = guide.graph(unwind=unwind, depth=depth)
    v = guide.mark(k)
    op = v.conj()[:, None]*expm(-1j*t*h)*v
    u = guide.collect() @ block_diag(op, expm(-1j*t*guide.STORE))
    out = guide.apply(launch(filled, case, 1), u)
    return interference(out, *indices(case), rng)


def neutral(bank, k, t, rng):
    """One mobile neutral tag with a second unmarked guide as its delay reference."""
    x = guide.port(bank)
    h = guide.graph(q=0)
    pulse = expm(-1j*t*h)
    v = guide.mark(k)
    a = pulse @ (v*x)
    b = pulse @ x
    # The first contact gives relative amplitude i on the moving output.
    c = np.array([1j*np.vdot(v*x, a), np.vdot(x, b)])/sqrt(2)
    return interference(np.outer(c, c.conj()), 0, 1, rng)
