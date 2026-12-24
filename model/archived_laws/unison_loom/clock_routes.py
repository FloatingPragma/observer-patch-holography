"""Changes that reach another observer within one set of local periods."""

from itertools import product
import json
from math import asin, sqrt

import numpy as np
from scipy.linalg import eigvalsh

from . import balance
from .latency import packet
from .remote_trips import HERE, KEYS, Visits

# Write, cycle of three homes, then (source seam, later comparison) twice.
CASES = {
    "L2-6093": (2, (150, 24, 37), ((264, 5), (255, 263))),
    "L2-7093": (2, (166, 227, 233), ((166, 299), (295, 167))),
    "L2-8093": (1, (46, 18, 34), ((423, 60), (62, 248))),
    "L2-9093": (3, (264, 109, 267), ((57, 185), (184, 414))),
}


def decode(book, opening, write, seams, winners):
    """Given the other comparator signs, predict two incoming reports."""
    choices = dict(zip([s for s, _ in seams], winners, strict=True))
    stock = list(opening)
    incoming = {}
    for h, ((i, j), e) in enumerate(zip(book.pair, book.edge, strict=True)):
        if e in (seams[0][1], seams[1][1]):
            incoming[e] = {i: stock[j], j: stock[i]}
        total = stock[i]+stock[j]
        if e in choices and total % 2 == 0:
            raise ValueError("the offered split is even")
        win = choices[e] if e in choices else book.raw[(write-1)*book.M+h][-1]
        stock[i] = (total+win)//2
        stock[j] = total-stock[i]
    return incoming


def witness(key, reverse=False):
    info, *_ = packet(key)
    book = Visits(key, reverse)
    write, homes, seams = CASES[key]
    opening = info["initial_loads"] if write == 1 else book.ends[write-2]
    if homes[0] not in info["partners"][homes[-1]]:
        raise ValueError("the closing pair has no shared appointment")
    table = {}
    for a, b in product((0, 1), repeat=2):
        data = decode(book, opening, write, seams, (a, b))
        table[f"{a}{b}"] = [data[e][d] for d, (_, e) in zip(homes[1:], seams, strict=True)]
    actual = [book.raw[(write-1)*book.M+book.edge.index(s)][-1] for s, _ in seams]
    readings = table["".join(map(str, actual))]
    checks = []
    for k, (s, e) in enumerate(seams):
        a, b = homes[k:k+2]
        start, end = book.edge.index(s), book.edge.index(e)
        source = book.pair[start]
        receiver = book.pair[end]
        if a not in source or b not in receiver or start >= end:
            raise ValueError("wrong address or order")
        # No earlier contact in this write lets the choice reach the listener.
        seen = set(source)
        for i, j in book.pair[start+1:end]:
            if i in seen or j in seen:
                seen.update((i, j))
        if b in seen:
            raise ValueError("earlier route to listener")
        before = book.raw[(write-1)*book.M+end]
        if readings[k] != before[1-receiver.index(b)]:
            raise ValueError("wrong delivered load")
        flips = actual.copy()
        flips[k] = 1-flips[k]
        other = table["".join(map(str, flips))][k]
        if other == readings[k]:
            raise ValueError("choice unobservable")
        triangles = [set(info["faces"][i]) for i in source]
        support = set.union(*triangles)
        if support.intersection(info["faces"][b]):
            raise ValueError("source meets receiver")
        extended = any(support.intersection(info["faces"][i]) for i in receiver)
        checks.append(dict(ends=list(source), contact=s, receiver=b, meeting=e,
                           observed=readings[k], reversed=other, extended_meets=extended))
    return dict(write=write, cycle=list(homes), choices=actual, outcomes=table, legs=checks)


def field_bands(info):
    """First two nonconstant bands of the recorded corner incidence."""
    C = balance.loops(info, balance.design(info)[0])
    # Orient all rings consistently before forming the Laplacian.
    gram = C.T@C
    mass = gram.diagonal()/6
    lap = 2*np.diag(gram.diagonal())-abs(gram)
    eig = eigvalsh(lap, np.diag(mass))
    if abs(eig[0]) > 1.e-8 or any(np.ptp(s) > 1.e-8 for s in (eig[1:4], eig[4:9])):
        raise ValueError("unresolved angular bands")
    return [float(sqrt(eig[1:4].mean())), float(sqrt(eig[4:9].mean()))]


def speed(bands, difference, h):
    """Two-band principal-branch distance in small edge lengths per period."""
    a, b = (2*asin(h*k/2) for k in bands)
    return 4*sqrt((b*b-a*a)/difference)


def range_test(results):
    levels = [field_bands(packet(k)[0]) for k in KEYS]
    if np.max(np.ptp(levels, axis=0)) > 1.e-8:
        raise ValueError("different meshes")
    mu = json.loads((HERE/"facets.json").read_bytes())["5"]["mu"]
    difference = mu[1]-mu[0]
    required = sqrt(3)/3
    tests = {}
    for name in ("L2", "shorter"):
        joint = results[name]["joint"]
        h = joint["step"][1]
        free = sqrt(joint["kick"][1]*results[name]["outer"]["drift"][1])
        upper = speed(levels[0], difference, free)
        tests[name] = dict(immediate=speed(levels[0], difference, h),
                           lag_allowed=upper, minimum_period_factor=required/upper)
    return dict(bands=levels[0], difference=difference, tests=tests,
                nominal=speed(levels[0], difference, 1/3), required=required,
                cycles={k: witness(k) for k in KEYS})
