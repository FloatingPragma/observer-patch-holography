"""An invariant conditional reference with no change of the reported signs."""
from functools import cache
from hashlib import sha256
import json
from math import log, sqrt
from multiprocessing import Pool
from pathlib import Path
import sys

from . import loops, measure, nearest, rate, relay
from ...janus import network

D = 1/rate.ROOT
FRACTIONS = {"parallel": 5*(1+D)/12, "near": 1/3, "opposite": 5*(1-D)/12,
             "far": 5/72, "control": 1/3}


def sign(x):
    return int(x > 1e-10)-int(x < -1e-10)


def value(a, b):
    return (a+b*rate.ROOT)/20


def rotated(p, x, q):
    # Q dot F applied to x transverse to P, in (1, sqrt(5))/20,
    # and sign of Q dot F applied to x cross P.
    _, a, b, small, large = rate.components(p, x, q)
    y = small*rate.VOLUMES[1]+large*rate.VOLUMES[2]
    chirality = rate.C*y-rate.S*(a+b*rate.ROOT)/5
    return (a+5*b+10*small, a+b-2*small+4*large, sign(chirality))


@cache
def predictors(p, u, r, q):
    a, b, hand = rotated(p, u, q)
    s = network.side(p, q)
    x, y = (0, 4*s) if rate.same(p, q) else (4*s, 0)
    # Twice the control shift is stored. The other groups predict zero.
    signed = [(t, t*x, t*y, t*a, t*b) for t in (s, sign(value(a, b)), hand)]
    _, c, e, _, _ = rate.components(p, r, q)
    i, j, _ = rotated(p, r, q)
    i, j = i-4*c, j-4*e
    z = sign(value(i, j))
    m, n = (20*z*network.side(q, r), 0) if rate.same(q, r) else (0, 4*z*network.side(q, r))
    return (*signed, (z, m, n, z*i, z*j))


def witness(book, h):
    p, r = (loops.signed(page) for page in book[h][:2])
    return 0 if rate.same(p, r) else network.side(p, r)


def accept(p, u, r, marks):
    on_ring = not rate.same(p, r) and network.side(p, r) > 0
    if rate.same(p, u):
        yield ("parallel" if p == u else "opposite"), on_ring
    elif network.side(p, u) > 0:
        yield "near", on_ring and u != r
    else:
        want = -network.side(u, r)
        keep = not rate.same(u, r) and marks == (want, want)
        yield "far", keep and (rate.same(p, r) or on_ring)
        yield "control", on_ring


def panel(level, groups):
    local = [j for j, g in enumerate(groups) if g == "local"]
    paths = relay.records()[2*level]["chosen"]
    return [(i, j, a, b) for (i, _, j), a, b in zip(paths, local[::2], local[1::2])]


def read(book, path, bins):
    i, j, a, b = path
    v = loops.signed(book[i][0])
    first, middle, last = book[j]
    q = last[0]
    h = loops.signed(first)
    p = network.pole(h, network.side(h, v))
    u = network.pole(v, network.side(v, q))
    r = loops.signed(middle)
    marks = witness(book, a), witness(book, b)
    choices = tuple(accept(p, u, r, marks))
    tests = predictors(p, u, r, q)
    for group, keep in choices:
        counts, *scores = bins[group]
        counts[int(keep)] += 1
        if keep:
            for dest, test in zip(scores, tests, strict=True):
                dest[0] += test[0]*last[1]
                for k in range(1, 5):
                    dest[k] += test[k]


def trial(root, pool, level, *, count=None):
    if count is None:
        count = (4096, 8192)[level]
    first = 53000000+level*100000
    _, groups, checks = rate.contacts(level, first)
    paths = panel(level, groups)
    bins = {g: [[0, 0]]+[[0]*5 for _ in range(4)] for g in FRACTIONS}
    digest = sha256()
    work = measure.verified(root, pool, level, first, count, nearest.install, nearest.independent)
    for seed, (line, book) in zip(range(first, first+count), work, strict=True):
        index, signature, _ = json.loads(line)
        if index != seed or len(book) != len(groups):
            raise ValueError("Unexpected opening")
        if seed-first < len(checks) and checks[seed-first] != signature:
            raise ValueError("Different calibration")
        digest.update(line+b"\n")
        for path in paths:
            read(book, path, bins)
    return dict(level=level, first=first, count=count, digest=digest.hexdigest(),
                paths=paths, bins=bins)


def estimates(row):
    for group, (counts, *scores) in row["bins"].items():
        n = counts[1]
        yield group, 0, n/sum(counts), sqrt(log(2000)/(2*sum(counts))), FRACTIONS[group]
        for k, (total, x, y, a, b) in enumerate(scores, 1):
            target = value(a, b)/n
            if k < 4:
                target = target/2 if group == "control" else 0
            yield group, k, (total-value(x, y))/n, sqrt(2*log(2000)/n), target


def records():
    path = Path(__file__).with_name("ring.jsonl")
    return [json.loads(row) for row in path.read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with Pool(6) as pool:
            for level in (0, 1):
                print(json.dumps(trial(sys.argv[1], pool, level), separators=(",", ":")), flush=True)
    else:
        for record in records():
            print(record["first"], record["digest"])
            for name, k, mean, half, target in estimates(record):
                print(name, k, f"{mean:.5f} +/- {half:.5f} vs {target:.5f}")
