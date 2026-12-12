"""Interacting stationary references and single-switch lines on the nine-site tree.

Sites and branch indices start at zero. Energy uses the simultaneous neutral hand.
"""

import argparse
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from itertools import combinations

import numpy as np

from ....electric import CHARGE_THIRDS, swap_term
from . import alternating_source as source


PORTS = (0, 2, 4, 6, 8)
SETTINGS = tuple(s for k in range(6) for s in combinations(PORTS, k))
B, R = 2**28, 10**7
TARGET = F(1, 24)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def toggle(setting, port):
    return tuple(sorted(set(setting) ^ {port}))


@cache
def preparation(setting):
    path, branches = source.terminated()
    source.verify(path, branches)
    edges = source.links(path, branches)
    labels = source.preparation(path, branches)
    labels[path[0]], labels[path[1]] = source.U, source.L
    f = source.field(edges, labels)
    for i in setting:
        a, b = path[i], branches[i][0]
        t = swap_term(labels[a], labels[b], f[a, b])
        require((t.left, t.right) == (source.L, source.U), "unavailable lower")
        labels[a], labels[b], f[a, b] = t.left, t.right, t.flux
        require(f == source.field(edges, labels), "cut changed")
    charges = [sum(CHARGE_THIRDS[labels[x]] for x in branch) for branch in branches]
    return np.cumsum(charges)[:-1], sum(f[e]**2 for e in edges[8:])


def generator(setting, gain):
    """Integer 36 H, retaining every branch contribution."""
    require(setting in SETTINGS and gain in (1, .5), "unregistered comparison")
    base, side = preparation(setting)
    words = [sum(1 << x for x in w) for w in combinations(range(9), 1+len(setting))]
    idx = {w: i for i, w in enumerate(words)}
    h = np.zeros((len(words),)*2, dtype=np.int64)
    for i, w in enumerate(words):
        h[i, i] = side
        for j in range(8):
            field = base[j]-3*(w % (2 << j)).bit_count()
            h[i, i] += field**2
            if ((w >> j) & 3) in (1, 2):
                h[i, i] += int(18*gain)
                h[i, idx[w ^ (3 << j)]] = -int(18*gain)
    return words, h


@dataclass(frozen=True)
class Lines:
    scaled: tuple
    ground: F
    vector: dict


def certify(h, values, basis):
    """Enclose every line to 1e-5, then the stationary vector and its energy."""
    y = np.rint(B*basis).astype(np.int64)
    e = np.rint(R*values).astype(np.int64)
    require(len(e) <= 126 and np.array_equal(h, h.T) and max(abs(h).sum(axis=1)) <= 16*36
            and abs(y).max() <= B and min(e) >= 0 and max(e) <= 16*R, "integer scale")
    gram = y.T @ y - B**2*np.eye(len(e), dtype=np.int64)
    residual = (h @ y)*R - y*(36*e)

    def norm(a):
        return max(int(abs(a).sum(axis=i, dtype=object).max()) for i in (0, 1))

    require(4_000_000*norm(gram) <= B**2 and 10**6*norm(residual) <= 36*B*R, "line residual")
    require(np.all(e[1:] >= e[0]+410000), "unresolved ground gap")
    # Use arbitrary precision for the tighter vector residual.
    x = [round(abs(a)*2**50) for a in basis[:, 0]]
    center = round(values[0]*10**12)
    z = h @ np.array(x, dtype=object)
    require(min(x) > 0 and sum(a*a for a in x) > 2**98
            and abs(10**5*int(e[0])-center) < 10**6
            and max(abs(10**12*b-36*center*a) for a, b in zip(x, z, strict=True)) <= 36*2**50,
            "stationary vector")
    return tuple(map(int, e)), F(center, 10**12), x


@cache
def lines(setting, gain):
    words, h = generator(setting, gain)
    e, energy, x = certify(h, *np.linalg.eigh(h/36))
    start = sum(1 << i for i in (1, *setting))
    vector = dict(zip(words, x, strict=True))
    require(F(vector[start]**2, sum(a*a for a in x)) > F(18, 10000), "small start")
    return Lines(e, energy, vector)


def insertion(setting, port, gain, reader):
    """Raw success probability and conditional fraction in the new lowest line."""
    require(port not in setting and reader in ("local", "orbital", "parity"), "addition reader")
    g = lines(setting, gain).vector
    h = lines(toggle(setting, port), gain).vector
    routes = (port,) if reader == "local" else PORTS
    image = dict.fromkeys(h, 0)
    for j in routes:
        for w, a in g.items():
            if w & (1 << j):
                continue
            phase = j//2 if reader != "local" else 0
            if reader == "parity":
                phase += (w % (1 << j)).bit_count()
            image[w | (1 << j)] += (-1)**phase*a
    norm = sum(a*a for a in image.values())
    p = F(norm, len(routes)**2*sum(a*a for a in g.values()))
    q = F(sum(a*h[w] for w, a in image.items())**2, norm*sum(a*a for a in h.values()))
    require(p > F(1, 20), "small insertion probability")
    return p, q


def scan(gain):
    """All directed single switches, including possible dark lines."""
    low = [min((lines(s, gain).ground, s) for s in SETTINGS if len(s) == k) for k in range(6)]
    nearest = []
    for s in SETTINGS:
        base = lines(s, gain).ground
        for i in PORTS:
            t = toggle(s, i)
            delta = [F(e, R)-base for e in lines(t, gain).scaled]
            require(min(abs(abs(d)-TARGET) for d in delta) > F(55, 100_000),
                    "unresolved signed candidate")
            nearest.append(min((abs(d-TARGET), s, t, j) for j, d in enumerate(delta)))
    require(min(low)[1] == (0, 8), "changed reference")
    return low, min(nearest)


def pass_bound():
    """Uniform duration register at 1/24, with all rejected switches retained."""
    x = F(53, 100_000)/6
    floor = x-x**3/6
    return 1/(2**21*floor)**2


def report():
    print("Maximum pass probability at 1/24, exact reference", float(pass_bound()))
    for gain in (1, .5):
        low, closest = scan(gain)
        e = [entry[0] for entry in low]
        print("Gain", gain, "minima", [(s, float(v)) for v, s in low])
        print("Second differences", [float(x) for x in np.diff(e, 2)])
        print("Closest distance, start, end, line", float(closest[0]), *closest[1:])
        for s, i in (((0, 8), 4), ((0, 4, 8), 2)):
            print("Addition", s, i, float(lines(toggle(s, i), gain).ground-lines(s, gain).ground))
            for reader in ("local", "orbital", "parity"):
                print(reader, *map(float, insertion(s, i, gain, reader)))


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    report()
