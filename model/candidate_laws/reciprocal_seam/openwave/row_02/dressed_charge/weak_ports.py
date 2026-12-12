"""An all-wait test of which measured angular inputs can leave through fixed ports."""

import argparse
from functools import cache
import json
from math import log, sqrt

import numpy as np
import sympy as sp

from . import weak_transfer as p

t, w = p.t, p.t.m.w
SEED = 79044661258068
# Source row, address, enrolled ports on the three faces, third port outside.
ENDS = ((48693952, t.R, (0, 8), 2), (48693597, p.T, (2, 8), 0))
TURN = (4, 11, 8, 7, 1, 5, 6, 2, 10, 0, 3, 9)
PEERS = {(t.R, 0): (t.Z, 3), (t.R, 8): (1553752998, 10), (t.R, 2): (1553752997, 1),
         (p.T, 2): (1553752968, 1), (p.T, 8): (1553752688, 10), (p.T, 0): (1553752647, 3)}


def verify(fetch):
    get = t.m.passage.verified_owners(fetch)
    sites, edges = p.g.graph()[:2]
    checked = []
    for row, address, inside, outside in ENDS:
        a, peers, ports, reverse, word, _ = get(row)
        if a != address or set(ports) != {*inside, outside}:
            raise ValueError("Check endpoint")
        for i, peer in enumerate(peers):
            j = reverse[i]
            b, others, remote, back, flags, _ = get(peer)
            if (others[j], back[j]) != (row, i) or not (word[7] >> i & flags[7] >> j & 1):
                raise ValueError("Missing reciprocal contact")
            link = tuple(sorted((a, b)))
            if ports[i] in inside:
                if link not in edges:
                    raise ValueError("Wrong boundary")
            elif b in sites:
                raise ValueError("Unexpected internal contact")
            if (b, remote[j]) != PEERS[a, ports[i]]:
                raise ValueError("Unexpected peer or receiving slot")
            checked.append((a, ports[i], b, remote[j]))
    return checked


@cache
def group():
    proper = w.ob.marker.geometry()[1][::2]
    opposite = w.ob.chamber()[2]
    return np.vstack((proper, opposite[proper]))


def fix(ports):
    return [m for m in group() if all(m[i] == i for i in ports)]


def move(word, m):
    i, j, k = word
    return (int(m[i]), *sorted((int(m[j]), int(m[k]))))


@cache
def numerator():
    # The projector is (A+B/sqrt(10))/3960 on the 660 words.
    h, c, z = w.chamber()
    return z@c@z.T, z@(10*c-h@c)@z.T


def fraction(word, ports):
    """Exact probability of the invariant component at the indicated contacts."""
    a, b = numerator()
    i = w.WORDS.index(word)
    j = [w.WORDS.index(move(word, m)) for m in fix(ports)]
    r = sp.sqrt(10)
    return sp.radsimp((int(sum(a[i, j]))*r+int(sum(b[i, j]))) /
                      (len(j)*(int(a[i, i])*r+int(b[i, i]))))


def ceiling(word):
    return sp.expand(fraction(word, ENDS[0][2])*fraction(word, ENDS[1][2]))


def search():
    words = sorted({move(p.g.TRIPLE, rot) for rot in group()[:60]})
    scores = {word: ceiling(word) for word in words}
    best = scores[move(p.g.TRIPLE, TURN)]
    if not any(tuple(rot) == TURN for rot in group()[:60]):
        raise ArithmeticError("Improper reorientation")
    for x in scores.values():
        if sp.signsimp(best-x).is_nonnegative is not True:
            raise ArithmeticError("Unresolved comparison")
    return [word for word in words if scores[word] == best], len(words)


def run():
    rng = np.random.default_rng(SEED)
    eta = p.route(p.PATHS[0])["overlap"]
    rate, blocks = p.source(True)

    def read(probability, peer, flag=1.):
        n = int(rng.binomial(p.STARTS, rate*flag*(eta**2 if peer else 1.), blocks).sum())
        y = int(rng.binomial(n, float(probability)))
        d = sqrt(log(8192/.01)/(2*n))+1e-9
        return dict(counts=[blocks*p.STARTS-n, n-y, y],
                    interval=[max(0., y/n-d), min(1., y/n+d)])

    rows = []
    neg = np.array(w.WORDS)[:, 1:]
    basis = t.delivery.f.star.basis()
    for word in (p.g.TRIPLE, move(p.g.TRIPLE, TURN)):
        vec = basis@basis[w.WORDS.index(word)]
        vec /= np.linalg.norm(vec)
        results = []
        for j, (_, owner, ports, extra) in enumerate(ENDS):
            a = fraction(word, ports)
            # A separate charge test presents the actual fixed port to a
            # neighbour vacancy. No angular flag is applied after the swap.
            # X holds two uppers, 1553752968 has six colours. A failed
            # vacancy flag at the receiving neighbour rejects this copy.
            vacancies = {(t.R, 8): 10/12, (p.T, 2): 6/12}
            currents = {i: read(sum(abs(vec[(neg == i).any(axis=1)])**2), j,
                                vacancies.get((owner, i), 1.)) for i in ports}
            results.append(dict(owner=owner, aligned=read(a, j), currents=currents,
                                one=read(fraction(word, ports[:1]), j),
                                three=read(fraction(word, (*ports, extra)), j)))
        rows.append(dict(word=word, exact=str(ceiling(word)), readings=results,
                         upper=results[0]["aligned"]["interval"][1]*
                         results[1]["aligned"]["interval"][1]))
    best, tried = search()
    return dict(seed=SEED, best=best, settings=tried, tests=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-public", action="store_true")
    args = parser.parse_args()
    if args.verify_public:
        print(verify(t.m.gp.fetch_public))
    print(json.dumps(run(), allow_nan=False, indent=2))
