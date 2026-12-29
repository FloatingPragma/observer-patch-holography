"""Janus Normals. Only the probe menu and the answer to an orthogonal probe change."""

from itertools import combinations
from math import isqrt, sqrt
from random import Random

import numpy as np

from ..janus import law, network
from ..janus.split_reader.turn import dot

PORTS = range(12)
AXES = [i for i in PORTS if i < network.opp[i]]
PAIRS = list(combinations(AXES, 2))
S = 2/sqrt(5)
A = sqrt((5-sqrt(5))/10)
K = S*A


def atlas():
    # Realize the Gram table. Fix just the orientation of the three named anchors.
    gram = np.array([[dot(i, j) for j in PORTS] for i in PORTS])
    eigen, basis = np.linalg.eigh(gram)
    vectors = basis[:, -3:] * np.sqrt(eigen[-3:])
    if np.linalg.det(vectors[[0, 1, 4]]) < 0:
        vectors[:, 0] *= -1
    normals = np.array([np.cross(vectors[i], vectors[j])/S for i, j in PAIRS])
    projection = vectors@normals.T
    small = [np.flatnonzero(abs(abs(row)-A) < 1e-8).tolist() for row in projection]
    large = [np.flatnonzero(abs(row) > .8).tolist() for row in projection]
    assert all(len(line) == 5 for line in small+large)
    signs = np.where(abs(projection) < 1e-8, 0, np.sign(projection)).astype(int)
    turns = np.cross(vectors[:, None, :], vectors[None, :, :])@normals.T
    chirality = np.where(abs(turns) < 1e-8, 0, np.sign(turns)).astype(int)
    return vectors, normals, signs.tolist(), chirality.tolist(), small, large


V, U, SIGN, TURN, SMALL, LARGE = atlas()


def draw(rng, q):
    # Compare successive binary intervals to (3-sqrt(5))/2.
    top, size = 0, 1
    while True:
        top = (top << 64) + rng.getrandbits(64)
        size <<= 64
        floor_cut = (3*size-isqrt(5*size*size)-1)//2
        if top != floor_cut:
            break
    group = SMALL if top < floor_cut else LARGE
    return group[q][rng.randrange(5)], rng.getrandbits(2)


def reports(p, q, pole, hand, previous, paired=False):
    i, bits = pole
    orientation = 1 if bits & 1 else -1
    x = SIGN[p][i]
    if previous is not None:
        if paired and not SIGN[previous][i]:
            x = hand*TURN[p][previous][i] if x else 0
        elif not x:
            x = hand*TURN[p][previous][i]
    if not x:
        x = 1 if bits & 2 else -1
    y = SIGN[q][i]
    assert y
    return orientation*x, orientation*y


def preparation(n, seed):
    start = []
    for h, (opening, slots) in enumerate(network.tape(n, seed)):
        offers = tuple((q, draw(Random(f"normal/{seed}/{h}/{k}"), q))
                       for k, (q, _, _) in enumerate(slots))
        start.append((opening, offers))
    return start


def settle(level, seed, hand, order=0, paired=False):
    if not __debug__ or level not in (0, 1) or hand not in (-1, 0, 1):
        raise ValueError("Check level, hand and enabled assertions")
    n = 20*4**level
    start = preparation(n, seed)
    history = [[] for _ in range(n)]

    def service(level, h, j, p, q, pole):
        prior = history[h]
        previous = prior[-2] if len(prior) >= 2 else None
        send = network.transmit
        request, _ = send(level, j, h, (q, 1))
        x, y = reports(p, request, pole, hand, previous, paired)
        first, a = send(level, h, j, (request, x))
        second, b = send(level, h, j, (request, y))
        back, w = send(level, j, h, (q, law.compare(a, b)))
        assert first == second == back == request == q and (a, b) == (x, y)
        signed = network.pole(q, w)
        assert SIGN[signed][pole[0]]*(1 if pole[1] & 1 else -1) == a
        if not prior or prior[-1] != signed:
            prior.append(signed)
        return law.Page(a, q, b, w)

    return network.run(level, start, order, service=service, relay=law.relay)
