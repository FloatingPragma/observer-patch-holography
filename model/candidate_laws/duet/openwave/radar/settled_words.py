"""Finite checks for consecutive local reports on the settled four-half sector."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, product
import json
from math import comb, exp, pi, sqrt

import numpy as np

from ... import candidate as law
from ..face_signal.rates import settings
from ..outside_work import check, filters

FACES = {2: (7, 11, 12, 16, 17), 6: (8, 12, 13, 17, 18), 8: (9, 13, 14, 18, 19)}


def local_rank(ports, block, sign, overlap):
    """Check the two local brackets isolated by consecutive incident edges."""
    eye = np.eye(block.stop - block.start)
    rays = []
    for p in ports:
        h = law.FRAME.conj().T @ law.ports.H[p] @ law.FRAME
        proj = sign * h[block, block]
        check(proj @ proj, proj)
        check(proj.trace(), 1)
        check(
            law.pulse(p, pi / 6)[block, block],
            eye + np.expm1(1j * sign * pi / 6) * proj,
        )
        rays.append(proj)
    assert np.linalg.eigvalsh(sum(rays)).min() > 0
    equations = []
    for p, q in combinations(rays, 2):
        check(np.trace(p @ q), overlap)
        c = p @ q - q @ p
        for a in (c, p @ c - c @ p):
            equations.append(np.kron(a, eye) - np.kron(eye, a.T))
    return int(np.linalg.matrix_rank(np.vstack(equations), tol=1e-10))


def verify():
    sim = law.ExponentialRepair(np.ones(20, int), *law.graph())
    mesh = sim.mesh
    assert np.linalg.matrix_rank(sim.divergence) == 19
    ports = [0, 1, 5]
    for h in range(mesh.n):
        assert sorted(mesh.port[np.any(mesh.pair == h, axis=1)]) == ports
    assert len({np.exp(1j * m * pi / 6) for m in range(-2, 3)}) == 5
    ranks = [
        local_rank(ports, slice(0, 3), 1, ((1 + 1 / sqrt(5)) / 2) ** 2),
        local_rank(ports, slice(3, 5), -1, (1 - 1 / sqrt(5)) / 2),
    ]
    assert ranks == [8, 3]

    ready = filters(
        sim
    )  # Gibbs identities and reverse transfers, including emptying a home
    slots = settings()
    offers = [a for a in slots if a.kind == "reserve" and 11 in sim.actors(a)]
    mark = len(offers) / len(slots)
    assert (
        mark == 1 / 100
        and len(set(offers)) == 6
        and len(set(Counter(offers).values())) == 1
    )
    face_mark = 1 / 48
    for j, homes in FACES.items():
        assert sim.face_homes[j] == homes
        assert (
            sum(a.kind == "face" and a.index == j for a in slots) / len(slots)
            == face_mark
        )
    patterns = list(product((0, 1), repeat=3))  # T or D at homes 2, 3, 4
    for pattern in patterns:
        types = [1, 1, *pattern] + [1] * 15
        assert all(types[h] == 1 for a in offers for h in sim.actors(a))
        assert all(types[h] == 1 for homes in FACES.values() for h in homes)

    placements = list(combinations_with_replacement(range(20), 4))
    n = len(placements)
    assert n == comb(23, 4) == 8855 and placements.count((11,) * 4) == 1
    counts = [comb(18 - k, 14) for k in range(5)]
    for homes in FACES.values():
        census = Counter(tuple(x.count(h) for h in homes) for x in placements)
        assert len(census) == comb(9, 5)
        assert all(c == counts[sum(y)] for y, c in census.items())
    send = float(ready[4, 1] * ready[0, 1] / (6 * n))
    check(send, exp((2 * law.GAMMA - 8) / 16) / (6 * n))
    return dict(
        patterns=len(patterns),
        placements=n,
        ports=ports,
        local_ranks=ranks,
        mark=mark,
        stock=1 / n,
        send=send,
        face_mark=face_mark,
        face_counts=counts,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
