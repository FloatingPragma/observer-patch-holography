"""Both signals present together on D B A C H J, using the fifteen-word generator."""

from functools import cache
from itertools import pairwise, product

import numpy as np
from scipy.linalg import expm

from ..ports import channel
from ..sky import report, sky

PARK = sky.permutation([0, 1, 4, 5, 2, 3])
BASIS = tuple(product((0, 1), repeat=2))


@cache
def apparatus():
    info = channel.registration()
    assert info["manifest"] == sky.registration()["manifest"]
    assert info["rank_field"]["729-731"] == (3, 0)
    for colours in product((1, 2, 3), repeat=2):
        assert report.ready(colours) == report.ready((1, 1))

    sec = channel.law.Sector(
        list(pairwise(sky.HOMES)),
        {h: 4 * int(j in (0, 2)) for j, h in enumerate(sky.HOMES)},
        [x[1] for x in sky.registration()["edges"]],
    )
    assert len(sec.words) == 15 and np.allclose(sec.electric, 1 / 108)
    occupancy = np.array(sec.words)[:, [sec.owners.index(h) for h in sky.HOMES]] == 4
    ports = [
        np.flatnonzero(occupancy[:, i] & occupancy[:, j + 2]).item() for i, j in BASIS
    ]
    turns = [expm(-1j * sec._generator([i])) for i in range(5)]
    return ports, occupancy, turns


def pair(f):
    ports, occupancy, turns = apparatus()
    v = np.eye(15, dtype=complex)[:, ports]
    losses = [np.zeros((4, 4), complex) for _ in range(2)]
    for which, start in enumerate((2, 0)):
        for op in f.code:
            if op in "hj":
                stop = occupancy[:, start + 2 + int(op == "j")]
                losses[which] += v[stop].conj().T @ v[stop]
                v[stop] = 0
            else:
                v = turns[start + int(op)] @ v
        for k in PARK if which == 0 else PARK[::-1]:
            v = turns[k] @ v
    kept = v[ports]
    visits = 2 * (sum(op.isdigit() for op in f.code) + len(PARK))
    kept = np.exp(1j * visits / 108) * kept
    expected = np.kron(f.target, f.target)
    assert np.max(abs(kept - expected)) < 2e-12
    assert np.max(abs(kept.conj().T @ kept + sum(losses) - np.eye(4))) < 2e-12
    # Verify all success and miss effects before any source or meter choice.
    h = f.target @ f.target
    assert np.max(abs(losses[0] - np.kron(sky.EYE, sky.EYE - h))) < 2e-12
    assert np.max(abs(losses[1] - np.kron(sky.EYE - h, h))) < 2e-12
    return {"visits": visits, "paired_gain": str(f.gain**2)}


def spare():
    path = report.ready((1, 1))
    misses = []
    keep = 1.0
    for step in path:
        misses.append(keep * (1 - step[-1]))
        keep *= step[-1]
    return {"U": channel.BASE + report.U, "misses": misses, "ready": keep}
