"""Postsource unguided seam exposures on the four-port entropy construction."""

from functools import cache
from itertools import combinations, product
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import run as source  # noqa: E402

law = source.law
NODES = source.PORTS
EDGES = sorted(law.LABELLING)
INTERNAL = [i for i, e in enumerate(EDGES) if all(v in NODES for v in e)]
FACES = [
    f for f in combinations(range(12), 3) if all(e in EDGES for e in combinations(f, 2))
]
KERNEL = source.paths(False)
LABELS = source.COORDS
FRAMES = []
for word in range(16):
    frames = {n: np.eye(3) for n in NODES}
    for j, edge in enumerate(source.EDGES):
        if word & (1 << j):
            for n in edge:
                frames[n] = source.TURNS[0][j] @ frames[n]
    FRAMES.append(frames)


def source_to_score(likelihood):
    normal = likelihood.sum(axis=1)
    posterior = likelihood / normal[:, None]
    logs = -np.log(posterior, where=posterior > 0, out=np.zeros_like(posterior))
    return (likelihood * logs).sum(axis=0)


def scores():
    lik = KERNEL.reshape(16, 27, 3).mean(axis=-1)
    return source_to_score(lik), source_to_score(lik.reshape(4, 4, 27).sum(axis=0))


def basis():
    result = []
    for a, b, c in product(range(3), range(2), range(2)):
        q = np.zeros((3, 3, 3))
        for j, k, s in ((b, c, 1), (2, 2, 1), (b, 2, -1), (2, c, -1)):
            q[a, j, k] = s
        result.append(q.ravel())
    return np.array(result).T


def designated():
    return (source.prior(1 / 32) - source.prior(0.0)).reshape(27, 3).sum(axis=1) * 32


def single(before=False):
    result = np.full((30, 27), 1 / 3)
    for k in INTERNAL:
        u, v = EDGES[k]
        total = np.zeros(81)
        for w, frame in enumerate(FRAMES):
            f = FRAMES[0] if before else frame
            gram = (f[u].T @ f[v])[LABELS[:, NODES.index(u)], LABELS[:, NODES.index(v)]]
            total += KERNEL[w] * (1 - gram**2) / 2
        result[k] = total.reshape(27, 3).mean(axis=1)
    return result


@cache
def double(first, second):
    """Joint double activation for distinct incident contacts inside the original stock."""
    u, v = first
    a, b = second
    turn = law.seam_kraus(first, 2**0.5)[0][:3, :3].real
    total = np.zeros(81)
    for w, frame in enumerate(FRAMES):
        gram = (frame[u].T @ frame[v])[
            LABELS[:, NODES.index(u)], LABELS[:, NODES.index(v)]
        ]
        firstp = (1 - gram**2) / 2
        left = turn @ frame[a] if a in first else frame[a]
        right = turn @ frame[b] if b in first else frame[b]
        overlap = (left.T @ right)[LABELS[:, NODES.index(a)], LABELS[:, NODES.index(b)]]
        total += KERNEL[w] * firstp * (1 - overlap**2) / 2
    return total.reshape(27, 3).mean(axis=1)
