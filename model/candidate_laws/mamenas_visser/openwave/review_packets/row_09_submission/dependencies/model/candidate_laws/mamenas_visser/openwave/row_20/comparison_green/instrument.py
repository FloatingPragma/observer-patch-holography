"""Local comparator return, receiver clock, and forward ensemble acquisition."""
import math
import re
from functools import cache
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path
from scipy.sparse.linalg import spsolve

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model.carrier import isomorphism
from ..experiment import clock, observe, service

SWAP = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
PROJ = [(np.eye(36) + s*SWAP)/2 for s in (1, -1)]
TAGS = [np.kron(a, b) for a in law.SECTORS for b in law.SECTORS]


@cache
def one_contact(edge, a, b, reader):
    """Complete sign-by-two-sector law; aa,bb signs are always plus on these pure stocks."""
    ray = np.kron(np.eye(6)[3*a], np.eye(6)[3*b])
    table = np.zeros((2, 4))
    for j, meter in enumerate(PROJ):
        returning = meter @ ray
        mass = np.vdot(returning, returning).real
        if reader == "retained":
            table[j] = [np.vdot(returning, e @ returning).real for e in TAGS]
        elif reader == "ordered_reset":
            # Measure the total number commuting with SWAP; prepare the lower-address
            # marker first in the output word. This preserves all SWAP sign effects.
            word = (int(edge[0] < edge[1]), int(edge[1] < edge[0])) if a != b else (a, b)
            table[j, 2*word[0]+word[1]] = mass
        elif reader == "delivered":
            ops = law.pair_kraus(service(edge, j))
            rho = law.channel(ops, np.outer(ray, ray))
            table[j] = [mass*law.probability(rho, e) for e in TAGS]
        else:
            raise ValueError(reader)
    return table


@cache
def meter(edge):
    """A material stock in the hand's ray or the opposite triplet commissions the local clock."""
    waiting, detectors = clock(edge, 0)
    idle, turn = (observe(detectors, law.channel(service(edge, i), waiting)) for i in range(2))
    # Both self SWAPs give plus; the crossed SWAP gives minus with probability 0 or 1/2.
    return np.array([idle, (idle+turn)/2])


def lean_labels(board):
    """Read both oriented Lean endpoint vectors and exhibit the native-to-Lean vertex map."""
    path = Path(__file__).resolve().parents[6] / "Lean/Screen/SeamCurrentCarrierQuotient.lean"
    source = path.read_text()
    vectors = []
    for name in ("seamLeft", "seamRight"):
        match = re.search(r"def "+name+r"\s*:[^!]*!\[([^]]+)\]", source)
        vectors.append([int(x) for x in match.group(1).split(",")])
    seams = list(zip(*vectors, strict=True))
    mapping = isomorphism(board.seams, seams)
    if mapping is None or {tuple(sorted((mapping[i], mapping[j]))) for i, j in board.seams} != set(seams):
        raise ArithmeticError("different twelve-port incidence")
    return mapping


def schedule(board):
    if board.cells == 1:
        return [[e] for e in board.seams]
    used = [set() for _ in range(board.n)]
    groups = []
    for a, b in board.seams:
        g = 0
        while g in used[a] or g in used[b]:
            g += 1
        if g == len(groups):
            groups.append([])
        groups[g].append((a, b))
        used[a].add(g)
        used[b].add(g)
    return groups


def geometry(board):
    return shortest_path(board.adjacency(), unweighted=True, indices=0).astype(int)


def occupation(board, sources, rounds, menu):
    """Each offered edge moves half of its local marker population to the other end."""
    adjacency = board.adjacency()
    chance = 0.5/len(menu)
    stay = 1 - chance*board.degree
    p = np.zeros((board.n, len(sources)))
    for i, s in enumerate(sources):
        p[s, i] = 1.
    total = np.zeros_like(p)
    for _ in range(rounds):
        total += p
        p = stay[:, None]*p + chance*(adjacency @ p)
    if np.max(abs(p.sum(axis=0)-1)) > 1e-9:
        raise ArithmeticError("tag number drift")
    return total/rounds, p


def stationary(board, source):
    """Independent held solution. This linear solve never generates detector outcomes."""
    rhs = np.full(board.n, -1/board.n)
    rhs[source] += 1
    lap = board.laplacian().tocsr()
    v = np.r_[spsolve(lap[:-1, :-1], rhs[:-1]), 0.]
    v -= v.mean()
    residual = np.linalg.norm(lap @ v - rhs)
    return v, residual


def forecast_cap(board, distance, v, residual):
    # ||v||_2^2 = sum_{x<y} |v_x-v_y|²/n <= (n-1)*diam*<v,Lv>/2.
    # Twice the source eccentricity bounds the diameter. Include rounding of
    # the sparse residual computed from at most six neighboring differences.
    eps = np.finfo(float).eps
    roundoff = 32*eps*math.sqrt(board.n)*(1+board.degree.max()*abs(v).max())
    return float(board.n*distance.max()*(residual+roundoff))


def trace_sample(board, menu, rng):
    """A short sequence of actual local sign and endpoint readbacks as a transcript."""
    marker, trace = 0, []
    for _ in range(64):
        group = menu[rng.integers(len(menu))]
        for edge in group:
            a, b = (int(k == marker) for k in edge)
            # All parked rays of the same sector coincide. The local comparison
            # (including at a gateway) is a SWAP of this common register alphabet.
            signal = one_contact((0, 1), a, b, "retained")
            j, tags = divmod(rng.choice(8, p=signal.ravel()), 4)
            if a or b:
                marker = edge[0] if tags == 2 else edge[1]
            trace.append([*edge, 1-2*j, tags//2, tags%2])
    return trace
