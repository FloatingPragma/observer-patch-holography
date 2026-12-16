"""How much of a charged port preparation can the enrolled neighbours read?"""

from collections import Counter, defaultdict
from functools import lru_cache
from math import log, sqrt

import numpy as np

from .... import dynamics as law
from .... import spheres
from .. import leaves
from . import clock, field
from .guide import TRIALS
from .return_path import GRAPH, LENGTH, PATHS, table

RISK = 1e-13
RADIUS = sqrt(log(2/RISK)/(2*TRIALS))+2e-11


def mouths(level):
    leaves.guide(level)  # Verify the inputs and the reverse ranks.
    board = spheres.preparation(level)
    enabled = np.ascontiguousarray(board["primary_rows"][:, 8:14]).view("<u2") != 0
    for home, flags in enumerate(enabled):
        stations = []
        for slot in np.flatnonzero(flags):
            neighbour = int(board["neighbors"][home, slot])
            back = int(board["reverse"][home, slot])
            if board["neighbors"][neighbour, back] != home or not enabled[neighbour, back]:
                raise ArithmeticError("Unmatched appointment")
            stations.append((int(board["mouths"][home, slot]), neighbour,
                             int(board["mouths"][neighbour, back])))
        yield home, tuple(sorted(stations))


def augment(ports, pilot):
    """Minimum added scalar settings when the input is in the slow band."""
    direct = list(ports)
    if not direct:
        return 0, ()
    # Distinct projective directions among the twelve measured rays.
    rank = np.linalg.matrix_rank(pilot[direct], tol=.001)
    base = np.array([pilot[i] for i in direct])
    chosen = []
    for i in direct:
        for j in sorted(GRAPH[i]):
            extra = np.vstack([base, (pilot[i]+pilot[j])/2])
            if np.linalg.matrix_rank(extra, tol=.001) > len(chosen)+rank:
                chosen.append((i, j))
                base = extra
    if len(chosen)+rank != 3 or np.linalg.svd(base, compute_uv=False)[2] < .01:
        raise ArithmeticError("Taps do not span three directions")
    return int(rank), tuple(chosen)


def probability(path):
    """Propagate each entering port with the recorded v5 operations through the last gateway."""
    owners = list(path)+[12]  # 12 denotes the named empty neighbour's port.
    positions = [0.]*clock.N
    for i, site in enumerate(path):
        labels = [5 if j == i else 0 for j in range(len(owners))]
        edges = [(j, j+1) for j in range(len(path))]
        out = law.primary(labels, edges, [0]*len(edges))
        positions[site] = sum(p for (word, _), p in law.distribution(out).items()
                              if word[-1] == 5)
    return np.array(positions)


@lru_cache(maxsize=12)
def settings(gate):
    """Choose one shortest path per port with shared suffixes."""
    order = np.argsort(LENGTH[gate], kind="stable")
    route = {gate: (gate,)}
    decoder = np.zeros((clock.N, clock.N))
    decoder[gate, gate] = 2.
    for i in order[1:]:
        j = min(k for k in GRAPH[i] if LENGTH[gate, k] < LENGTH[gate, i])
        route[i] = (int(i),)+route[j]
        decoder[i] = decoder[j]
        factor = 2**len(route[i])
        decoder[i, i] += factor
        decoder[i, j] -= factor
    response = np.array([probability(route[i]) for i in range(clock.N)])
    if np.max(abs(decoder @ response-np.eye(clock.N))) > 1e-12:
        raise ArithmeticError("Path inversion")
    # Use another shortest path from the opposite port if no other gateway is active.
    far = int(order[-1])
    other = next(p for p in PATHS[far, gate] if p != route[far])
    return response, decoder, probability(other)


def inventory(level):
    pilot = clock.measured().modes
    ranks = Counter()
    physical = Counter()
    groups = defaultdict(list)
    for home, stations in mouths(level):
        ports = tuple(s[0] for s in stations)
        rank, _ = augment(ports, pilot)
        # Exact classification uses antipodes, not a threshold on the measured rank.
        exact = len({min(i, int(np.argmax(LENGTH[i]))) for i in ports})
        if exact != rank:
            raise ArithmeticError("Near degeneracy")
        physical[len(ports)] += 1
        ranks[rank] += 1
        if stations:
            groups[ports[0]].append((home, stations))
    return dict(ranks), dict(physical), groups


def read(level, t, work):
    ranks, counts, groups = inventory(level)
    k = table(t)
    maxima = np.zeros(3)
    total = 0
    for gate, homes in sorted(groups.items()):
        response, decoder, extra = settings(gate)
        tol = np.linalg.norm(decoder, np.inf)*RADIUS
        checks = np.array([np.eye(clock.N)[s[1][0]]/2 if len(s) > 1 else extra
                           for _, s in homes])
        rng = np.random.default_rng([2026120113, 72, level, gate, t])
        truth = k @ response.T
        measured = rng.binomial(TRIALS, truth, (len(homes), *truth.shape))/TRIALS
        control = checks @ k.T
        held = rng.binomial(TRIALS, control)/TRIALS
        total += measured.size+held.size
        recovered = measured @ decoder.T
        missed = np.max(abs(recovered-k))
        probed = np.max(abs(held-np.einsum("hij,hj->hi", recovered, checks)))
        price = recovered @ recovered.transpose(0, 2, 1)-clock.UNIFORM
        discrepancy = np.max(abs(price-work))
        if (np.max(abs(measured-truth)) > RADIUS or np.max(abs(held-control)) > RADIUS
                or missed > tol or probed > RADIUS+tol/2
                or discrepancy > 2*tol+clock.N*tol**2+2e-11):
            raise ArithmeticError("Inconsistent external readout")
        maxima = np.maximum(maxima, [missed, probed, discrepancy])
    return dict(level=level, delay=t, active=counts, rank=ranks,
                rates=total, errors=maxima.tolist())


if __name__ == "__main__":
    for delay in (24, 48):
        expected = field.bank(delay).contrast()
        for size in range(1, 5):
            print(read(size, delay, expected))
