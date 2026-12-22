"""Finite material-source and receiver record laws on the registered cell."""
from collections import deque
from functools import cache
from itertools import pairwise
from math import sqrt

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import federation
from ..row_02.acquisition import analyzers, geometry, mode_frame, projector
from ..row_29.__main__ import booking

ACTIVE = sqrt(2.)
NAMES = ("stationary", "polarized", "idle_exchange")
SHOTS = 2**34
SEEDS = (50201, 50202)
COMPARISONS = 4096
SOURCES = (*[p / 3 for p in law.SECTORS], np.eye(6) / 6)
HANDS = ("X", "Y")


@cache
def service(edge, active):
    return law.seam_kraus(edge, ACTIVE if active else 0.)


@cache
def clock(edge, sector):
    basis = mode_frame(edge, sector, ACTIVE)
    waiting = projector(sum(basis) / sqrt(2.))
    meters = np.array([analyzers(*basis, hand) for hand in HANDS])
    return waiting, meters


def observe(meters, density):
    return np.einsum("hmij,ji->hm", meters, density).real


def hand(probabilities):
    return complex(*(row[0] - row[1] for row in probabilities))


def routes():
    """All directed geodesics, uniformly weighted within each shell."""
    distances = geometry()[0]
    neighbors = [[] for _ in distances]
    for left, right in law.LABELLING:
        neighbors[left].append(right)
        neighbors[right].append(left)
    frontier = [(s,) for s in range(len(neighbors))]
    shells = []
    for hops in range(1, int(distances.max()) + 1):
        frontier = [(*path, dest) for path in frontier for dest in sorted(neighbors[path[-1]])
                    if distances[path[0], dest] == hops]
        shells.append(frontier)
    return shells


def path_read(path, source, sector, medium, *, details=False):
    """Trace the native conditional branches; the receiver sums every word."""
    edges = list(pairwise(path))
    waiting, meters = clock(edges[-1], sector)
    host = waiting if medium == "polarized" else SOURCES[sector]
    branches = [("", 1., SOURCES[source])]
    swap_banks = {}
    for step, edge in enumerate(edges):
        target = waiting if step == len(edges) - 1 else host
        children = []
        for prefix, weight, arriving in branches:
            micro, chances = booking(arriving, target)
            if details:
                swap_banks[prefix or "start"] = micro.tolist()
            for active, prob in enumerate(chances):
                if prob < 1e-15:
                    continue
                entering = arriving if medium == "idle_exchange" and not active else target
                density = law.channel(service(edge, active), entering)
                children.append((prefix + str(active), weight * prob, density))
        branches = children
    joint = {word: mass * observe(meters, density) for word, mass, density in branches}
    total = sum(joint.values())
    if not np.allclose(total.sum(axis=1), 1., rtol=0, atol=2e-12):
        raise ArithmeticError("receiver probability is incomplete")
    if details:
        return {"conditional_swap_triples": swap_banks,
                "joint_terminal_words": {key: val.tolist() for key, val in joint.items()}}
    return total


def relay_factor(waiting, edge):
    turned = law.channel(service(edge, 1), waiting)
    return (1. - law.probability(turned, waiting)) / 2


def first_probability(source, sector):
    return (1. - law.probability(SOURCES[source], law.SECTORS[sector]) / 3.) / 2.


def clocks_and_shells():
    """Compute unconditional count laws once; the seeds drive separate acquisitions."""
    shells = routes()
    radius = {}
    exact = {}
    chord = law.port_vectors()[0]
    edge_unit = np.linalg.norm(chord[0] - chord[1])
    for hops, paths in enumerate(shells, 1):
        distances = [np.linalg.norm(chord[p[-1]] - chord[p[0]]) / edge_unit for p in paths]
        if np.ptp(distances) > 1e-12:
            raise ArithmeticError("cell shell chord is ambiguous")
        radius[hops] = {"hops": hops, "route_count": len(paths), "chord_in_edge_units": distances[0]}
        for sector in range(2):
            for medium in NAMES:
                for source in range(3):
                    bank = np.mean([path_read(path, source, sector, medium) for path in paths], axis=0)
                    exact[medium, sector, source, hops] = bank
    return radius, exact


def repeated(edge, sector, source, distant, visits):
    """Visits of one stationary clock, exact binomial count over comparison words."""
    waiting, meters = clock(edge, sector)
    reference = SOURCES[sector if distant else source]
    _, chances = booking(reference, waiting)
    # Each conditioned pure Ramsey stock has the same sector and purity, so all
    # independent bookings retain these chances after any prior comparison word.
    density = waiting
    for _ in range(visits):
        density = sum(p * law.channel(service(edge, active), density)
                      for active, p in enumerate(chances))
    return observe(meters, density)


def imposed_phase(sector, source, radius):
    """An external driver receives the read sign and writes κ/r on a shielded clock."""
    edge = (0, 1)
    waiting, meters = clock(edge, sector)
    # The stationary test-body sector fills the local reference bank for each source.
    base = (2*waiting + law.channel(service(edge, 1), waiting)) / 3.
    circular = projector(mode_frame(edge, sector, ACTIVE)[1])
    distributions = []
    for measured in range(2):
        phase = (1 if measured != sector else -1) / (16 * radius)
        writer = np.eye(6) + np.expm1(1j * phase) * circular
        distributions.append(observe(meters, writer @ base @ writer.conj().T))
    weights = [law.probability(SOURCES[source], p) for p in law.SECTORS]
    return sum(w * d for w, d in zip(weights, distributions, strict=True))


@cache
def federation_routes():
    """One farthest BFS placement per board, with an internally calibrated last seam."""
    paths = {}
    for level in range(3):
        board = federation(level)
        previous = {0: None}
        distance = {0: 0}
        queue = deque([0])
        while queue:
            here = queue.popleft()
            for nxt in board.neighbours[here]:
                if nxt not in previous:
                    previous[nxt] = here
                    distance[nxt] = distance[here] + 1
                    queue.append(nxt)
        candidates = (v for v, p in previous.items() if p is not None and p // 12 == v // 12)
        last = max(candidates, key=lambda v: (distance[v], -v))
        path = [last]
        while path[-1] != 0:
            path.append(previous[path[-1]])
        paths[board.cells] = tuple(reversed(path))
    return paths


@cache
def local_generators():
    return law.generators(*law.port_vectors())


@cache
def aligned_turn(edge):
    """Formation convention on cross-cell seams, with the native local port labels."""
    gen = local_generators()
    return law.kraus(law.seam_unitary(law.seam_terms(gen[edge[0]], gen[edge[1]]), ACTIVE))


def long_polarized(path, sector):
    """One ordered polarized pass over real gateway and internal seams."""
    local = [v % 12 for v in path]
    edge = tuple(local[-2:])
    waiting, meters = clock(edge, sector)
    factors = []
    for labels in list(pairwise(local))[:-1]:
        turned = law.channel(aligned_turn(labels), waiting)
        # 1 - |<h|W|h>|² = ||(W h W†) - h||²_HS / 2 for normalized pure stocks.
        gain = law.mismatch(turned, waiting) / 4
        if not 0 <= gain <= 0.5 + 1e-14:
            raise ArithmeticError("polarized transfer gain outside the physical range")
        factors.append(gain)
    transfer = np.prod(factors)
    turned = law.channel(service(edge, 1), waiting)
    distributions = []
    for q in range(3):
        p = first_probability(q, sector) * transfer
        distributions.append(observe(meters, (1 - p)*waiting + p*turned))
    return factors, distributions
