"""The frame transport seam law.

One seam law acts on every species of load. A seam joins a first port ``a`` and a second port ``b``. A species
has an integer port load ``l``. A unit of it that the seam delivers from ``a`` to ``b`` takes the phase
``exp(i l phi[a, b])``, where ``phi`` is the link phase of the seam, the same for every species. Collar, coin,
outputs and memory generator are those of the registered seam in ``contrast_memory_spherical_v1.law``.

Two rules of occupation are used.

- ``stack``: loads 0, 1 and 2 on a port, exchanged as registers. This is the registered load of Interval Echo.
- ``exclusion``: at most one unit on a port, exchanged as a fermionic mode. The memory has the blank state and
  the six labels of contrast -1, 0 and 1. A filled seam takes the sign -1 under exchange, and the written
  reversal carries the same sign on the written states of contrast 0 with loads (1, 1).

Every species has its own seam memory. The link phase of a cell is given by its registered loads: one unit of
the registered load at a port gives a unit port load one twelfth of a turn around that port, shared equally by
the five faces at the port, and an odd port load hops with the opposite sign. On a cell that holds one unit of
the registered load at every port this is the table ``UNIT_LINKS`` with eleven units of 2 pi / 20 through every
face. No other term couples two species. Sharp registered occupations are conserved by a framed pulse. The
source-controlled pulse can change interference between distinct registered placements.
"""
from __future__ import annotations

from collections import deque
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy import sparse

from model.candidate_laws.contrast_memory_spherical_v1 import law as registered
from model.candidate_laws.interval_echo import candidate as interval_echo
from model.executable_model import CELL_SEAMS, cell
from model.executable_model.carrier import icosahedron_from_coordinates, isomorphism

PORTS = 12
MOD = 20                     # link phases are multiples of 2 pi / 20
LINK_FLUX = 11               # units through every face of a cell, for a unit port load
KAPPA = interval_echo.KAPPA  # agreement energy of every species

# Units of 2 pi / 20 on the thirty seams (a, b) of CELL_SEAMS, a < b, for a unit moving a -> b at unit flux.
# Around every face, read anticlockwise from outside, the units sum to one modulo 20.
_UNIT_FLUX = (5, -8, 2, 0, -4, 6, -2, 0, 3, 0, -1, 1, 2, 0, 0, 0, -1, 0, 0, -1, 2, -2, 3, 0, 0, 0, 1, -1, 2, -3)


def _unit_links():
    table = np.zeros((PORTS, PORTS), dtype=int)
    for (a, b), units in zip(CELL_SEAMS, _UNIT_FLUX, strict=True):
        table[a, b], table[b, a] = units, -units
    return table


UNIT_LINKS = _unit_links()


@dataclass(frozen=True)
class Species:
    """A kind of load: its port load, its rule of occupation and its agreement energy."""

    name: str
    load: int
    rule: str
    kappa: float = KAPPA

    @property
    def flux(self) -> int:
        """Flux through every face that one unit of the species sees, in units of 2 pi / 20."""
        return (LINK_FLUX * self.load) % MOD

    @property
    def port_states(self) -> int:
        return 3 if self.rule == 'stack' else 2

    @property
    def memory_states(self) -> int:
        return 11 if self.rule == 'stack' else 7


REGISTERED = Species('registered', 0, 'stack')
A = Species('a', 2, 'exclusion')
B = Species('b', -3, 'exclusion')
SPECIES = (REGISTERED, A, B)
FRAMED = (A, B)

EXCLUSION_LOADS = ((0, 0), (0, 1), (1, 0), (1, 1))
EXCLUSION_LABELS = tuple((coin, contrast) for coin in (0, 1) for contrast in (-1, 0, 1))


@lru_cache(maxsize=None)
def faces():
    """The twenty faces of the cell, each read anticlockwise from outside in the coordinates of the carrier."""
    points, edges = icosahedron_from_coordinates()
    board = cell()
    vectors = np.asarray(points, float)[isomorphism(board.seams, edges)]
    return tuple((a, b, c) if np.linalg.det(vectors[[a, b, c]]) > 0 else (a, c, b) for a, b, c in board.faces())


@lru_cache(maxsize=None)
def _load_kernel():
    """Link field of least norm for a deviation of the registered loads, as a 30 x 12 matrix on CELL_SEAMS.

    A deviation ``d`` with zero sum puts ``d_a + d_b + d_c`` units of 2 pi / 60 through the face with ports
    a, b and c. On the closed cell such a field exists exactly when the deviations sum to zero.
    """
    index = {seam: i for i, seam in enumerate(CELL_SEAMS)}
    curl = np.zeros((len(faces()), len(CELL_SEAMS)))
    ports = np.zeros((len(faces()), PORTS))
    for f, face in enumerate(faces()):
        for a, b in zip(face, face[1:] + face[:1]):
            if (a, b) in index:
                curl[f, index[a, b]] = 1
            else:
                curl[f, index[b, a]] = -1
        ports[f, list(face)] = 1
    return np.linalg.pinv(curl) @ ports


def load_links(loads=None):
    """Link field of one cell for a unit port load moving a -> b, in units of 2 pi / 60, from its registered loads.

    One unit of the registered load at a port turns a unit port load by one twelfth of a turn around that port,
    one sixtieth through each of its five faces. The total must be a multiple of twelve: for other totals the
    turn round the whole cell is no whole number and a framed load has no single-valued transport. The level part
    of the loads is carried by the registered table, three units for every unit of ``UNIT_LINKS``, and the
    deviation from the level by the field of least norm. With no argument the cell holds one unit at every port.
    """
    loads = np.ones(PORTS) if loads is None else np.asarray(loads, float)
    level = loads.sum() / PORTS
    if loads.shape != (PORTS,) or abs(level - round(level)) > 1e-12:
        raise ValueError('a framed load is single-valued on a cell whose registered loads total a multiple of twelve')
    table = 3.0 * round(level) * UNIT_LINKS
    for (a, b), units in zip(CELL_SEAMS, _load_kernel() @ (loads - round(level))):
        table[a, b] += units
        table[b, a] -= units
    return table


def framed_cell_cost(species, loads=None):
    """Seam cost of one load of a framed species on one cell with the given registered loads.

    With one unit of the registered load at every port this is ``cell_cost``.
    """
    return framed_cell_cost_from_links(species, load_links(loads))


def framed_cell_cost_from_links(species, links):
    """Framed hopping on the same twelve ports with link units of 2 pi / 60."""
    A = np.zeros((PORTS, PORTS), complex)
    for a, b in CELL_SEAMS:
        sign = -1.0 if (species.load * int(UNIT_LINKS[a, b])) % 2 else 1.0
        A[b, a] = sign * np.exp(2j * np.pi * species.load * links[a, b] / 60)
        A[a, b] = np.conj(A[b, a])
    return (5 * np.eye(PORTS) - A) / 2


def phase(units):
    """exp(2 pi i units / 20). Opposite units give exact complex conjugates, so every generator is Hermitian."""
    units = int(units) % MOD
    if units > MOD // 2:
        return np.conj(phase(MOD - units))
    exact = {0: 1 + 0j, MOD // 4: 1j, MOD // 2: -1 + 0j}
    return exact.get(units, complex(np.cos(2 * np.pi * units / MOD), np.sin(2 * np.pi * units / MOD)))


def link_units(a, b):
    """Link phase of the seam for a unit port load moving a -> b, in units of 2 pi / 20.

    A seam between two cells carries no phase in the registered port labelling. No face of the carrier contains
    such a seam, so this value is declared.
    """
    if a // PORTS != b // PORTS:
        return 0
    return int(LINK_FLUX * UNIT_LINKS[a % PORTS, b % PORTS]) % MOD


class Seam:
    """One directed seam of one species. A unit moving a -> b takes the phase of ``units`` x 2 pi / 20.

    The local states are ordered memory first: the blank memory with every load state, then label index times
    the number of load states plus load index, as in the registered seam.
    """

    def __init__(self, units, rule, kappa):
        if rule not in ('stack', 'exclusion'):
            raise ValueError(f'unknown rule of occupation {rule!r}')
        exclusion = rule == 'exclusion'
        self.units, self.rule, self.kappa = int(units) % MOD, rule, kappa
        self.loads = loads = EXCLUSION_LOADS if exclusion else registered.SRC
        self.labels = labels = EXCLUSION_LABELS if exclusion else registered.LABELS
        n, m = len(loads), len(labels)
        self.dim = n * (1 + m)
        # The directed write: collar and outputs of the registered seam, with the phase of the delivered load.
        W = np.zeros((m * n, n), complex)
        for column, (a, b) in enumerate(loads):
            for coin in (0, 1):
                out = registered.native_event(a, b, coin)
                row = labels.index((coin, a - b)) * n + loads.index(out)
                W[row, column] += phase(units * (a - out[0])) / np.sqrt(2)
        self.W = W
        # The echo [[0, W*], [W, I - W W*]].
        U = np.zeros((self.dim, self.dim), complex)
        U[:n, n:] = W.conj().T
        U[n:, :n] = W
        U[n:, n:] = np.eye(m * n) - W @ W.conj().T
        self.U = U
        # The exchange of the two ports: n_a units go a -> b and n_b units go b -> a.
        T = np.zeros((n, n), complex)
        for column, (a, b) in enumerate(loads):
            T[loads.index((b, a)), column] = phase(units * (a - b))
        if exclusion:
            T[loads.index((1, 1)), loads.index((1, 1))] = -1
        self.T = T
        self.C = np.diag([float((a - b) ** 2) for a, b in loads])
        # The written reversal R|coin, d> = |coin, -d> and the squared contrast of the label.
        R = np.zeros((m, m))
        for column, (coin, contrast) in enumerate(labels):
            R[labels.index((coin, -contrast)), column] = 1
        self.D2 = np.diag([float(contrast ** 2) for _, contrast in labels])
        reversal = np.kron(R, np.eye(n))
        if exclusion:
            reversal[:, [labels.index((coin, 0)) * n + loads.index((1, 1)) for coin in (0, 1)]] *= -1
        self.reversal = reversal
        # The memory generator 0_blank (+) [(I - reversal)/2 + kappa D^2 (x) I] and the local term U G U.
        G = np.zeros((self.dim, self.dim), complex)
        G[n:, n:] = (np.eye(m * n) - reversal) / 2 + kappa * np.kron(self.D2, np.eye(n))
        self.G = G
        self.h = U @ G @ U
        self.J = np.eye(self.dim, n)

    def reduced(self):
        """The local term on a blank memory: (I - T)/2 + kappa (n_a - n_b)^2 on the load states."""
        return (np.eye(len(self.loads)) - self.T) / 2 + self.kappa * self.C

    def kraus(self):
        """The write as a Kraus family on the two port registers, one operator for each label."""
        n = len(self.loads)
        return [self.W[label * n:(label + 1) * n] for label in range(len(self.labels))]


@lru_cache(maxsize=None)
def seam_at(units, rule, kappa=KAPPA):
    """The seam with a transport phase of ``units`` x 2 pi / 20."""
    return Seam(units, rule, kappa)


def seam_units(species, a, b):
    """Transport phase of one unit of the species moving a -> b, in units of 2 pi / 20."""
    return (species.load * link_units(a, b)) % MOD


def seam(species, a, b):
    """The seam (a, b) of one species, with ``a`` the first port."""
    return seam_at(seam_units(species, a, b), species.rule, species.kappa)


def one_load_generator(car, species):
    """The law on one load of a species, sum_e h_e + kappa sum_v (6 - d_v) n_v^2, from the reduced seam term."""
    rows, cols, vals = [], [], []
    diagonal = np.zeros(car.n, complex)
    for a, b in car.seams:
        local = seam(species, a, b)
        h = local.reduced()
        at_a, at_b = local.loads.index((1, 0)), local.loads.index((0, 1))
        diagonal[a] += h[at_a, at_a]
        diagonal[b] += h[at_b, at_b]
        rows += [b, a]
        cols += [a, b]
        vals += [h[at_b, at_a], h[at_a, at_b]]
    diagonal += species.kappa * (6 - car.degree)
    return (sparse.coo_matrix((vals, (rows, cols)), shape=(car.n, car.n)) + sparse.diags(diagonal)).tocsr()


def cell_cost(species):
    """The seam cost of one load on one cell: the generator without its constant 6 kappa."""
    return one_load_generator(cell(), species).toarray() - 6 * species.kappa * np.eye(PORTS)


def rotation_operator(rotation, species):
    """A rotation of the cell on one load of a species: the port permutation with compensating port phases.

    The phase at port 0 is one. A product of two of these operators is the operator of the product rotation up
    to one common phase.
    """
    rotation = tuple(int(p) for p in rotation)
    board = cell()
    gauge, todo = {0: 0}, deque([0])
    while todo:
        p = todo.popleft()
        for q in board.neighbours[p]:
            value = int(gauge[p] + UNIT_LINKS[rotation[p], rotation[q]] - UNIT_LINKS[p, q]) % MOD
            if q not in gauge:
                gauge[q] = value
                todo.append(q)
            elif gauge[q] != value:
                raise ValueError('the port permutation does not preserve the link flux')
    U = np.zeros((PORTS, PORTS), complex)
    for p in range(PORTS):
        U[rotation[p], p] = phase(species.flux * gauge[p])
    return U


class ExclusionSector:
    """Several loads of one species under exclusion on one cell, as fermionic modes on the twelve ports.

    The generator is the sum of the reduced seam terms: hopping with the transport phases, the cost 1/2 of
    every occupied seam end, the agreement energy kappa (n_a - n_b)^2 of every seam and the degree term.
    """

    def __init__(self, species, count):
        if species.rule != 'exclusion':
            raise ValueError('the sector holds a species under exclusion')
        board = cell()
        self.species, self.count = species, count
        self.states = list(combinations(range(PORTS), count))
        self.index = {state: i for i, state in enumerate(self.states)}
        K = np.zeros((len(self.states), len(self.states)), complex)
        contrast = np.zeros(len(self.states))
        for i, state in enumerate(self.states):
            occupied = set(state)
            contrast[i] = (sum((a in occupied) != (b in occupied) for a, b in board.seams)
                           + sum(6 - board.degree[p] for p in state))
            K[i, i] += sum(board.degree[p] for p in state) / 2
            for p in state:
                for q in board.neighbours[p]:
                    if q in occupied:
                        continue
                    image = tuple(sorted([x for x in state if x != p] + [q]))
                    sign = (-1) ** (state.index(p) + image.index(q))
                    K[self.index[image], i] -= 0.5 * phase(seam_units(species, p, q)) * sign
        self.K, self.contrast = K, contrast
        self.occupation = np.array([[float(p in state) for p in range(PORTS)] for state in self.states])

    def hamiltonian(self, kappa=None):
        return self.K + (self.species.kappa if kappa is None else kappa) * np.diag(self.contrast)

    def rotation(self, rotation):
        """A rotation of the cell on the sector: the determinant of the one-load rotation on the occupied ports."""
        one = rotation_operator(rotation, self.species)
        U = np.zeros((len(self.states), len(self.states)), complex)
        for i, state in enumerate(self.states):
            image = [rotation[p] for p in state]
            order = np.argsort(image)
            amplitude = np.prod([one[rotation[p], p] for p in state]) * np.linalg.det(np.eye(len(state))[order])
            U[self.index[tuple(sorted(image))], i] = amplitude
        return U
