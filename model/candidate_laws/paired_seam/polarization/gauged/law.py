"""Finite gauge links, charge comparisons and uniform spectral bounds."""

from dataclasses import dataclass
from math import cos, isfinite, pi, sqrt

import numpy as np

from ...cell import weights
from ...reader import Band
from ..law import Law, hopping
from ..selection import check_cuts, competing, transport_bounds


ORDER = 13
ANGLE = 2*pi / ORDER
MEAN = 1 / (2 * (1 - cos(ANGLE)))


def prices():
    """Unit price 1/2 for either first electric step, positive heat kernel."""
    return MEAN * (1 - np.cos(ANGLE * np.arange(ORDER)))


def electric():
    """Operator in the connection basis. S |a> = |a+1>."""
    shift = np.roll(np.eye(ORDER), 1, axis=0)
    return MEAN * (np.eye(ORDER) - (shift + shift.T) / 2)


def charges(branch):
    """Integer couplings to the link. All branches use the same registers."""
    if branch == "global":
        return (0,) * 5
    if branch == "centre":
        return tuple(v for _, v, modes in weights().values() for _ in range(modes // 2))
    if branch == "electric":
        # Three times the declared charge in a chosen weak basis.
        return (-1, -1, -1, 3, 0)
    raise ValueError("Unknown link coupling")


@dataclass(frozen=True)
class Gauge:
    branch: str = "centre"
    kappa: float = 1.
    beta: float = 1.

    def __post_init__(self):
        charges(self.branch)
        if not all(isfinite(x) and x >= 0 for x in (self.kappa, self.beta)):
            raise ValueError("Need finite nonnegative field coefficients")

    def transport(self, g, component, connection):
        """Oriented from ei to ej. The v6 matrix uses phase on row ei, column ej."""
        a = np.asarray(connection)
        if a.shape != g["ei"].shape or not np.issubdtype(a.dtype, np.integer):
            raise ValueError("Need one integer per contact")
        if component not in range(5):
            raise ValueError("Unknown component")
        p = charges(self.branch)[component]
        return hopping(g, -ANGLE * p * (a.astype(np.int64) % ORDER))

    def face_cost(self, g, connection):
        """Magnetic energy of the oriented corner loops."""
        a = np.asarray(connection)
        if a.shape != g["ei"].shape or not np.issubdtype(a.dtype, np.integer):
            raise ValueError("Need one integer per contact")
        data = {(int(i), int(j)): int(z) % ORDER
                for i, j, z in zip(g["ei"], g["ej"], a, strict=True)}
        angles = []
        for loop in g["corner_loops"]:
            total = sum(data[i, j] if i < j else -data[j, i]
                        for i, j in zip(loop, list(loop[1:]) + [loop[0]], strict=True))
            angles.append(ANGLE * (total % ORDER))
        return float(self.beta * (1 - np.cos(angles)).sum())


@dataclass(frozen=True)
class Sector:
    gap: Band
    best_upper: float
    other_floor: float


@dataclass(frozen=True)
class Certificate:
    magnitude: int
    edges: int
    margins: dict[int, float]
    other_profiles: float
    sectors: dict[str, Sector]


def no_short_cycles(g):
    """At most one two-contact path between distinct non-neighbours."""
    adjacency = [set() for _ in range(g["n"])]
    for i, j in zip(g["ei"], g["ej"], strict=True):
        adjacency[i].add(j)
        adjacency[j].add(i)
    for i, neighbours in enumerate(adjacency):
        seen = neighbours.copy()
        for via in neighbours:
            for j in adjacency[via] - {i}:
                if j in seen:
                    raise ValueError("Need girth at least five for the two-hop bound")
                seen.add(j)


def margins(v, law, r):
    """Cost per changed home by clipping high magnitudes and raising all minima."""
    bounds = {}
    for q in range(4):
        if q == r:
            continue
        floor = law.cost*(q*q - r*r)
        for strength, copies in law.blocks().values():
            if q > r:
                floor -= 2*copies*strength*(q-r)
            else:
                floor += 2*copies*(sqrt(v+(strength*r)**2) - sqrt(v+(strength*q)**2))
        bounds[q] = floor
    return bounds


def certificate(g, law=Law()):
    """All counter profiles and all nonnegative electric and magnetic strengths."""
    t = hopping(g)
    check_cuts(g)
    no_short_cycles(g)
    info = transport_bounds(t)
    candidates = [(r, margins(info.largest, law, r)) for r in range(1, 4)]
    proved = [(r, m) for r, m in candidates if min(m.values()) > 1e-8]
    if len(proved) != 1:
        raise ValueError("Ordering unresolved")
    r, m = proved[0]
    other = competing(info, law, r, m)
    if other <= 1e-8:
        raise ValueError("Competing sign patterns unresolved")
    blocks = {}
    for name, (strength, _) in law.blocks().items():
        mass = strength*r
        upper = sqrt(mass**2 + info.largest)
        floor = competing(info, law, r, m, strength)
        blocks[name] = Sector(Band(min(floor, mass), upper), sqrt(mass**2 + info.smallest), floor)
    return Certificate(r, len(g["ei"]), m, other, blocks)
