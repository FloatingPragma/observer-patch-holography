"""Observers read the field before release and compare signs after release."""

from dataclasses import dataclass

import networkx as nx
import numpy as np

from ...reciprocal_seam_v5.spheres import preparation
from ..cell import weights
from ..conversion import empty_reading
from ..path import baseline_from_total, route
from ..sector import Law, Pair


@dataclass(frozen=True)
class Circuit:
    active: tuple[int, ...]
    return_path: tuple[int, ...]
    level: int


def circuit(level=2):
    """Close the exterior flux on real wiring without serving the return links."""
    graph = preparation(level)["neighbors"]
    owners = route(level)
    net = nx.Graph((x, int(y)) for x, row in enumerate(graph) for y in row)
    net.remove_nodes_from(owners[1:-1])
    remaining = nx.single_source_shortest_path_length(net, owners[0])
    back = [owners[-1]]
    while back[-1] != owners[0]:
        x = back[-1]
        back.append(min(y for y in net[x] if remaining[y] < remaining[x]))
    return Circuit(owners, tuple(back), level)


@dataclass(frozen=True)
class Booking:
    circuit: Circuit
    copies: tuple[tuple[int, int], ...]
    origin: int

    def audit(self):
        path, back = self.circuit.active, self.circuit.return_path
        if not (len(path) >= 2 and len(back) >= 2 and path[0] == back[-1]
                and path[-1] == back[0] and self.origin in path):
            raise ValueError("Invalid address or unclosed return")
        cycle = path + back[1:]
        n = len(cycle) - 1
        if len(set(cycle)) != n or len(self.copies) != n or n < 3:
            raise ValueError("Expected one report per link of a simple cycle")
        graph = preparation(self.circuit.level)["neighbors"]
        for i, x in enumerate(cycle[:-1]):
            if not 0 <= x < len(graph) or cycle[i + 1] not in graph[x]:
                raise ValueError("Missing physical link")
        field = self.copies[0][0]
        if type(field) is not int or abs(field) > 6 or any(
            pair != (field, -field) for pair in self.copies
        ):
            raise ValueError("Nonuniform or nonreciprocal field")
        return field


def booking(field, level=2):
    wires = circuit(level)
    size = len(wires.active) + len(wires.return_path) - 2
    return Booking(wires, ((field, -field),) * size,
                   wires.active[(len(wires.active) - 1) // 2])


@dataclass(frozen=True)
class Clock:
    active_sum: float
    spectator: float

    def baseline(self, n):
        return baseline_from_total(self.active_sum, weights()["colour"][2], n)


@dataclass(frozen=True)
class Signs:
    forward: float
    reverse: float
    close: float
    neutral: float


def partition(probability, distance=6):
    """Report every trial. The order follows the enrolled list of addresses."""
    n = len(probability)
    if not (probability.shape == (n, n) and 0 < distance < n and
            np.all(probability >= 0) and abs(probability.sum() - 1) < 1e-10):
        raise ValueError("Invalid joint probabilities")
    x, y = np.indices((n, n))
    return Signs(*(float(probability[mask].sum()) for mask in
                   (y - x >= distance, x - y >= distance,
                    (x != y) & (abs(y - x) < distance), x == y)))


def release(plan, exposure, law=Law()):
    """Continuous conversion law. One coincident pair before release."""
    field = plan.audit()
    homes = plan.circuit.active
    i = homes.index(plan.origin)
    pair = Pair(law, "colour", len(homes), closed=False, background=field)
    probability = pair.endpoints(pair.release(pair.ket(i, i), exposure))
    modes = weights()["colour"][2]
    fraction = empty_reading("colour", exposure)
    both = probability.sum(axis=0) + probability.sum(axis=1)
    occupied = fraction + (1 - 2 * fraction) * both / (2 * modes)
    return Clock(float(sum(occupied)), empty_reading("weak", exposure)), partition(probability)
