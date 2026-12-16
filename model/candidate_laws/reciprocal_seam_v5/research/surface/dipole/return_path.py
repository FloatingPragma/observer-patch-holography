"""Additional swaps whenever a recorded transfer leaves a nonminimal blank field."""

from dataclasses import dataclass
from functools import lru_cache
from itertools import pairwise
from math import log, sqrt

import networkx as nx
import numpy as np

from .....reciprocal_seam.electric import swap_term
from .... import dynamics as law
from . import field
from .clock import CELL_SEAMS, E, N, STOPS, UNIFORM, transfer
from .guide import RISK, TRIALS

GRAPH = nx.Graph(list(CELL_SEAMS))
PATHS = {(i, j): tuple(tuple(p) for p in nx.all_shortest_paths(GRAPH, i, j))
         for i in range(N) for j in range(N)}
LENGTH = np.array([[len(PATHS[i, j][0])-1 for j in range(N)] for i in range(N)])


def step(a, b):
    k = CELL_SEAMS.index(tuple(sorted((a, b))))
    return k, (1 if a < b else -1)


@lru_cache(maxsize=None)
def route(path):
    vector = np.zeros(E, dtype=int)
    for a, b in pairwise(path):
        k, sign = step(a, b)
        vector[k] += sign
    vector.flags.writeable = False
    return vector


@dataclass
class Event:
    origin: int
    current: int
    weight: float
    difference: np.ndarray
    paid: float
    corrected: float
    extra: int
    positive: float


def transitions(origin, local):
    """Test every directed moving branch. Nonmoves leave the account unchanged."""
    paths = [p for v in range(N) for p in PATHS[origin, v]]
    expand = np.zeros((N, len(paths)))
    transition = np.eye(len(paths))*(1-5/(2*E))
    for h, past in enumerate(paths):
        a = past[-1]
        expand[a, h] = 1/len(PATHS[origin, a])
        for b in GRAPH[a]:
            k, direction = step(a, b)
            initial = route(past)
            stock = (5, 0) if a < b else (0, 5)
            moved, = (r for r in law.write(*stock, 3*initial[k]) if r.left != stock[0])
            updated = initial.copy()
            updated[k] += direction
            if (moved.flux != 3*updated[k] or
                    abs(abs(moved.amplitude)**2-.5) > 1e-14):
                raise ArithmeticError("Wrong offer")
            choices = PATHS[origin, b]
            same = [p for p in choices if np.array_equal(route(p), updated)]
            # Keep every already minimal path. Only pay for a correction on failure.
            distance = {p: int(abs(updated-route(p)).sum()) for p in choices}
            nearest = [p for p in choices if distance[p] == min(distance.values())]
            targets = same or (nearest if local else choices)
            for new in targets:
                # The second controller only retraces the unshared suffix.
                turn = 0
                if local:
                    while turn+1 < min(len(past), len(new)) and past[turn+1] == new[turn+1]:
                        turn += 1
                trail = (b,) if same else (b,)+past[turn:][::-1]+new[turn+1:]
                if local and len(trail)-1 != min(distance.values()):
                    raise ArithmeticError("Unattained swap bound")
                actual = updated.copy()
                paid = float(law.price(moved))
                extra = 0.
                positive = max(0., paid)
                for x, y in pairwise(trail):
                    link, sign = step(x, y)
                    labels = (5, 0) if x < y else (0, 5)
                    r = swap_term(*labels, 3*actual[link])
                    delta = (r.flux**2-9*actual[link]**2)/18
                    actual[link] += sign
                    if r.flux != 3*actual[link] or (r.left, r.right) != labels[::-1]:
                        raise ArithmeticError("Incorrect controller swap")
                    extra += delta
                    positive += max(0., delta)
                if (trail[-1] != b or not np.array_equal(actual, route(new))
                        or paid+extra != (LENGTH[origin, b]-LENGTH[origin, a])/2
                        or bool(same) != (extra == 0) or extra > 0):
                    raise ArithmeticError("Correction account")
                p = 1/(2*E*len(targets))
                transition[h, paths.index(new)] += p
                yield Event(origin, a, p*expand[a, h], actual-initial, paid, extra,
                            len(trail)-1, positive)
    # A previous endpoint can distinguish shortest paths. The launch fixes only
    # the origin, for which the endpoint distribution stays uniform on each shell.
    shells = np.array([LENGTH[origin] == j for j in range(4)], dtype=float)
    shells /= shells.sum(axis=1, keepdims=True)
    kernel = transfer(5)
    projected = shells @ kernel @ (shells > 0).T
    if (np.max(abs(shells @ kernel-projected @ shells)) > 1e-12 or
            np.max(abs(shells @ expand @ transition-projected @ shells @ expand)) > 1e-12):
        raise ArithmeticError("Shell conditioning failed")


@lru_cache(maxsize=2)
def events(local=False):
    return tuple(e for i in range(N) for e in transitions(i, local))


def table(t):
    if t is None:
        return UNIFORM
    return np.linalg.matrix_power(transfer(5), t)


def statistics(t, local=False):
    p = table(t)
    rows = events(local)
    frequency = np.array([p[e.origin, e.current]*e.weight/N for e in rows])
    if abs(frequency.sum()-1/12) > 1e-12:
        raise ArithmeticError("Wrong move rate")
    return dict(stored=float((p*LENGTH).sum()/(2*N)),
                paid=float(frequency @ [e.paid for e in rows]),
                change=float(frequency @ [e.corrected for e in rows]),
                interventions=float(frequency @ [int(e.extra > 0) for e in rows]),
                swaps=float(frequency @ [e.extra for e in rows]),
                positive=float(frequency @ [e.positive for e in rows]))


def comparison(t, detour, local=False):
    """Independent detector using full corrected work on the next attempt."""
    p = table(t)
    fields = np.array([field.load(i, j, detour) for i in range(N) for j in range(N)])
    # Preload path given a sharp launch on the first arm, including the uniform reference.
    weights = np.repeat(p, N, axis=1)/N
    labels = np.arange(-13, 14)/2
    hist = np.zeros((2, N, N, len(labels)))
    for v in range(N):
        group = [e for e in events(local) if e.origin == v]
        prob = np.array([p[v, e.current]*e.weight for e in group])
        change = np.array([e.difference for e in group])
        price = np.array([e.paid+e.corrected for e in group])
        # Every signed write acts with the same shift of the entering electric reading.
        crossed = fields @ change.T
        for arm, polarity in enumerate((1, -1)):
            bins = (2*(price+polarity*crossed)).astype(int)+13
            if bins.min() < 0 or bins.max() > 26:
                raise ArithmeticError("Work range")
            marginal = np.array([np.bincount(line, weights=prob, minlength=27)
                                 for line in bins])
            marginal[:, 13] += 1-prob.sum()
            hist[arm, :, v, :] = weights @ marginal
    exact = hist @ labels
    contrast = E*(exact[0]-exact[1])
    if np.max(abs(contrast-p @ p.T+UNIFORM)) > 2e-11:
        raise ArithmeticError("Changed mean work comparison")
    rng = np.random.default_rng([2026120113, 68+int(local), t, int(detour)])
    measured = np.empty_like(exact)
    for idx in np.ndindex(exact.shape):
        mass = hist[idx]
        measured[idx] = (rng.multinomial(TRIALS, mass/mass.sum())/TRIALS) @ labels
    h = log(2/RISK)/TRIALS
    radius = sqrt(2*h*6.5**2/12)+26*h/3+2e-11
    if np.max(abs(measured-exact)) > radius:
        raise ArithmeticError("Corrected counts")
    return contrast, E*(measured[0]-measured[1]), 2*E*radius


if __name__ == "__main__":
    for reduced in (False, True):
        print(len(events(reduced)), statistics(None, reduced))
        for delay in STOPS:
            print(delay, statistics(delay, reduced))
            for alternate in (False, True):
                true, sampled, bound = comparison(delay, alternate, reduced)
                print(alternate, true[0, 0], np.max(abs(true-sampled)), bound)
