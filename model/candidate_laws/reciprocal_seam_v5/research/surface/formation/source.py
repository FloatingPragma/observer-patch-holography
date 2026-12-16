"""Trace the strict birth of one lower, retaining every failure on a v5 guide."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import pairwise, permutations

import networkx as nx
import numpy as np

from .... import dynamics as law
from .. import tomography


def contact(graph, edges, start, empty):
    """Find the unique possible meeting and the fair decisions needed to reach it."""
    path = nx.shortest_path(graph, start, empty)
    rank = {frozenset(e): k for k, e in enumerate(edges)}
    phases = [rank[frozenset(e)] for e in pairwise(path)]
    peak = max(phases)
    j = phases.index(peak)
    decisions = 0
    for route in (path[:j+2], path[j:][::-1]):
        entered = -1
        for a, b in pairwise(route):
            leave = rank[frozenset((a, b))]
            if leave <= entered:
                return None, Fraction()
            decisions += int(leave != peak)
            decisions += sum(entered < rank[frozenset((a, c))] < leave for c in graph[a])
            entered = leave
    return peak, Fraction(1, 2**decisions)


def meet(edges):
    """Compute each possible birth probability before simulating the tape."""
    graph = nx.Graph(list(edges))
    return {(a, b): contact(graph, edges, a, b) for a, b in permutations(graph, 2)}


def costs(field):
    return sum(int(x)**2 for x in field)/18


@dataclass
class Source:
    edges: tuple
    sector: law.Sector
    weights: dict
    density: np.ndarray
    expected: np.ndarray
    before: float
    failed_field: float
    successful_field: float
    failed_change: float
    successful_change: float
    allowed: int
    tapes: int

    @property
    def success(self):
        return float(sum(self.weights.values()))

    def marked(self):
        return np.diag(self.density.diagonal())


def primary(edges):
    """Average sharp inputs incoherently and sum amplitudes only at identical receipts."""
    sector, _ = tomography.setup(edges)
    owners = sector.owners
    n = len(owners)
    position = {a: i for i, a in enumerate(owners)}
    offers = [(position[a], position[b]) for a, b in edges]
    fields = {w.index(5): f for w, f in zip(sector.words, sector.fluxes, strict=True)}
    trials = meet(edges)
    weights = {edge: Fraction() for edge in edges}
    density = np.zeros((n, n), complex)
    before = failed = successful = failure_change = success_change = 0.
    allowed = tapes = 0
    for (a, b), (predicted, chance) in trials.items():
        labels = [4]*n
        labels[position[a]], labels[position[b]] = 6, 0
        start = fields[position[a]]
        initial = costs(start)
        before += initial
        stage = law.primary(labels, offers, start)
        good = defaultdict(dict)
        probability = miss = 0.
        for (word, field, tape), amp in stage.items():
            value = abs(amp)**2
            physical = costs(field)
            location = word.index(6) if 6 in word else word.index(5)
            if field != fields[location]:
                raise ArithmeticError("Exterior changed")
            if 6 in word:
                if 0 not in word:
                    raise ArithmeticError("Check unmatched charges")
                failed += value*physical
                failure_change += value*(physical-initial)
                miss += value
                continue
            good[tape][location] = amp
            probability += value
            successful += value*physical
            success_change += value*(physical-initial)
        if abs(probability+miss-1) > 2e-12 or abs(probability-float(chance)) > 2e-12:
            raise ArithmeticError("Path and registered instrument disagree")
        if predicted is None:
            if good:
                raise ArithmeticError("Unexpected strict contact")
            continue
        allowed += 1
        weights[edges[predicted]] += chance/len(trials)
        for tape, outcome in good.items():
            tapes += 1
            strict = [k for k, (_, _, x, y, _) in enumerate(tape) if abs(x-y) == 2]
            if strict != [predicted] or set(outcome) != set(offers[predicted]):
                raise ArithmeticError("Birth address disagreement")
            v = np.zeros(n, complex)
            for i, amp in outcome.items():
                v[i] = amp
            density += np.outer(v, v.conj())
    count = len(trials)
    predicted = np.zeros((n, n))
    for (a, b), weight in weights.items():
        i, j = position[a], position[b]
        predicted[np.ix_([i, j], [i, j])] += float(weight)*np.array([[1, -1], [-1, 1]])/2
    density /= count
    if np.max(abs(predicted-density)) > 2e-12:
        raise ArithmeticError("Check coherence of the two ends")
    return Source(edges, sector, weights, density, predicted, before/count, failed/count,
                  successful/count, failure_change/count, success_change/count, allowed, tapes)


def contrast(level):
    edges = tomography.ballots(level)
    forward, reverse = map(primary, (edges, edges[::-1]))
    a, b = [s.density/s.success for s in (forward, reverse)]
    return dict(level=level, success=(forward.success, reverse.success),
                allowed=(forward.allowed, reverse.allowed), tapes=(forward.tapes, reverse.tapes),
                distance=float(np.abs(np.linalg.eigvalsh(a-b)).sum()/2),
                before=forward.before, failed=(forward.failed_change, reverse.failed_change),
                formed=(forward.successful_change, reverse.successful_change))


if __name__ == "__main__":
    for size in range(1, 5):
        print(contrast(size), flush=True)
