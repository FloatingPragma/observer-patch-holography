"""Recorded primary comparisons and unmonitored release on a prepared finite tree."""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import isclose
from operator import index

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import LOADS, charged_write

from ..reciprocal_seam.electric import CHARGE_THIRDS, LinkTerm, flux_after, repair_terms
from ..reciprocal_seam_v4.dynamics import Sector

Q = CHARGE_THIRDS
STOCKS = tuple(product(range(7), repeat=2))


@lru_cache(maxsize=4096, typed=True)
def write(a, b, field=0):
    """Joint amplitudes on a blank work seam, with public incoming loads understood."""
    a, b, field = map(index, (a, b, field))
    if (a, b) not in STOCKS:
        raise ValueError("Expected two stock labels in 0..6")
    if abs(LOADS[a] - LOADS[b]) != 1:
        return tuple(
            LinkTerm(t.left, t.right, t.flux, complex(t.amplitude), t.collar, field)
            for t in repair_terms(a, b, field)
        )
    return tuple(
        LinkTerm(x, y, flux_after(a, b, x, y, field), complex(z), (coin, d), field)
        for (coin, d, x, y), z in charged_write(a, b).items()
    )


def price(term):
    """Signed change of the observed electric term on this link."""
    return Fraction(term.flux**2 - term.prior_flux**2, 18)


def seam_kraus(edge, contrast):
    """Forget the load receipts, collar and outgoing link on one fixed input field."""
    if tuple(sorted(edge)) not in CELL_SEAMS or not float(contrast).is_integer():
        raise ValueError("Expected a directed native seam and integer oriented flux")
    channels = defaultdict(lambda: np.zeros((49, 49), complex))
    for j, (a, b) in enumerate(STOCKS):
        for t in write(a, b, int(contrast)):
            key = LOADS[a], LOADS[b], t.collar, t.flux
            channels[key][7 * t.left + t.right, j] += t.amplitude
    return tuple(channels.values())


def launch(labels, links):
    """A sharp preparation before the first paired report."""
    word = tuple(map(index, labels))
    if not word or not all(0 <= v <= 6 for v in word):
        raise ValueError("Expected stock labels in 0..6")
    return {(word, tuple(map(index, links)), ()): 1 + 0j}


def visit(state, pair):
    """Write a fresh comparison. Pair contains two word indices and the oriented link index."""
    i, j, k = map(index, pair)
    if i == j or min(i, j, k) < 0:
        raise ValueError("Invalid contact")
    result = defaultdict(complex)
    for (word, links, tape), amp in state.items():
        a, b = word[i], word[j]
        for t in write(a, b, links[k]):
            w, f = list(word), list(links)
            w[i], w[j], f[k] = t.left, t.right, t.flux
            receipt = (i, j, LOADS[a], LOADS[b], t.collar)
            result[tuple(w), tuple(f), tape + (receipt,)] += amp * t.amplitude
    return dict(result)


def contacts(size, edges):
    """Check the sealed priority list on a finite enrolled graph."""
    seen = set()
    degree = [0] * size
    result = []
    for a, b in edges:
        i, j = map(index, (a, b))
        edge = min(i, j), max(i, j)
        if not 0 <= edge[0] < edge[1] < size or edge in seen:
            raise ValueError(
                "One primary offer per enrolled edge with distinct endpoints"
            )
        seen.add(edge)
        degree[i] += 1
        degree[j] += 1
        if max(degree[i], degree[j]) > 3:
            raise ValueError("At most three enrolled gateways per owner")
        result.append((i, j))
    return tuple(result)


def primary(labels, edges, links):
    """One pass in sealed order. Use visit separately to prepare coherent inputs."""
    state = launch(labels, links)
    word, fields, _ = next(iter(state))
    for k, ((i, j), _) in enumerate(
        zip(contacts(len(word), edges), fields, strict=True)
    ):
        state = visit(state, (i, j, k))
    return state


def release(state, edges, n):
    """Repeat n matched release layers, preserving the tape and joint material-link sector."""
    n = index(n)
    if n < 0:
        raise ValueError("Negative release count")
    edges = tuple(edges)
    owners = sorted({owner for edge in edges for owner in edge})
    result = defaultdict(complex)
    for (word, links, tape), amp in state.items():
        sector = Sector(edges, dict(zip(owners, word, strict=True)), links)
        for w, f, z in zip(sector.words, sector.fluxes, sector.evolve(n), strict=True):
            result[w, f, tape] += amp * z
    return dict(result)


def distribution(state):
    """Sharp terminal stocks and oriented fields with the private records unread."""
    totals = defaultdict(float)
    for (word, links, _), amp in state.items():
        totals[word, links] += abs(amp) ** 2
    if not isclose(sum(totals.values()), 1, abs_tol=2e-11, rel_tol=0):
        raise ArithmeticError("Terminal probabilities do not sum to one")
    return dict(totals)
