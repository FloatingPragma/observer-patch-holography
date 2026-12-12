"""Equal opening records and red recoil with two different exchange partners."""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.source import (
    source,
)


RED, BLUE, GREEN, UPPER, LOWER = 1, 2, 3, 4, 5
F = Fraction(json.loads(Path(__file__).with_name("results.json").read_text())[0]["F1"])


def exchange(w, i, j):
    term = swap_term(w[i], w[j])
    v = list(w)
    v[i], v[j] = term.left, term.right
    return tuple(v), abs(term.flux)


def preparation(partner, a):
    """Sum both signs for every draw. Coefficients exclude the field overlaps."""
    weights = defaultdict(Fraction)
    for w in permutations((RED, BLUE, GREEN, LOWER)):
        for i in range(3):
            v, _ = exchange(w, i, i + 1)
            mean = 0
            if set(w[i : i + 2]) == {RED, partner}:
                mean = a if partner == LOWER else a * F
            for sign in (-1, 1):
                probability = Fraction(1 + sign * mean, 2 * 24 * 3)
                assert 0 <= probability <= 1
                for x, cx in ((w, 1), (v, sign)):
                    for y, cy in ((w, 1), (v, sign)):
                        weights[x, y] += probability * cx * cy / 2
    assert all(
        weights[w, w] == Fraction(1, 24)
        for w in permutations((RED, BLUE, GREEN, LOWER))
    )
    return weights


def records(sites, weights):
    """Nine parities, flux-resolved coherences and terminal half-exchange bins."""
    contacts = source.contacts(sites)
    outside = sorted({x for edge in contacts for x in edge} - set(sites))
    owners = list(sites) + outside
    edges = [(owners.index(lo), owners.index(hi)) for lo, hi in contacts]
    assert len(edges) == 9
    pad = (UPPER,) * len(outside)
    opening = {(w + pad, v + pad): p for (w, v), p in weights.items()}
    # At both jump lengths the kick sine is ±sqrt(3)/2. Retain separately
    # the constant and the coefficient of that signed number in each bin.
    constant = [Fraction()] * 4
    sine = [Fraction()] * 4
    odds, writes = [], []
    for lo, hi in edges:
        jump = owners[hi][1] - owners[lo][1]
        assert jump in (1, 2)
        first = 2 * (jump - 1)
        coherence = Fraction()
        active = Fraction()
        for (w, v), weight in opening.items():
            if w != v:
                continue
            target, q = exchange(w, lo, hi)
            overlap = opening.get((w, target), Fraction())
            if overlap:
                assert q in (0, 4)
                assert RED in (w[lo], w[hi])
                if q:
                    overlap *= F
                    active += overlap
            coherence += overlap
            # Each of three parallel matchings is chosen with probability
            # 1/3. An occupied endpoint sends half the diagonal weight each way.
            if RED in (w[lo], w[hi]):
                constant[first] += weight / 6
                constant[first + 1] += weight / 6
                if w[hi] == RED:
                    sine[first] += overlap / 3
                else:
                    sine[first + 1] -= overlap / 3
        odds.append((1 - coherence) / 2)
        writes.append(active)
    assert sum(constant) == 1 and sum(sine) == 0
    return odds, constant, sine, writes


def test_same_records_and_tag_inertia_different_writing_term():
    results = []
    for a in (Fraction(1), Fraction(1, 2)):
        banks = [preparation(partner, a) for partner in (LOWER, BLUE)]
        recoil = Fraction()
        for edge in range(6):
            for side in (-1, 1):
                sites = source.chain(edge, side)
                charged, silent = [records(sites, w) for w in banks]
                assert charged[:3] == silent[:3]
                odds, _, sine, writes = charged
                assert sum(odds) == Fraction(9, 2) - a * F / 12
                assert writes.count(a * F / 18) == 3 and writes.count(0) == 6
                assert silent[3] == [0] * 9
                # Apply the source reader's two-kick formula before averaging.
                recoil += (sine[0] - sine[1] + 4 * (sine[2] - sine[3])) / 8
        assert recoil / 12 == a * F / 72 > 0
        results.append((sum(odds), recoil / 12, sum(writes)))
    low, high = results
    assert high[0] - low[0] == (low[2] - high[2]) / 2 == F / 24
    assert low[1] == 2 * high[1]
