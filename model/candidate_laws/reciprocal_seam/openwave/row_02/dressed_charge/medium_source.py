"""The registered 10–11 birth and a coherent half-filled launch on a supplied tree."""

from cmath import exp
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
import json
from math import sqrt

import numpy as np

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from . import fork

A = (10, 13, 5, 7, 4, 1032, 1080, 1083, 1082, 1085, 1077, 1079)
B = (11, 8, 260, 304, 280, 283, 282, 285, 287, 284, 278, 457)
A_BRANCH = ((57,), (15, 14), (50,), (6, 1033), (48,), (1035, 1034),
            (1060,), (1081, 1086), (1061,), (1087, 1084), (1066,), (1076, 1044))
B_BRANCH = ((9, 262), (56,), (263, 261), (307,), (36, 39), (281,),
            (305, 316), (277,), (286, 274), (273,), (279, 276), (459,))
CUSTODY = {8: 1082, 12: 1078}
U, L = 4, 5
WORDS = {8: ("01011001", "10011001"), 12: ("010110011001", "100101100101")}


@cache
def aperture(m):
    """Return directed tree edges, closed chords and closed exterior seams."""
    if m not in CUSTODY:
        raise ValueError("Expected eight or twelve mobile sites per arm")
    w, _ = fork.source()
    peers, back, active = w["peers"], w["back"], w["enrolled"]
    with np.load(fork.JOURNAL, allow_pickle=False) as journal:
        rows, electric = journal["primary_rows"], journal["electric"]
        slot = int(np.flatnonzero(peers[10] == 11).item())
        reverse = int(back[10, slot])
        np.testing.assert_array_equal(rows[[10, 11], :2], [[2, 1], [0, 1]])
        np.testing.assert_array_equal(rows[[10, 11], [4+slot, 4+reverse]] >> 4, [1, 1])
        np.testing.assert_array_equal(electric[[10, 11], 5:7], [[-3, -3], [0, 0]])
        np.testing.assert_array_equal(electric[[10, 11], [slot, reverse]], [0, 0])
    # Each parent precedes its children, rooted at 10.
    paths = [(10, 11), A[:m]+(CUSTODY[m],), B[:m]]
    for arm, branches in ((A, A_BRANCH), (B, B_BRANCH)):
        paths.extend((site, *branch) for site, branch in zip(arm[:m], branches[:m], strict=True))
    edges = tuple(edge for path in paths for edge in zip(path, path[1:]))
    sites = {10}
    for i, j in edges:
        if i not in sites or j in sites or j not in peers[i, active[i]]:
            raise ValueError("Expected an enrolled tree with distinct branches")
        sites.add(j)
    enrolled = {tuple(sorted((i, int(j)))) for i in sites for j in peers[i, active[i]]}
    closed = sorted(enrolled - {tuple(sorted(e)) for e in edges})
    inside = tuple((i, j) for i, j in closed if i in sites and j in sites)
    return edges, inside, tuple(e for e in closed if e not in inside)


def transport(edges, labels):
    """Use the downstream charge to read each oriented link in thirds of e."""
    q = {s: CHARGE_THIRDS[x] for s, x in labels.items()}
    f = {}
    for i, j in reversed(edges):
        f[i, j] = -q[j]
        q[i] += q[j]
    if q[10]:
        raise ValueError("Unbalanced tree")
    return f


def readings(word):
    """Load, electric thirds, twice the weak projection and six times hypercharge."""
    return dict(load=sum(int(x != 0)+int(x == 6) for x in word),
                thirds=sum(CHARGE_THIRDS[x] for x in word),
                twice_t3=sum((0, 0, 0, 0, 1, -1, 0)[x] for x in word),
                six_y=sum((0, 2, 2, 2, -3, -3, -6)[x] for x in word))


@dataclass
class Launch:
    labels: dict
    flux: dict
    sign: int
    costs: tuple
    schedule: tuple

    def amplitude(self):
        return self.sign * exp(-1j*sum(self.costs)/108) / sqrt(2)


def preparation(left, right, vacancies):
    m = len(left)
    if (m not in CUSTODY or len(right) != m or not set(left+right) <= {0, 1}
            or sum(left) != m//2 or sum(right) != m//2 or left[0]+right[0] != 1):
        raise ValueError("Expected two half-filled binary arms with complementary center sites")
    mobile = dict(zip(A[:m]+B[:m], (L if x else (0 if vacancies else U) for x in left+right),
                      strict=True))
    colors = [s for row in A_BRANCH[:m]+B_BRANCH[:m] for s in row]
    labels = {s: i % 3 + 1 for i, s in enumerate(colors)}
    labels.update(mobile)
    labels.update({10: 6, 11: 0, CUSTODY[m]: 0})
    return labels


def launches(left, right, vacancies=True, matched=True):
    """Keep both weak alternatives unread within each signed collar."""
    left, right = tuple(left), tuple(right)
    initial = preparation(left, right, vacancies)
    m = len(left)
    edges = aperture(m)[0]
    start = transport(edges, initial)
    tail = A[:m]+(CUSTODY[m],)
    outward = list(zip(tail, tail[1:]))
    rows = {}
    terms = repair_terms(6, 0, start[10, 11])
    if len(terms) != 4:
        raise ValueError("Incomplete strict column")
    for term in terms:
        if (term.collar not in ((0, 2), (1, 2)) or {term.left, term.right} != {U, L}
                or Fraction(term.amplitude) != Fraction(1 if term.left == U else -1, 2)):
            raise ValueError("Unexpected strict collar or orientation")
        labels, flux = initial.copy(), start.copy()
        labels[10], labels[11], flux[10, 11] = term.left, term.right, term.flux
        if flux != transport(edges, labels):
            raise ValueError("The strict flux differs from the cuts")
        costs = [sum(x*x for x in flux.values())]
        # If 10 holds L, take U from 11. In the other history it starts at 10.
        # Keep this control coherent until the final 10 label clears it.
        control = labels[10] == L
        bridge = (10, 11) if control else None
        schedule = [bridge, *outward, *outward[-2::-1], bridge]
        if not vacancies:
            schedule = [None]*len(schedule) if matched else []
        for edge in schedule:
            if edge is not None:
                i, j = edge
                swap = swap_term(labels[i], labels[j], flux[edge])
                labels[i], labels[j], flux[edge] = swap.left, swap.right, swap.flux
                if flux != transport(edges, labels):
                    raise ValueError("The signed exchange disagrees with Gauss's law")
            costs.append(sum(x*x for x in flux.values()))
        if control != (labels[10] == L):
            raise ValueError("An unreturned control could mark the strict alternative")
        expected = initial.copy()
        expected[10], expected[11] = (L, 0) if control else (0, L)
        if vacancies:
            expected[CUSTODY[m]] = U
        else:
            expected[10], expected[11] = term.left, term.right
        if labels != expected or readings(list(labels.values())) != readings(list(initial.values())):
            raise ValueError("The loading path changed an unintended label or total current")
        switched = int(control != bool(left[0]))
        wanted = switched*(2*int(left[0])-1)*3
        if flux[10, 11] != wanted:
            raise ValueError("The central signed reading does not identify this arm")
        rows[term.collar[0], switched] = Launch(labels, flux, int(2*term.amplitude),
                                                tuple(costs), tuple(schedule))
    if any(rows[0, i] != rows[1, i] for i in range(2)):
        raise ValueError("A collar left additional information")
    x, y = rows[0, 0], rows[0, 1]
    if any(x.flux[e] != y.flux[e] for e in edges[1:]):
        raise ValueError("The switch also changed a noncentral field")
    return x, y


def load(left, right, vacancies=True):
    """Complex amplitudes of the neutral and switched fillings within either collar."""
    return tuple(x.amplitude() for x in launches(left, right, vacancies))


def central_minus(paths, waits):
    """Compare a full central exchange with a hold after a fixed field delay."""
    if not isinstance(waits, int) or waits < 0:
        raise ValueError("A field delay counts whole comparisons")
    overlap = 0j
    for source, target in (paths, paths[::-1]):
        write = swap_term(source.labels[10], source.labels[11], source.flux[10, 11])
        labels = {**source.labels, 10: write.left, 11: write.right}
        if labels != target.labels or {**source.flux, (10, 11): write.flux} != target.flux:
            raise ValueError("The terminal gate failed to align all matter and flux records")
        # The comparison step itself acts on identical outgoing words.
        delay = exp(-1j*waits*(source.costs[-1]-target.costs[-1])/108)
        overlap += target.amplitude().conjugate()*source.amplitude()*delay
    return (1-overlap.real)/2


def run():
    panels = []
    for m, words in WORDS.items():
        edges, inside, outside = aperture(m)
        starts = []
        for word in words:
            left = tuple(map(int, word))
            right = tuple(1-x for x in left)
            for vacancies in (True, False):
                paths = launches(left, right, vacancies)
                starts.append(dict(
                    word=word, vacancies=vacancies,
                    central_thirds=[p.flux[10, 11] for p in paths],
                    arm_a=[readings([p.labels[i] for i in A[:m]]) for p in paths],
                    arm_b=[readings([p.labels[i] for i in B[:m]]) for p in paths],
                    minus_after_0_and_19=[central_minus(paths, n) for n in (0, 19)],
                    energy_numerators=[p.costs for p in paths],
                    amplitudes=[[p.amplitude().real, p.amplitude().imag] for p in paths]))
        panels.append(dict(m=m, gates=edges, closed_chords=inside, closed_exits=outside,
                           launches=starts))
    return dict(journal_sha256=fork.JOURNAL_SHA, panels=panels)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
