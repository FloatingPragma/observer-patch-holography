"""Load alternating electric cuts from zero by actual booked currents on a tree."""

from cmath import exp
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
import json
from math import sqrt

import numpy as np
from scipy.linalg import expm

from ....electric import CHARGE_THIRDS as Q, repair_terms, swap_term
from . import alternating_source as fixed

U, L = 4, 5


def source(ends=False):
    """Mobile path and its branches. A vacancy run also opens a neutral store."""
    path, arms = fixed.terminated() if ends else fixed.source()
    i, extension = (0, 50) if ends else (1, 3737)
    arms = arms[:i]+(arms[i]+(extension,),)+arms[i+1:]
    fixed.shutters(path, arms)
    return path, arms


def transpose(route):
    outward = list(zip(route, route[1:]))
    return outward+outward[-2::-1]


@cache
def plan(ends=False, vacancies=False):
    path, arms = source(ends)
    a, b, c = path[:3]
    edges = list(fixed.links(path, arms))
    pins = dict.fromkeys(sum(arms, ()), U)
    stocks = {**pins, **dict.fromkeys(path, 0 if vacancies else U)}
    stocks[a], stocks[b] = (6, 0) if ends else (0, 6)
    custody = []
    closed = fixed.shutters(path, arms)
    if vacancies:
        x, y = (13, 5) if ends else (2682, 2685)
        edges.extend([(a, x), (x, y)])
        # Check the added arm and recompute all closures at its two owners.
        w = fixed.archive()
        for i, j in edges[-2:]:
            if j in stocks or j not in w["peers"][i, w["enrolled"][i]]:
                raise ValueError("The custody connection is unavailable")
            stocks[j] = 0
        if ends:
            stocks[x] = U
            custody = transpose((a, x, y))
        else:
            stocks[c] = U
            custody = [(a, x)]+transpose((c, b, a, x, y))
        keep = {tuple(sorted(e)) for e in edges}
        extra = {tuple(sorted((i, int(j)))) for i in stocks
                 for j in w["peers"][i, w["enrolled"][i]]}-keep
        internal = {e for e in extra if set(e) <= stocks.keys()}
        closed = tuple(sorted(internal)), tuple(sorted(extra-internal))

    # Each delivery exchanges a single colour or lower with an upper.
    move = []
    if ends:
        stocks[arms[1][0]] = L
        move.append((arms[1][0], arms[0][0]))
        donors = (*arms[0][1:], *(arms[i][0] for i in (2, 4, 6)), *arms[-1])
        targets = (arms[1][1], arms[3][0], arms[5][0], *arms[7])
    else:
        donors = (*arms[1], *(side[0] for side in arms[2:-1:2]))
        targets = (arms[0][0], *(side[0] for side in arms[3:-1:2]), *arms[-1])
    for n, (i, j) in enumerate(zip(donors, targets, strict=True)):
        stocks[i] = n % 3+1
        move.append((i, j))

    if [(i, j) for i, j in edges if {stocks[i], stocks[j]} == {0, 6}] != [(a, b)]:
        raise ValueError("The entrance must be the sole strict comparison")
    # Unique tree paths, cancelling the common prefix.
    roots = {a: (a,)}
    for i, j in edges:
        roots[j] = roots[i]+(j,)
    deliveries = []
    for i, j in move:
        left, right = roots[i], roots[j]
        p = next(k for k in range(min(len(left), len(right))) if left[k] != right[k])
        deliveries += transpose(left[p-1:][::-1]+right[p:])
    return tuple(edges), closed, stocks, tuple(custody), tuple(deliveries)


def cuts(edges, initial, now):
    """Solve divergence equal to charge CHANGE at each owner."""
    q = {s: Q[label]-Q[initial[s]] for s, label in now.items()}
    f = {}
    for i, j in reversed(edges):
        f[i, j] = -q[j]
        q[i] += q[j]
    if q[edges[0][0]]:
        raise ValueError("An exchange changed total electric charge")
    return f


@dataclass
class Launch:
    labels: dict
    flux: dict
    steps: tuple
    sign: int

    def amplitude(self):
        return self.sign*exp(-1j*sum(row[-1] for row in self.steps)/108)/sqrt(2)


@cache
def launches(ends=False, vacancies=False, corrected=True):
    """Replay all four strict terms. A step records seam, incoming, outgoing and sum E²."""
    edges, _, start, custody, deliveries = plan(ends, vacancies)
    a, b = edges[0]
    origins = {}
    for t in repair_terms(start[a], start[b], 0):
        k = int(t.right == L)
        if ({t.left, t.right} != {U, L} or Fraction(t.amplitude) != Fraction(2*k-1, 2)
                or t.collar not in ((0, 2 if ends else -2), (1, 2 if ends else -2))):
            raise ValueError("Unexpected strict service")
        word, f = start.copy(), dict.fromkeys(edges, 0)
        bridge = None if k else (a, b)
        steps = []
        gates = deliveries if corrected else (None,)*len(deliveries)
        for n, edge in enumerate(((a, b), bridge, *custody, *gates, bridge)):
            record = None
            if edge:
                i, j = edge
                forward = edge in f
                prior = f[i, j] if forward else -f[j, i]
                write = t if not n else swap_term(word[i], word[j], prior)
                word[i], word[j] = write.left, write.right
                if forward:
                    f[i, j] = write.flux
                else:
                    f[j, i] = -write.flux
                record = (i, j, prior, write.flux)
            if f != cuts(edges, start, word):
                raise ValueError("A write failed the charge-change test")
            steps.append((record, sum(x*x for x in f.values())))
        if (word[a], word[b]) != ((0 if vacancies else U, L) if k
                                  else (L, 0 if vacancies else U)):
            raise ValueError("The entrance cannot clear its alignment control")
        origins[t.collar[0], k] = Launch(word, f, tuple(steps), 2*k-1)
    if len(origins) != 4 or any(origins[0, k] != origins[1, k] for k in (0, 1)):
        raise ValueError("The two collars must supply the same pair of launches")
    return origins[0, 0], origins[0, 1]


def load(ends=False, vacancies=False, corrected=True):
    return tuple(x.amplitude() for x in launches(ends, vacancies, corrected))


def sharp(ends=False, vacancies=False, target=0):
    """Keep both sharp results, returning the last hold or exchange record for each."""
    if target not in (0, 1):
        raise ValueError("Choose either entrance owner")
    a, b = source(ends)[0][:2]
    pair = launches(ends, vacancies)
    records = []
    for k, launch in enumerate(pair):
        word, f = launch.labels.copy(), launch.flux.copy()
        if k != target:
            t = swap_term(word[a], word[b], f[a, b])
            word[a], word[b], f[a, b] = t.left, t.right, t.flux
        if (word, f) != (pair[target].labels, pair[target].flux):
            raise ValueError("Sharp feedforward failed to align all labels and fields")
        records.append((k, k != target, f[a, b], sum(x*x for x in f.values())))
    return tuple(records)


@cache
def squares(ends=False, vacancies=False, corrected=True):
    """Check all mobile cuts and the constant offset from the preloaded control."""
    path, arms = source(ends)
    edges, _, initial, _, _ = plan(ends, vacancies)
    left, right = launches(ends, vacancies, corrected)
    word, f = left.labels.copy(), left.flux.copy()
    d = int(not ends)
    expected, prefix, reference = fixed.verify(*(fixed.terminated() if ends else fixed.source()))
    for i, arm in enumerate(arms):
        delta = sum(Q[word[x]]-Q[initial[x]] for x in arm)
        if delta != (expected[i]-3*int(i == d) if corrected else 0):
            raise ValueError("A fixed branch returned the wrong charge")
    result = []
    for k, i in enumerate(path):
        if k == 1 and (word != right.labels or f != right.flux):
            raise ValueError("A sharp correction would leave a different field or stock")
        if f != cuts(edges, initial, word):
            raise ValueError("The released field disagrees with charge changes")
        if corrected and any(f[edges[n]] != x-3*int(k <= n) for n, x in enumerate(prefix)):
            raise ValueError("The path does not reproduce the alternating field")
        result.append(sum(x*x for x in f.values()))
        if word[i] != L:
            raise ValueError("The charged stock failed to arrive")
        if k+1 < len(path):
            j = path[k+1]
            t = swap_term(word[i], word[j], f[i, j])
            if t.left != (0 if vacancies else U) or t.flux-f[i, j] != 3:
                raise ValueError("The mobile charge or load changed")
            word[i], word[j], f[i, j] = t.left, t.right, t.flux
    if corrected:
        if len({x-y for x, y in zip(result, reference, strict=True)}) != 1:
            raise ValueError("The relative electric spectrum changed")
    elif result != [9*abs(k-d) for k in range(len(path))]:
        raise ValueError("The zero-return control changed")
    return tuple(result)


def interior(values, extra):
    """Release at unit gain for three neutral-hand exposures, starting at owner zero of the path."""
    n = len(values)
    slopes = np.diff(np.eye(n), axis=0)
    h = slopes.T@slopes/2+np.diag(np.array(values)/36+extra)
    return float(np.linalg.norm(expm(-1j*h)[1:-1, 0])**2)


def report(ends=False, vacancies=False):
    path, arms = source(ends)
    edges, closed, start, _, _ = plan(ends, vacancies)
    launches_data = launches(ends, vacancies)
    values = squares(ends, vacancies)
    reference = fixed.verify(*(fixed.terminated() if ends else fixed.source()))[2]
    extra = [0 if not vacancies else (8 if k in (0, len(path)-1) else 16)
             for k in range(len(path))]
    x, y = load(ends, vacancies)
    return dict(path=path, arms=arms, active=edges, closed_chords=closed[0], closed_exits=closed[1],
                initial=start, strict_weight_per_term="1/4", steps=[x.steps for x in launches_data],
                launch=[[x.real, x.imag] for x in load(ends, vacancies)], squares=values,
                sharp_targets=[sharp(ends, vacancies, k) for k in (0, 1)],
                control=squares(ends, vacancies, False), offset=str(Fraction(values[0]-reference[0], 36)),
                contrast=extra, p_minus=abs(x-y)**2/2,
                p_inside_without_contrast=interior(values, 0),
                p_inside_with_contrast=interior(values, extra))


if __name__ == "__main__":
    print(json.dumps(dict(journal_sha256=fixed.fork.JOURNAL_SHA,
                          panels=[report(e, v) for e in (False, True) for v in (False, True)]),
                     indent=2, allow_nan=False))
