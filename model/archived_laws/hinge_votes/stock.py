"""What can remain outside a complete journal prefix at a measured total?"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import comb

import networkx as nx
import numpy as np

from ..hinge import law
from ..hinge.screen import Screen
from . import cut, journal, native_hand as hand, prepare
from .interface_trial import require


def counts(n5, n6, budget, parity):
    """Assignments of the unseen corner bits at fixed remaining square."""
    result = 0
    for i in range(n5 + 1):
        j, r = divmod(budget - 5 * i, 6)
        if r == 0 and 0 <= j <= n6 and (i + j) % 2 == parity:
            result += comb(n5, i) * comb(n6, j)
    return result


def corners(s):
    return [int(n) for n in np.bincount(s.homes.ravel())]


def distance(s, h):
    graph = nx.from_dict_of_lists(dict(enumerate(s.across.tolist())))
    return nx.single_source_shortest_path_length(graph, h)


def region(s, homes):
    """These homes get all bits at the corners of themselves and their neighbours."""
    near = set(homes)
    for h in homes:
        near.update(map(int, s.across[h]))
    return near, {int(v) for h in near for v in s.homes[h]}


def extend(s, page, known):
    for _, h, words in page.arrivals:
        for k, j in enumerate(s.across[h]):
            # Incoming slots share two vertices. The third comes from
            # the sender's other vertex. No access to its opening.
            t = s.back[h, k]
            for i, v in enumerate(s.homes[h]):
                if i == (k + 2) % 3:
                    v = s.homes[j, (t + 2) % 3]
                bit = abs(words[3 * i + k]) - 2
                require(bit in (0, 1) and known.setdefault(int(v), bit) == bit)


def remaining(degree, total, known):
    free = Counter(degree[v] for v in range(len(degree)) if v not in known)
    budget = total - sum(degree[v] * b for v, b in known.items())
    return free[5], free[6], budget, sum(known.values()) % 2


def forecast(degree, total, known, visible):
    args = remaining(degree, total, known)
    denominator = counts(*args)
    if not denominator:
        raise ValueError("No compatible completion")
    prediction = {}
    for v in visible - known.keys():
        fav = counts(*remaining(degree, total, {**known, v: 1}))
        prediction[v] = Fraction(fav, denominator)
    return prediction


def signing(s, seed):
    pilot = journal.settle(s, law.opening(s, seed))
    return -np.sign(np.array(cut.reports(pilot))[:, :3]).astype(np.int8)


def pair(s, signs, a, b, reverse=False):
    marks = np.zeros(s.n_corners, dtype=bool)
    marks[[a, b]] = True
    op = prepare.prescribe(s, signs, marks)
    books = journal.settle(s, op, reverse=reverse)
    first = cut.reports(books)
    require(np.array_equal(-np.sign(np.array(first)[:, :3]), signs))
    total = sum(cut.launch(x) for x in first)
    require(total == 60 * s.n_homes + 25 * (10 if s.level == 0 else 12))
    return books


def population(level):
    s = Screen(level)
    seed = 14170960 + level
    signs = signing(s, seed)
    degree = corners(s)
    valence = 5 if level == 0 else 6
    total = 2 * valence
    sites = [v for v, d in enumerate(degree) if d == valence]
    dist = distance(s, 0)
    panels = [
        region(s, {g for g, v in dist.items() if v <= k})[1]
        for k in range(max(dist.values()) + 1)
    ]
    rows = [{} for _ in panels]
    bins = Counter()
    hits = Counter()
    sha = sha256()
    for a, b in combinations(sites, 2):
        books = pair(s, signs, a, b)
        sha.update(bytes.fromhex(cut.digest(books)))
        known = {}
        history = []
        for k, visible in enumerate(panels):
            # Predict before opening the new page. Version zero is the
            # unconditional forecast on the public fixed-total sector.
            prediction = forecast(degree, total, known, visible)
            p = books[0][k]
            extend(s, p, known)
            require(known.keys() == visible)
            for v, prob in prediction.items():
                bins[prob] += 1
                hits[prob] += known[v]
            history.append(p)
            mult = counts(*remaining(degree, total, known))
            samples = rows[k].setdefault(tuple(history), [mult, 0])
            require(samples[0] == mult)
            samples[1] += 1
        require({v for v, x in known.items() if x} == {a, b})
    require(sum(bins.values()) == comb(len(sites), 2) * s.n_corners)
    require(all(hits[q] == q * bins[q] for q in bins))
    require(all(m == n for r in rows for m, n in r.values()))
    return dict(
        level=level,
        seed=seed,
        atlas=hand.ports(s)[0],
        pairs=comb(len(sites), 2),
        prefix_counts=[len(r) for r in rows],
        chances=[[str(q), bins[q], hits[q]] for q in sorted(bins)],
        sha256=sha.hexdigest(),
    )


def transfer():
    s = Screen(2)
    seed = 14170962
    signs = signing(s, seed)
    home = 15
    radius = 5
    dist = distance(s, home)
    inside = {h for h, r in dist.items() if r <= radius}
    near, visible = region(s, inside)
    degree = corners(s)
    ranges = {
        v: sorted(dist[int(h)] for h in np.where(s.homes == v)[0])
        for v, d in enumerate(degree)
        if d == 6
    }
    deep = [v for v, r in ranges.items() if max(r) <= radius]
    centre = min(deep, key=lambda v: sum(ranges[v]))
    rim = max(deep, key=lambda v: sum(ranges[v]))
    edge = min(v for v, r in ranges.items() if v in visible and min(r) > radius)
    hidden = [v for v in ranges if v not in visible]
    far, other = sorted(hidden, key=lambda v: -min(ranges[v]))[:2]
    choices = {
        "hidden": (far, other),
        "centre": (centre, other),
        "rim": (rim, other),
        "edge": (edge, other),
        "both": (centre, rim),
    }
    rows = {}
    control = None
    for name, (a, b) in choices.items():
        books = pair(s, signs, a, b)
        require(books == pair(s, signs, a, b, True))
        if control is None:
            control = books
        for x, y in zip(control, books, strict=True):
            require([p.dial for p in x] == [p.dial for p in y])
        known = {}
        for p in books[home][: radius + 1]:
            extend(s, p, known)
        require(known.keys() == visible)
        require({v for v, x in known.items() if x} == {a, b} & visible)
        residual = counts(*remaining(degree, 12, known))
        require(residual == comb(len(hidden), 2 - sum(known.values())))
        first = cut.reports(books)
        changes = {h: cut.launch(first[h]) - 60 for h in sorted(inside)}
        waves = [
            i
            for i, (x, y) in enumerate(zip(control[home], books[home], strict=True))
            if x.wave != y.wave
        ]
        rows[name] = dict(
            marks=[a, b],
            unseen_choices=residual,
            inside_square=sum(changes.values()),
            first_moment=sum(dist[h] * x for h, x in changes.items()),
            changed_wave=waves[:1],
            sha256=cut.digest(books),
        )
    return dict(
        level=2,
        seed=seed,
        atlas=hand.ports(s)[0],
        receiver=home,
        version=radius,
        homes=len(inside),
        visible_corners=len(visible),
        unseen_six=len(hidden),
        sign_bits_left=s.n_homes - len(near),
        distances={str(v): ranges[v] for v in (centre, rim, edge, far, other)},
        placements=rows,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(populations=[population(i) for i in (0, 1)], transfer=transfer()),
            indent=2,
        )
    )
