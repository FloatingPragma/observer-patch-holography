"""Audit an atlas and local event order inferred from signed, unordered waves."""

from collections import Counter
import json
from random import Random

import networkx as nx
import numpy as np

from ..hinge import law
from ..hinge.screen import Screen
from . import contact_map as cm, cut, journal, kernel, native_hand, prepare, rim, stock
from .interface_trial import require


def rotate(w, offset):
    return tuple(
        w[3 * ((i + offset) % 3) + (k + offset) % 3] for i in range(3) for k in range(3)
    )


def hide(books, missing, seed):
    rng = Random(seed)
    names = list(range(len(books)))
    rng.shuffle(names)
    offsets = [rng.randrange(3) for h in names]
    order = []
    data = []
    for h, k in zip(names, offsets, strict=True):
        times = [t for t in range(len(books[h])) if t != missing]
        rng.shuffle(times)
        order.append(times)
        data.append([rotate(books[h][t].wave, k) for t in times])
    return data, (names, offsets, order)


def identify(pages, bits):
    edges, first, counts = cm.candidates(pages, bits)
    result = dict(
        launch_unique=counts[1], second_unique=sum(len(x) == 1 for x in edges.values())
    )
    cm.prune(pages, first, edges)
    result["unresolved"] = sum(len(x) != 1 for x in edges.values())
    if result["unresolved"]:
        return result, edges, None
    atlas = {key: next(iter(d)) for key, d in edges.items()}
    classes, wave = cm.forecast(first, atlas)
    answers = [cm.locate(p, w, bits) for p, w in zip(pages, wave, strict=True)]
    return result, edges, (atlas, classes, answers, first, wave)


def score(s, measured, key, missing, books, stopped):
    atlas, classes, answers, first, wave = measured
    names, offsets, order = key
    for (a, i), (b, j) in atlas.items():
        h, k = names[a], (i + offsets[a]) % 3
        require((names[b], (j + offsets[b]) % 3) == (s.across[h, k], s.back[h, k]))
    # No native corner labels are visible to the reader.
    corners = [
        {int(s.homes[names[a], (i + offsets[a]) % 3]) for a, i in group}
        for group in classes
    ]
    require(len(corners) == s.n_corners and all(len(c) == 1 for c in corners))
    graph = nx.Graph((a, b) for (a, i), (b, j) in atlas.items())
    phases = native_hand.table(len(names))
    for a, (indices, absent, guess) in enumerate(answers):
        h = names[a]
        require(indices == order[a] and absent == missing)
        require(guess == rotate(books[h][absent].wave, offsets[a]))
        dist = nx.single_source_shortest_path_length(graph, a)
        charge = Counter()
        for b, t in dist.items():
            if t:
                charge[t] += journal.tag(first[b])
        signed = 0
        for t, (pred, page, control) in enumerate(
            zip(wave[a], books[h], stopped[h], strict=True)
        ):
            signed += charge[t]
            require(pred == rotate(page.wave, offsets[a]) and page.wave == control.wave)
            require(page.dial == phases[t + signed] and control.dial == phases[signed])
        require(books[h][missing].dial != stopped[h][missing].dial)


def triplet(books):
    # Score the three-position classifier on all later readings too.
    front = rim.short_table(9)
    launch = {tuple((2 + (x >> j) % 2) << 9 for j in range(3)) for x in range(8)}
    require(not launch.intersection(front))
    imitators = Counter()
    for b in books:
        for i, p in enumerate(b):
            for k in range(3):
                w = rim.read(p.wave, k, 9)
                label = 0 if w in launch else 1 if w in front else 2
                if i < 3:
                    require(i == label)
                elif label != 2:
                    imitators[label] += 1
    return [imitators[0], imitators[1]]


def trial(level, seed, pair=None):
    s = Screen(level)
    if pair:
        marks = np.zeros(s.n_corners, dtype=bool)
        marks[list(pair)] = True
        op = prepare.prescribe(s, stock.signing(s, seed), marks)
    else:
        op = law.opening(s, seed)
    books = journal.settle(s, op)
    missing = 6 if level else 3
    data, key = hide(books, missing, seed + 100)
    forecasts = {}
    for bits in (4, 8):
        pages = [[cm.measured(w, bits) for w in p] for p in data]
        forecasts[str(bits)] = identify(pages, bits)
    stopped = journal.settle(s, op, reverse=True, tick=False)
    for _, edges, answer in forecasts.values():
        names, offsets, _ = key
        index = {h: a for a, h in enumerate(names)}
        for (a, k), partners in edges.items():
            h, i = names[a], (k + offsets[a]) % 3
            b = index[s.across[h, i]]
            require((b, (s.back[h, i] - offsets[b]) % 3) in partners)
        if answer is not None:
            score(s, answer, key, missing, books, stopped)
    replay = kernel.independent(s, op, 0, journal.UNIT)
    for i in range(max(map(len, books))):
        x = next(replay)
        for h, b in enumerate(books):
            if i < len(b):
                require(tuple(x[h, :, :3].flat) == b[i].wave)
    return dict(
        level=level,
        seed=seed,
        marks=pair,
        atlas=native_hand.ports(s)[0],
        pages=sum(map(len, books)),
        missing=missing,
        sha256=cut.digest(books),
        stopped_sha256=cut.digest(stopped),
        imitations=triplet(books),
        bits={k: v[0] for k, v in forecasts.items()},
    )


def survey():
    return [
        trial(0, 14171210),
        trial(1, 14171211),
        *[trial(2, k) for k in (14171200, 14171201, 14171202)],
        trial(2, 14171203, [14, 56]),
    ]


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
