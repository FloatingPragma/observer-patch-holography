"""An entropy variation invisible to all receivers on shorter prefixes."""

from collections import Counter
from itertools import combinations
import json

import networkx as nx
import numpy as np

from ..hinge.screen import Screen
from . import cut, stock
from .interface_trial import require


def choose(s, home, version):
    graph = nx.from_dict_of_lists(dict(enumerate(s.across.tolist())))
    rows = dict(nx.all_pairs_shortest_path_length(graph))
    dist = np.array([[rows[i][j] for j in range(s.n_homes)] for i in range(s.n_homes)])
    origins = {
        v: np.where(s.homes == v)[0] for v, d in enumerate(stock.corners(s)) if d == 6
    }
    first = {
        v: np.maximum(0, dist[:, cells].min(axis=1) - 1) for v, cells in origins.items()
    }
    seen = [v for v in first if first[v][home] <= version]
    hidden = [v for v in first if first[v][home] > version]
    for k in range(version, 0, -1):
        # Any observer seeing both members of an affected pair could
        # distinguish a coincidence. Exclude all such earlier observations.
        masks = {
            v: int.from_bytes(np.packbits(r < k).tobytes(), "big")
            for v, r in first.items()
        }
        for a, b in combinations(seen, 2):
            if masks[a] & masks[b]:
                continue
            for c in hidden:
                if masks[b] & masks[c]:
                    continue
                for d in hidden:
                    if not (masks[c] | masks[a]) & masks[d]:
                        return (a, b, c, d), k, [int(min(origins[j])) for j in [c, d]]
    raise ValueError("No matching preparations")


def compare(s, seed, quad, k, readers):
    signs = stock.signing(s, seed)
    a, b, c, d = quad
    pairs = [(a, b), (c, d), (a, d), (b, c)]
    books = [
        stock.pair(s, signs, x, y, reverse=i % 2 == 1) for i, (x, y) in enumerate(pairs)
    ]
    all_dials = [[tuple(p.dial for p in book) for book in run] for run in books]
    require(all(x == all_dials[0] for x in all_dials))
    distinguished = []
    for h in range(s.n_homes):

        def equal(length):
            samples = [run[h][:length] for run in books]
            return Counter(samples[:2]) == Counter(samples[2:])

        require(equal(k))
        if not equal(k + 1):
            distinguished.append(h)
    require(distinguished)
    outer = []
    inner = []
    degree = stock.corners(s)
    for run in books:
        guesses = []
        for h, v in zip(readers, (c, d), strict=True):
            i = list(s.homes[h]).index(v)
            words = run[h][0].arrivals[0][2]
            guesses.append(abs(words[4 * i]) - 2)
        outer.append(guesses)
        marks = {}
        for page in run[15][:6]:
            stock.extend(s, page, marks)
        inner.append(stock.counts(*stock.remaining(degree, 12, marks)))
    require(outer == [[0, 0], [1, 1], [0, 1], [1, 0]])
    require(inner == [1, 5778, 108, 108])
    return dict(
        seed=seed,
        first_differences=distinguished,
        exterior=outer,
        choices=inner,
        sha256=[cut.digest(run) for run in books],
    )


def trial():
    s = Screen(2)
    quad, k, readers = choose(s, 15, 5)
    return dict(
        marks=quad,
        readers=readers,
        first_possible=k,
        releases=[compare(s, seed, quad, k, readers) for seed in (14170962, 14170972)],
    )


if __name__ == "__main__":
    print(json.dumps(trial(), indent=2))
