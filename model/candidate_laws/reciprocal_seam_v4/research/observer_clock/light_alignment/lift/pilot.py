"""Predict the closed word from two separate local sets of pulse records."""

import json

import numpy as np

from ..bearings import clock
from . import paths, turn


def tables(book, fixture):
    edges = sorted(k for k in book.vectors if k[0] < k[1])
    links = [book.links[k] for k in edges]
    zero, first, _ = clock.filtered(clock.pulses(fixture, links))
    for contact in book.tips:
        known = [i for i, edge in enumerate(edges) if set(contact).intersection(edge)]
        shape, _ = clock.decode(zero, first, known, list(range(len(edges))), 3)
        if np.linalg.norm(shape @ shape.T-zero) > 1e-10:
            raise ValueError("Unresolved rotation table")
        # Each line is unoriented. Overall reflection of the chart is admissible.
        yield {pair: v for (i, j), v in zip(edges, shape, strict=True)
               for pair in ((i, j), (j, i))}


def predict(book, vectors):
    out = []
    for nested in (False, True):
        copies = turn.choose(vectors, book.routes[0][0], nested)
        banks = []
        for routes in book.routes:
            a, b = routes[0]
            if nested:
                a, b = paths.track(a, b)[0], a
            t = turn.predict(turn.rotate(vectors, a), turn.rotate(vectors, b))
            own = turn.choose(vectors, routes[0], nested)
            banks.append(dict(single=t, copies=copies, own=own,
                              transfer=(1-turn.repeat(t, copies))/2,
                              local=(1-turn.repeat(t, own))/2))
        out.append(banks)
    return out


if __name__ == "__main__":
    chart, data = paths.prepare()
    print(json.dumps([predict(chart, v) for v in tables(chart, data)], indent=2, allow_nan=False))
