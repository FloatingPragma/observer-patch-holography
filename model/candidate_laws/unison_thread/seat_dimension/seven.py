"""Check the complement obstruction using only registered sharp detector events."""

import json
import numpy as np

from . import signed as s
from .. import law

EXTRA = {"1963001": (35, 388), "1973001": (26, 1003)}


def possible(key):
    # Exploratory extension. Consider every seventh sharp reading once.
    from ..clock_past import mixed

    h, t, y = s.clock.read(key)
    events, rel = mixed.panel(h, dict(sign=y, labels=t["lab"]), "contacts")
    indices = [events.index(a) for a in s.SOURCES[key]]
    m = rel | rel.T
    base = m[indices].T @ (1 << np.arange(6))
    base[indices] = 64
    present = np.zeros((len(events), 128), bool)
    for i in range(64):
        rows = np.flatnonzero(base == i)
        if not len(rows):
            continue
        visible = m[rows]
        present[:, i + 64] = visible.any(0)
        # A seventh anchor cannot query itself in either direction.
        visible[np.arange(len(rows)), rows] = True
        present[:, i] = (~visible).any(0)
    keep = (present | present[:, ::-1]).all(1)
    keep[indices] = False
    return [events[i] for i in np.flatnonzero(keep)]


def report(key):
    h, tape, y = s.clock.read(key)
    labs = tape["lab"]
    points = s.SOURCES[key] + [EXTRA[key]]
    measured = law.trigger(
        s.clock.sphere._codes(h).reshape(len(h["faces"]), len(y), 3)
    ).T
    np.testing.assert_array_equal(measured, y != 0)
    for t, j in points:
        if not measured[t - 1, j]:
            raise ValueError("wrong anchor")
        measured[t - 1, j] = False
    masks = s.census(h, labs, points)
    queries = np.argwhere(measured)
    values = masks[measured].astype(int)
    pairs = np.minimum(values, 127 - values)
    counts = np.bincount(pairs, minlength=64)
    if counts.min() == 0:
        raise ValueError("incomplete complement certificate")
    # Choose a representative of each pair without consulting its polarity.
    cases = []
    for i in range(64):
        idx = np.flatnonzero(pairs == i)[0]
        t, j = queries[idx]
        cases.append(
            [i, int(values[idx]), int(t + 1), int(j), int(y[t, j]), int(counts[i])]
        )
    ids = np.array([t for t, j in points])
    omit = np.isin(queries[:, 0] + 1, ids)
    return dict(
        anchors=[[t, j, int(y[t - 1, j])] for t, j in points],
        queries=len(queries),
        masks=len(np.unique(values)),
        pairs=len(counts),
        earlier_pairs=len(np.unique(pairs[queries[:, 0] + 1 < ids.min()])),
        later_pairs=len(np.unique(pairs[queries[:, 0] + 1 > ids.max()])),
        missing_without_anchor_labels=sorted(
            set(range(64)) - set(np.unique(pairs[~omit]).tolist())
        ),
        columns=["pair", "mask", "label", "home", "sign", "pair_count"],
        witnesses=cases,
    )


if __name__ == "__main__":
    import sys

    if "--search" in sys.argv:
        for key in EXTRA:
            print(key, possible(key))
    else:
        print(json.dumps({k: report(k) for k in EXTRA}, indent=1))
