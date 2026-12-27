"""Cross-check two independent detector panels against complete Janus runs."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from .. import law, network
from ..fields.readings import decode
from . import patches
from .splits import decompose, words

L = (17, 25, 37, 46, 50, 62)
R = (14, 30, 34, 41, 53, 57)
TRIALS = ([(i, None) for i in range(44110000, 44110016)]
          + [(i, s) for i in (44111000, 44111001) for s in (L, R)]
          + [(44111002, (0, 6)), (44111002, (1, 4))])


def calibrate():
    _, logs, _, _ = law.run(1, law.opening(80, 2012), order=2)
    graph = decode([logs[0][-1][i] for i in range(80)])
    design = patches.shells(graph)
    labels = words(80, decompose(graph), 1)
    group = Counter(labels)
    rings = np.equal.outer([v for v in group if group[v] == 5], labels).astype(int)
    return graph, design, rings


def measure(seed, roster):
    start = law.opening(80, seed)
    if roster is not None:
        start = tuple((network.pole(offers[0][0], -1 if h in roster else 1), offers)
                      for h, (_, offers) in enumerate(start))
    pages, logs, _, _ = law.run(1, start, order=2)

    def totals(log):
        prior = set()
        for book in log:
            yield sum(book[j][0][0].w < 0 for j in book.keys() - prior)
            prior = book.keys()

    counts = [list(totals(log)) for log in logs]
    fresh = logs[0][5].keys() - logs[0][4].keys()
    inward = fresh & logs[4][4].keys()
    bit = sum(logs[0][5][i][0][0].w < 0 for i in inward) % 2
    return [seed, network.digest(pages, logs), counts, bit]


def reconstruct(design, panel, inverses, reports):
    predictions = []
    for group, inverse in inverses:
        visible = {h: reports[h] for h in group}
        field = patches.solve(group, inverse, visible)
        assert np.max(field) <= 1
        predictions.append(field)
    assert len(predictions) == 45 and all(np.array_equal(predictions[0], v)
                                          for v in predictions)
    for h in panel:
        altered = dict(reports)
        altered[h] = [80-x for x in reports[h]]
        recovered, bad = patches.correct(design, panel, inverses, altered)
        assert bad == (h,) and np.array_equal(recovered, predictions[0])
    return predictions[0]


def verify(records):
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay checks")
    _, design, rings = calibrate()
    panels = [(panel, list(patches.panel_inverses(design, panel))) for panel in patches.PANELS]
    systems = [patches.local_system(design, h) for h in (0, 3)]
    bearing = design[0, 5]*design[4, 4]
    assert set(np.flatnonzero(bearing)) == {27, 40, 41, 44}
    pooled = []
    for (seed, roster), (index, _, counts, bit) in zip(TRIALS, records, strict=True):
        assert seed == index
        if roster is None:
            # Give each panel only its own reports. Never reveal the other
            # 60 listeners or the last two collections to either decoder.
            first, second = [reconstruct(design, panel, inverses,
                                         {h: counts[h][:10] for h in panel})
                             for panel, inverses in panels]
            assert np.array_equal(first, second)
            predicted = design @ first
        else:
            local, limited = [patches.local_candidates(
                design, system, [counts[i][:10] for i in system[0]]) for system in systems]
            assert len(local) == 1
            if roster in (L, R):
                assert len(limited) == 2 and bit == int(roster == R)
            field = patches.select(limited, bearing, bit)
            assert np.array_equal(field, local[0])
            assert set(np.flatnonzero(field)) == set(roster)
            predicted = design @ field
        assert np.array_equal(predicted, counts)
        pooled.append(rings @ counts)

    for i in (16, 18):
        for h in systems[1][0]:
            assert records[i][2][h] == records[i+1][2][h]
        assert np.array_equal(pooled[i], pooled[i+1])
    assert np.array_equal(pooled[-2][:, :3], pooled[-1][:, :3])
    assert np.abs(pooled[-2][:, 3] - pooled[-1][:, 3]).sum() == 4
    return sha256(b"".join((json.dumps(row, separators=(",", ":")) + "\n").encode()
                           for row in records)).hexdigest()


if __name__ == "__main__":
    data = [json.loads(line) for line in Path(sys.argv[1]).read_text().splitlines()]
    result = verify(data)
    for inputs, row in zip(TRIALS, data, strict=True):
        if measure(*inputs) != row:
            raise ValueError(f"Different journal for {row[0]}")
    print("22 complete Janus runs agree", result)
