"""First visible changes after exact cancellation in the fixed comparison."""

import numpy as np
from flint import fmpq as Q
from ..hinge.packet_clock.field import unfold
from .blind import ideal


def series(screen, centre, chart, ordinary, source):
    # Change frame at the source. The launch difference is -4 there only.
    dist = {int(i): row[-1] for i, row in chart.items() if row[-1] <= 9}
    q = {i: -4 if i == source else 0 for i in dist}
    m = {i: 5 * v for i, v in q.items()}
    w = {i: [v] * 3 for i, v in q.items()}
    prev = None
    for t in range(1, 10):
        local = {}
        words = {}
        for i, d in dist.items():
            if d > 9 - t:
                continue
            taps = [int(b / 2) for b in ordinary[i][0]]
            r = sum(b * m[j] for b, j in zip(taps, screen.across[i], strict=True))
            local[i] = r if prev is None else 25 * prev[i] + 2 * r
            words[i] = [
                b * (2 * m[j] - 5 * w[j][screen.back[i, k]])
                for k, (b, j) in enumerate(zip(taps, screen.across[i], strict=True))
            ]
        prev, m, w = m, local, words
        if t >= 3:
            yield t, ordinary[centre][t - 1] + Q(1, 5**t) * np.array(
                w[centre], dtype=object
            )


def extend(table, screen, centre, turn):
    chart = unfold(screen, centre, 10, origin=(0, 0, 0, turn))
    ordinary = ideal(screen, chart)
    result = table.copy()
    for (d, name, source), (x, _) in table.items():
        if name != "fixed" or not np.array_equal(x, ordinary[centre][d - 1]):
            continue
        for t, words in series(screen, centre, chart, ordinary, source):
            if t <= d and not np.array_equal(words, ordinary[centre][t - 1]):
                raise ValueError("Earlier arrival or nonzero front")
            if t > d and not np.array_equal(words, ordinary[centre][t - 1]):
                result[t, name, source] = words, Q(0)
                break
    return result
