"""A live bidirectional clock check that preserves the pooled central input."""

from fractions import Fraction as F
from itertools import product
import json
from math import comb
from pathlib import Path

import numpy as np

from ..row_26 import central_record as source, six_radii as s

OUT = Path(__file__).with_suffix(".json")
FLAGS = list(product(range(2), repeat=6))
DIRECTIONS = [(j, j + 1) for j in range(5)] + [(j + 1, j) for j in range(5)]
BLOCK = 64
REPETITIONS = 5
WINDOW = BLOCK * REPETITIONS
SPAN = 2**20
T = F(1, 128)


def layer(start, missing=None):
    """Count fair exchange choices. Omit a specified directed crossing."""
    out = np.zeros((64, 64), dtype=int)
    links = range(start, 5, 2)
    for i, w in enumerate(FLAGS):
        for bits in product((0, 1), repeat=len(links)):
            v = list(w)
            for j, exchange in zip(links, bits, strict=True):
                if exchange:
                    v[j], v[j + 1] = v[j + 1], v[j]
            if missing:
                a, b = missing
                if min(a, b) in links and (w[a], w[b], v[a], v[b]) == (0, 1, 1, 0):
                    continue
            out[i, FLAGS.index(tuple(v))] += 1
    return out


def max_miss(direction):
    """Worst starting pattern at fixed count of 3s, after one block."""
    steps = layer(0, direction) @ layer(1, direction)
    counts = np.ones(64, dtype=object)
    for _ in range(BLOCK):
        counts = steps @ counts
    assert counts[0] == counts[-1] == 32**BLOCK
    return [
        F(max(counts[i] for i, w in enumerate(FLAGS) if sum(w) == n), 32**BLOCK)
        for n in range(1, 6)
    ]


def sectors():
    # Same probabilities at every stop after averaging earlier colour results.
    even, odd = [source.pulse_table(j)[0] for j in (2, 3)]
    delta = (odd - even) / 2
    for turn in (s.A, s.B):
        assert np.array_equal(turn @ source.J @ turn.conj().T, source.J)
    assert abs(s.scores(delta)[0].sum() - 1 / 3) < 1e-14
    rows = []
    for n in range(7):
        probability = F(comb(6, n) * 2 ** (6 - n), 729)
        same = F(2 * n * (n - 1) + (6 - n) * (5 - n), 60)
        score = 8 * (1 - same)
        flag, crossing = F(n, 6), F(n * (6 - n), 60)
        assert score == 4 + 24 * crossing - 4 * flag
        slope = 1 / (3 * probability) if n == 0 else F(0)
        rows.append(
            dict(
                thirds=n,
                probability=str(probability),
                Q_reference=str(score),
                Q_slope=str(slope),
                Q_at_positive_step=str(score + slope * T),
                local_flag_rate=str(flag),
                directed_crossing_per_sweep=str(crossing),
            )
        )
    for key, target in [
        ("Q_reference", F(16, 3)),
        ("Q_slope", F(1, 3)),
        ("directed_crossing_per_sweep", F(1, 9)),
    ]:
        assert sum(F(row["probability"]) * F(row[key]) for row in rows) == target
    return rows


def read():
    upper = F(17, 1000)
    misses = []
    for a, b in DIRECTIONS:
        rates = max_miss((a, b))
        assert max(rates) < upper
        misses.append(
            dict(
                sender=s.PATH[a],
                receiver=s.PATH[b],
                upper_per_count_1e9=[source.ceil_units(x, 10**9) for x in rates],
            )
        )
    failure = 3 * len(DIRECTIONS) * upper**REPETITIONS
    active = 1 - F(65, 729)
    return dict(
        chart=s.chart(),
        step=str(T),
        sectors=sectors(),
        sweeps_per_block=BLOCK,
        sweeps_per_window=WINDOW,
        missing_crossing=misses,
        windows_start=[0, WINDOW, 2 * WINDOW - 1 + SPAN],
        min_separation=SPAN,
        conditional_failure_upper=str(failure),
        overall_success_lower=str(active * (1 - failure)),
        adjacent_rate_ratio_upper=str(F(SPAN + 1, SPAN - 1)),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
